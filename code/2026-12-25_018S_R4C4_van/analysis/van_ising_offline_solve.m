function res = van_ising_offline_solve(opts)
%VAN_ISING_OFFLINE_SOLVE  Solve Ising & K=3 Potts problems using real 018S R4C4 distributions.
%
%   res = VAN_ISING_OFFLINE_SOLVE()
%   res = VAN_ISING_OFFLINE_SOLVE(opts)
%
%   Reads real measured Keithley 4200A-SCS data from 018S R4C4 runs
%   (2026-12-25_193030, 205447, 224547 — strictly read-only, pure base MATLAB):
%       1. Builds empirical conductance bank G_bank(V), binary spin curve
%          P_emp(m=+1 | V) with fitted logistic (V50_V, w_V), and 3-band
%          multi-nanopillar probabilities P_emp(s in {1,2,3} | V).
%       2. Solves 4-spin Max-Cut (maxcut_4) and 4-spin Ferromagnet (ferro_4)
%          by drawing real measured conductance samples from G_bank(V),
%          comparing empirical laws P_emp against SMTJ_ISING_EXACT P_B.
%       3. Solves 6-node 3-Coloring (K=3 multi-nanopillar Potts-Ising prism
%          graph, 9 edges, 3^6=729 states) comparing real-device-driven
%          sampling against uniform random baseline.

if nargin < 1 || isempty(opts); opts = struct(); end
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
o = struct( ...
    'out_dir',       fullfile(W, 'results', 'van_ising_offline'), ...
    'n_trials',      25, ...
    'n_sweeps',      60, ...
    'burn_sweeps',   12, ...
    'beta_ising',    0.90, ...
    'potts_trials',  50, ...
    'potts_sweeps',  30, ...
    'beta_potts',    2.50, ...
    'seed',          20261225, ...
    'plots',         true);
fn = fieldnames(opts);
for k = 1:numel(fn)
    assert(isfield(o, fn{k}), 'van_ising_offline_solve:UnknownOpt', 'Unknown option "%s".', fn{k});
    o.(fn{k}) = opts.(fn{k});
end

rs = RandStream('mt19937ar', 'Seed', o.seed);

% ---- 1. Load real 018S R4C4 measured data & build empirical G_bank(V) ---
runIds = {
    '2026-12-25_193030_device_018S_R4C4_smtj_van_multistate', ...
    '2026-12-25_205447_device_018S_R4C4_smtj_van_multistate', ...
    '2026-12-25_224547_device_018S_R4C4_smtj_van_multipillar'
};

vAll = [];
gAll = [];
for r = 1:numel(runIds)
    f = fullfile(K, 'users', 'zhengliang_lin', 'data', 'raw', runIds{r}, 'measurement_data.csv');
    assert(isfile(f), 'van_ising_offline_solve:NoCSV', 'Missing %s', f);
    T = readtable(f, 'VariableNamingRule', 'preserve', 'TextType', 'string');
    isH = (abs(T.V_set_V) >= 0.15) & ~startsWith(T.seg_label, "rest_") & ...
          ~startsWith(T.seg_label, "ref_") & ~startsWith(T.seg_label, "chk_") & ...
          ~startsWith(T.seg_label, "ret_") & ~startsWith(T.seg_label, "ramp_") & ...
          ~contains(T.seg_label, "_wk") & ~endsWith(T.seg_label, "_iv") & ...
          isfinite(T.R_ohm) & (T.R_ohm > 0) & (abs(T.R_ohm) < 5e6);
    uS = unique(T.seg_index(isH), 'stable');
    for s = 1:numel(uS)
        idx0 = (T.seg_index == uS(s)) & isH;
        if nnz(idx0) < 12; continue; end
        vv  = mode(round(double(T.V_set_V(idx0)), 3));
        idx = idx0 & (abs(double(T.V_set_V) - vv) <= 1.5e-3);
        if nnz(idx) < 12; continue; end
        gv = 1 ./ double(abs(T.R_ohm(idx)));
        vAll = [vAll; repmat(vv, numel(gv), 1)]; %#ok<AGROW>
        gAll = [gAll; gv(:)]; %#ok<AGROW>
    end
end

% Signed bias bins (keep bins with >= 100 samples)
vCand = unique(round(vAll, 2));
bins  = struct('V', {}, 'n', {}, 'g', {}, 'p_open', {}, 'p_band', {});
for i = 1:numel(vCand)
    m = abs(vAll - vCand(i)) <= 0.015;
    if nnz(m) >= 100
        bins(end + 1) = struct('V', vCand(i), 'n', nnz(m), 'g', gAll(m), ...
            'p_open', NaN, 'p_band', [0 0 0]); %#ok<AGROW>
    end
end

% Negative active range threshold G_th and K=3 empirical band edges
gNeg = gAll(vAll <= -0.20 & vAll >= -0.95);
gTh  = local_quantile(gNeg, 0.50);   % binary threshold separating opened nanogap (m=+1) vs bridged (m=-1)
gE1  = local_quantile(gNeg, 1/3);
gE2  = local_quantile(gNeg, 2/3);    % K=3 bands: s=1 Low-G (Opened), s=2 Mid-G (Nanogap), s=3 High-G (Bridged)

for i = 1:numel(bins)
    gv = bins(i).g;
    bins(i).p_open = mean(gv < gTh);
    bins(i).p_band = [mean(gv < gE1), mean(gv >= gE1 & gv < gE2), mean(gv >= gE2)];
end

% Negative-only sorted bins for repeatable-entry negative-attempt calibration
negMask = [bins.V] <= -0.15;
negBins = bins(negMask);
[~, nOrd] = sort(abs([negBins.V]), 'ascend');
negBins = negBins(nOrd);
negVa   = abs([negBins.V]);
negPo   = [negBins.p_open];
[V50_fit, w_fit] = local_fit_logistic(negVa, negPo, [negBins.n]);

% Signed-bias probability & bank helper covers [-0.95 .. +0.65] V smoothly
[~, sOrd] = sort([bins.V], 'ascend');
bins = bins(sOrd);

% ---- 2. Solve 4-Spin Max-Cut & Ferromagnet using real conductance draws --
J4_cycle = [0 1 0 1; 1 0 1 0; 0 1 0 1; 1 0 1 0];
probList = { ...
    struct('name', 'maxcut_4', 'J', -J4_cycle, 'h', [0 0 0 0], 'gs_codes', [5, 10]), ...
    struct('name', 'ferro_4',  'J',  J4_cycle, 'h', [0 0 0 0], 'gs_codes', [0, 15]) ...
};

isingRes = struct([]);
stRows   = struct([]);
L = {};
L{end + 1} = sprintf('REAL-DATA VAN ISING & POTTS SOLVER | pooled_samples=%d | signed_bins=%d | G_th=%.4g S (R_th=%.1f Ohm)', ...
    numel(gAll), numel(bins), gTh, 1 / gTh);
L{end + 1} = sprintf('K=3 BAND EDGES: s1(Low-G) < %.4g S <= s2(Mid-G) < %.4g S <= s3(High-G) | neg logistic V50=%.3f V, w=%.3f V', ...
    gE1, gE2, V50_fit, w_fit);
for i = 1:numel(bins)
    L{end + 1} = sprintf('  BIN %+6.2f V (n=%4d): P_open(m=+1)=%.3f | P_band=[%.3f, %.3f, %.3f]', ...
        bins(i).V, bins(i).n, bins(i).p_open, bins(i).p_band(1), bins(i).p_band(2), bins(i).p_band(3)); %#ok<AGROW>
end

% Target signed bias mapping: I > 0 -> strong negative (High P(m=+1)), I = 0 -> balanced mid-neg (~V50), I < 0 -> positive/low-neg (Low P(m=+1))
for pIdx = 1:numel(probList)
    pr = probList{pIdx};
    nS = numel(pr.h);
    nc = 2^nS;
    [PB, ~, ET] = local_ising_exact(pr.J, pr.h, o.beta_ising);
    cntPost = zeros(nc, 1);
    eSweep  = zeros(o.n_trials, o.n_sweeps);
    ttsList = nan(o.n_trials, 1);

    for tr = 1:o.n_trials
        mVec = 2 * (rand(rs, 1, nS) > 0.5) - 1;
        for sw = 1:o.n_sweeps
            for spin = randperm(rs, nS)
                Iloc = pr.h(spin) + mVec * pr.J(:, spin);
                pTarget = 1 / (1 + exp(-2 * o.beta_ising * Iloc));
                % Draw an actual real measured G_sample from bracketing real bias bins
                [gDraw, ~] = local_sample_real_binary_bias(bins, pTarget, gTh, rs);
                if gDraw < gTh
                    mVec(spin) = +1;
                else
                    mVec(spin) = -1;
                end
                if sw > o.burn_sweeps
                    cd = sum((mVec + 1) / 2 .* 2.^(0:nS-1));
                    cntPost(cd + 1) = cntPost(cd + 1) + 1;
                end
            end
            cdEnd = sum((mVec + 1) / 2 .* 2.^(0:nS-1));
            eNow  = ET(cdEnd + 1);
            eSweep(tr, sw) = eNow;
            if isnan(ttsList(tr)) && any(cdEnd == pr.gs_codes)
                ttsList(tr) = sw;
            end
        end
    end

    Pemp = cntPost / max(sum(cntPost), 1);
    tvdB = 0.5 * sum(abs(Pemp - PB(:)));
    pGsEmp = sum(Pemp(pr.gs_codes + 1));
    pGsB   = sum(PB(pr.gs_codes + 1));
    eMeanEmp = Pemp.' * ET;
    eMeanB   = PB.' * ET;
    finTts   = ttsList(isfinite(ttsList));
    if isempty(finTts); medTts = Inf; else; medTts = median(finTts); end
    solveFrac = nnz(isfinite(ttsList)) / o.n_trials;

    ir = struct('name', pr.name, 'P_emp', Pemp, 'P_B', PB(:), 'E_tab', ET, ...
        'e_curve', mean(eSweep, 1), 'tvd_B', tvdB, 'P_gs_emp', pGsEmp, ...
        'P_gs_B', pGsB, 'E_mean_emp', eMeanEmp, 'E_mean_B', eMeanB, ...
        'solve_frac', solveFrac, 'med_tts', medTts, 'gs_codes', pr.gs_codes);
    if isempty(isingRes); isingRes = ir; else; isingRes(end + 1) = ir; end %#ok<AGROW>

    L{end + 1} = sprintf('ISING %-9s (beta=%.2f, %d trials x %d sweeps): TVD_B=%.3f | P_gs=%.3f (B=%.3f) | <E>=%+.3f (B=%+.3f) | GS_reach=%.0f%% (med TTS=%.1f sw)', ...
        pr.name, o.beta_ising, o.n_trials, o.n_sweeps, tvdB, pGsEmp, pGsB, eMeanEmp, eMeanB, 100 * solveFrac, medTts); %#ok<AGROW>

    for c = 0:(nc - 1)
        stTxt = repmat('d', 1, nS);
        stTxt(bitget(c, 1:nS) == 1) = 'u';
        row = struct('problem', pr.name, 'code', c, 'state', stTxt, ...
            'E', ET(c + 1), 'is_gs', double(any(c == pr.gs_codes)), ...
            'P_emp', Pemp(c + 1), 'P_Boltzmann', PB(c + 1));
        if isempty(stRows); stRows = row; else; stRows(end + 1) = row; end %#ok<AGROW>
    end
end

% ---- 3. Solve 6-Node 3-Coloring (K=3 Multi-Nanopillar Potts-Ising) ------
% Prism graph: 6 nodes, 9 edges, 3-colorable (E_min = 0 conflicts, 3^6 = 729 states)
edges = [1 2; 2 3; 1 3; 4 5; 5 6; 4 6; 1 4; 2 5; 3 6];
A6 = zeros(6);
for e = 1:size(edges, 1)
    A6(edges(e, 1), edges(e, 2)) = 1;
    A6(edges(e, 2), edges(e, 1)) = 1;
end

% Identify best real bias bin maximizing each of the 3 conductance bands
[~, bS1] = max(arrayfun(@(b) b.p_band(1), bins));
[~, bS2] = max(arrayfun(@(b) b.p_band(2), bins));
[~, bS3] = max(arrayfun(@(b) b.p_band(3), bins));
bestBinIdx = [bS1, bS2, bS3];

ePottsDev = zeros(o.potts_trials, o.potts_sweeps + 1);
ePottsRnd = zeros(o.potts_trials, o.potts_sweeps + 1);
ttsPotts  = nan(o.potts_trials, 1);
ttsRand   = nan(o.potts_trials, 1);

for tr = 1:o.potts_trials
    sig = randi(rs, 3, 1, 6);
    sigR = sig;
    ePottsDev(tr, 1) = local_potts_conflicts(sig, edges);
    ePottsRnd(tr, 1) = ePottsDev(tr, 1);
    for sw = 1:o.potts_sweeps
        for u = randperm(rs, 6)
            nb = sig(A6(u, :) == 1);
            cCount = [nnz(nb == 1), nnz(nb == 2), nnz(nb == 3)];
            minC = min(cCount);
            candCols = find(cCount == minC);
            cChoice  = candCols(randi(rs, numel(candCols)));
            % Draw real measured conductance sample from optimal K=3 bias bin for cChoice
            bUse = bins(bestBinIdx(cChoice));
            gSamp = bUse.g(randi(rs, bUse.n));
            if gSamp < gE1; sProp = 1; elseif gSamp < gE2; sProp = 2; else; sProp = 3; end
            dE = cCount(sProp) - cCount(sig(u));
            if dE <= 0 || rand(rs) < exp(-o.beta_potts * dE)
                sig(u) = sProp;
            end

            % Uniform random baseline proposal + same Metropolis filter for fair device comparison
            sPropR = randi(rs, 3);
            nbR = sigR(A6(u, :) == 1);
            dER = nnz(nbR == sPropR) - nnz(nbR == sigR(u));
            if dER <= 0 || rand(rs) < exp(-o.beta_potts * dER)
                sigR(u) = sPropR;
            end
        end
        eNow = local_potts_conflicts(sig, edges);
        ePottsDev(tr, sw + 1) = eNow;
        ePottsRnd(tr, sw + 1) = local_potts_conflicts(sigR, edges);
        if isnan(ttsPotts(tr)) && eNow == 0
            ttsPotts(tr) = sw;
        end
        if isnan(ttsRand(tr)) && ePottsRnd(tr, sw + 1) == 0
            ttsRand(tr) = sw;
        end
    end
end

solveRateDev = nnz(isfinite(ttsPotts)) / o.potts_trials;
solveRateRnd = nnz(isfinite(ttsRand))  / o.potts_trials;
finP = ttsPotts(isfinite(ttsPotts)); if isempty(finP); medTtsP = Inf; else; medTtsP = median(finP); end
finR = ttsRand(isfinite(ttsRand));   if isempty(finR); medTtsR = Inf; else; medTtsR = median(finR); end

L{end + 1} = sprintf(['POTTS 3-COLORING 6-NODE (%d edges, K=3 VAN bands [%.2fV->s1, %.2fV->s2, %.2fV->s3]): ' ...
    'Device solve=%.1f%% (med TTS=%.1f sw, final <E>=%.3f) vs Uniform baseline=%.1f%% (med TTS=%.1f sw, final <E>=%.3f)'], ...
    size(edges, 1), bins(bS1).V, bins(bS2).V, bins(bS3).V, ...
    100 * solveRateDev, medTtsP, mean(ePottsDev(:, end)), ...
    100 * solveRateRnd, medTtsR, mean(ePottsRnd(:, end)));

pottsRows = struct('sweep', {}, 'mean_conflicts_device', {}, 'mean_conflicts_uniform', {}, ...
    'cum_solve_rate_device', {}, 'cum_solve_rate_uniform', {});
for sw = 0:o.potts_sweeps
    pottsRows(sw + 1) = struct( ...
        'sweep',                    sw, ...
        'mean_conflicts_device',    mean(ePottsDev(:, sw + 1)), ...
        'mean_conflicts_uniform',   mean(ePottsRnd(:, sw + 1)), ...
        'cum_solve_rate_device',    mean(ttsPotts <= sw), ...
        'cum_solve_rate_uniform',   mean(ttsRand <= sw));
end

res = struct( ...
    'bins',            bins, ...
    'g_th_S',          gTh, ...
    'g_edges_S',       [gE1, gE2], ...
    'V50_neg_V',       V50_fit, ...
    'w_neg_V',         w_fit, ...
    'ising',           isingRes, ...
    'potts_solve_dev', solveRateDev, ...
    'potts_solve_rnd', solveRateRnd, ...
    'potts_tts_dev',   medTtsP, ...
    'potts_tts_rnd',   medTtsR, ...
    'out_dir',         o.out_dir, ...
    'lines',           {L}, ...
    'files',           {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    fTxt = fullfile(o.out_dir, 'ising_offline_summary.txt');
    fid = fopen(fTxt, 'w');
    if fid > 0
        c = onCleanup(@() fclose(fid));
        fprintf(fid, '%s\n', L{:});
        res.files{end + 1} = fTxt;
    end
    fSt = fullfile(o.out_dir, 'ising_offline_states.csv');
    writetable(struct2table(stRows), fSt);
    res.files{end + 1} = fSt;
    fPt = fullfile(o.out_dir, 'ising_offline_potts.csv');
    writetable(struct2table(pottsRows), fPt);
    res.files{end + 1} = fPt;
    if o.plots
        fPng = fullfile(o.out_dir, 'van_ising_offline_report.png');
        local_plot_offline(bins, isingRes, pottsRows, res, fPng);
        res.files{end + 1} = fPng;
    end
end
end

% ========================================================================
function [gSamp, pBin] = local_sample_real_binary_bias(bins, pTarget, ~, rs)
pArr = [bins.p_open];
[~, ord] = sort(pArr, 'ascend');
bs = bins(ord);
ps = [bs.p_open];
if pTarget <= ps(1)
    idx = 1;
elseif pTarget >= ps(end)
    idx = numel(bs);
else
    k = find(ps(1:end-1) <= pTarget & ps(2:end) >= pTarget, 1, 'first');
    if isempty(k)
        [~, idx] = min(abs(ps - pTarget));
    else
        span = max(ps(k + 1) - ps(k), 1e-9);
        wHi  = (pTarget - ps(k)) / span;
        if rand(rs) < wHi; idx = k + 1; else; idx = k; end
    end
end
b = bs(idx);
gSamp = b.g(randi(rs, b.n));
pBin  = b.p_open;
end

function c = local_potts_conflicts(sig, edges)
c = 0;
for e = 1:size(edges, 1)
    if sig(edges(e, 1)) == sig(edges(e, 2))
        c = c + 1;
    end
end
end

function [V50, w] = local_fit_logistic(x, p, nVec)
% Pure-base-MATLAB weighted grid + Newton-free Nelder-like local search
vGrid = linspace(min(x), max(x), 41);
wGrid = linspace(0.03, 0.35, 33);
bestLoss = Inf;
V50 = median(x); w = 0.12;
nTot = sum(nVec);
kVec = p .* nVec;
for vv = vGrid
    for ww = wGrid
        q = min(max(1 ./ (1 + exp(-(x - vv) ./ ww)), 1e-6), 1 - 1e-6);
        nll = -sum(kVec .* log(q) + (nVec - kVec) .* log(1 - q)) / max(nTot, 1);
        if nll < bestLoss
            bestLoss = nll; V50 = vv; w = ww;
        end
    end
end
end

function [P, m, E] = local_ising_exact(J, h, beta)
h = h(:); n = numel(h);
codes = (0:2^n - 1)';
m = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
E = -0.5 * sum((m * J) .* m, 2) - m * h;
P = exp(-beta * (E - min(E)));
P = P / sum(P);
end

function q = local_quantile(x, prob)
xs = sort(x(:));
n = numel(xs);
idx = 1 + (n - 1) * prob;
lo = floor(idx); hi = ceil(idx);
if lo == hi; q = xs(lo); else; q = xs(lo) + (idx - lo) * (xs(hi) - xs(lo)); end
end

function local_plot_offline(bins, isingRes, pottsRows, res, pngPath)
f = figure('Visible', 'off', 'Position', [60 60 1380 860]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Real 018S R4C4 Empirical P(m=+1|V) & K=3 Bands
ax1 = nexttile(tl);
vb = [bins.V];
po = [bins.p_open];
pb = vertcat(bins.p_band);
plot(ax1, vb, po, 'ko-', 'LineWidth', 1.4, 'MarkerFaceColor', [0.15 0.15 0.15], 'DisplayName', 'P_{open}(m=+1 | V)');
hold(ax1, 'on');
plot(ax1, vb, pb(:, 1), 'b^--', 'LineWidth', 1.1, 'DisplayName', 'Band 1 (Low-G)');
plot(ax1, vb, pb(:, 2), 'gs--', 'LineWidth', 1.1, 'DisplayName', 'Band 2 (Mid-G)');
plot(ax1, vb, pb(:, 3), 'rv--', 'LineWidth', 1.1, 'DisplayName', 'Band 3 (High-G)');
grid(ax1, 'on'); ylim(ax1, [-0.05 1.05]);
xlabel(ax1, 'Real Device Bias V (V)'); ylabel(ax1, 'Empirical State Probability');
legend(ax1, 'Location', 'best', 'FontSize', 8);
title(ax1, sprintf('(a) Real 018S R4C4 Empirical Distributions (N=%d pts)', sum([bins.n])));

% Panel (b): Max-Cut & Ferro P_emp vs Boltzmann P_B
ax2 = nexttile(tl);
ir1 = isingRes(1); ir2 = isingRes(2);
x = 0:15;
bar(ax2, x - 0.18, ir1.P_emp, 0.35, 'FaceColor', [0.2 0.5 0.85], 'DisplayName', sprintf('%s emp (P_{gs}=%.2f)', ir1.name, ir1.P_gs_emp));
hold(ax2, 'on');
bar(ax2, x + 0.18, ir2.P_emp, 0.35, 'FaceColor', [0.85 0.38 0.2], 'DisplayName', sprintf('%s emp (P_{gs}=%.2f)', ir2.name, ir2.P_gs_emp));
plot(ax2, x - 0.18, ir1.P_B, 'bo', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'maxcut Boltzmann');
plot(ax2, x + 0.18, ir2.P_B, 'r^', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'ferro Boltzmann');
grid(ax2, 'on'); xlim(ax2, [-0.7 15.7]);
xlabel(ax2, '4-Spin State Code (5,10=udud/dudu; 0,15=uuuu/dddd)');
ylabel(ax2, 'Probability P(state)');
legend(ax2, 'Location', 'north', 'FontSize', 7.5);
title(ax2, sprintf('(b) Real-Data Ising Laws (TVD: mc=%.3f, ferro=%.3f)', ir1.tvd_B, ir2.tvd_B));

% Panel (c): Ising Energy Convergence vs Sweeps
ax3 = nexttile(tl);
swI = 1:numel(ir1.e_curve);
plot(ax3, swI, ir1.e_curve, 'b-', 'LineWidth', 1.5, 'DisplayName', sprintf('%s <E>', ir1.name));
hold(ax3, 'on');
plot(ax3, swI, ir2.e_curve, 'r-', 'LineWidth', 1.5, 'DisplayName', sprintf('%s <E>', ir2.name));
yline(ax3, -4.0, 'k--', 'LineWidth', 1.1, 'DisplayName', 'Exact E_{min} = -4');
yline(ax3, ir1.E_mean_B, 'b:', 'LineWidth', 1.1, 'DisplayName', 'Boltzmann <E>_B');
grid(ax3, 'on');
xlabel(ax3, 'Gibbs Sweep'); ylabel(ax3, 'Mean Ising Energy <E>');
legend(ax3, 'Location', 'northeast', 'FontSize', 8);
title(ax3, '(c) 4-Spin Ising Energy Convergence');

% Panel (d): 6-Node K=3 Potts 3-Coloring Conflict Decay & Solve Rate
ax4 = nexttile(tl);
swP = [pottsRows.sweep];
yyaxis(ax4, 'left');
plot(ax4, swP, [pottsRows.mean_conflicts_device], 'b-o', 'LineWidth', 1.4, 'MarkerSize', 4, 'DisplayName', 'Device <Conflicts>');
hold(ax4, 'on');
plot(ax4, swP, [pottsRows.mean_conflicts_uniform], 'k--', 'LineWidth', 1.2, 'DisplayName', 'Uniform <Conflicts>');
ylabel(ax4, 'Mean Edge Conflicts');
yyaxis(ax4, 'right');
plot(ax4, swP, 100 * [pottsRows.cum_solve_rate_device], 'r-', 'LineWidth', 1.5, 'DisplayName', sprintf('Device Solved (%.0f%%)', 100*res.potts_solve_dev));
plot(ax4, swP, 100 * [pottsRows.cum_solve_rate_uniform], 'm:', 'LineWidth', 1.2, 'DisplayName', sprintf('Uniform Solved (%.0f%%)', 100*res.potts_solve_rnd));
ylabel(ax4, 'Cumulative 0-Conflict Solve Rate (%)');
ylim(ax4, [0 105]);
grid(ax4, 'on');
xlabel(ax4, 'Sweep');
legend(ax4, 'Location', 'east', 'FontSize', 7.5);
title(ax4, '(d) 6-Node 3-Coloring (K=3 Multi-Nanopillar Potts-Ising)');

title(tl, '018S R4C4 Real-Device-Distribution Ising & K=3 Potts Solver', 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 130);
close(f);
end
