function res = van_state_benchmark_offline(opts)
%VAN_STATE_BENCHMARK_OFFLINE  Discover K* from real 230926 data & benchmark every state.
%
%   res = VAN_STATE_BENCHMARK_OFFLINE()
%   res = VAN_STATE_BENCHMARK_OFFLINE(opts)
%
%   Strictly read-only on real 4200A-SCS run 2026-12-25_230926 (20 cal + 88
%   Ising repeatable-entry cycles = 108 real (V, R_pre, R_post) tuples):
%     1. Evaluates K = 2..6 via log(R_post/R_pre) 1D K-means + Gaussian BIC +
%        physical admissibility (support, >=1.22x separation, >=0.50 peak P(s|V))
%        to objectively determine optimal device state count K*.
%     2. Benchmarks every discovered state s in {1..K*} across 4 problem sets
%        by drawing real measured samples from empirical bias bins:
%          P1: K*-Coloring on a 2*K*-node K*-chromatic prism graph
%          P2: Per-state 6-node Consensus (one target problem per state s*)
%          P3: 8-node Max-K*-Cut & Leave-One-State-Out Ablation
%          P4: All K*(K*-1)/2 Pairwise Binary Ising (maxcut_4 & ferro_4)
%
%   Pure base MATLAB only (no toolboxes).

if nargin < 1 || isempty(opts); opts = struct(); end
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
Kdir = 'C:\Agent_assist_project\4200_agent_assisted_testing\users\zhengliang_lin\data\raw';
o = struct( ...
    'run_id',      '2026-12-25_230926_device_018S_R4C4_smtj_van_ising', ...
    'out_dir',     fullfile(W, 'results', 'van_state_benchmark_offline'), ...
    'beta_potts',  2.0, ...
    'kl_tol_nats', 0.015, ...
    'beta_ising',  0.90, ...
    'n_trials',    30, ...
    'seed',        20261226, ...
    'plots',       true);
fn = fieldnames(opts);
for k = 1:numel(fn)
    assert(isfield(o, fn{k}), 'van_state_benchmark_offline:UnknownOpt', 'Unknown option "%s".', fn{k});
    o.(fn{k}) = opts.(fn{k});
end

rs = RandStream('mt19937ar', 'Seed', o.seed);
runDir = fullfile(Kdir, o.run_id);
assert(isfolder(runDir), 'van_state_benchmark_offline:NoRunDir', 'Missing %s', runDir);

% ---- 1. Load 108 real repeatable-entry tuples (20 cal + 88 live updates) -
Traw = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
C = Traw(Traw.phase_id == 1, :);
uSeg = unique(C.seg_index);
vCal = []; rPreCal = []; rPostCal = [];
for i = 1:numel(uSeg)
    S = C(C.seg_index == uSeg(i), :);
    lbl = char(S.seg_label(1));
    if startsWith(lbl, 'post_cal_')
        tag = lbl(10:end);
        Sp  = C(strcmp(C.seg_label, ['pre_cal_' tag]), :);
        Sa  = C(strcmp(C.seg_label, ['att_cal_' tag]), :);
        if ~isempty(Sp) && ~isempty(Sa)
            vCal(end + 1)     = abs(median(double(Sa.V_set_V))); %#ok<AGROW>
            rPreCal(end + 1)  = median(abs(double(Sp.R_ohm))); %#ok<AGROW>
            rPostCal(end + 1) = median(abs(double(S.R_ohm))); %#ok<AGROW>
        end
    end
end

U = readtable(fullfile(runDir, 'van_ising_updates.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
mkU = (double(U.valid) == 1) & isfinite(double(U.R_pre_ohm)) & isfinite(double(U.R_post_ohm));

vAll     = [vCal(:); double(U.V_abs_V(mkU))];
rPreAll  = [rPreCal(:); double(U.R_pre_ohm(mkU))];
rPostAll = [rPostCal(:); double(U.R_post_ohm(mkU))];
ratAll   = rPostAll ./ max(rPreAll, 1.0);

% ---- 2. Objective State-Count Discovery (K = 2..6) ---------------------
[Kstar, thStar, bicTab, ~, cenRatios] = local_discover_K(vAll, ratAll, 2:6);
sAll = local_assign_states(ratAll, thStar);

% ---- 3. Build Real Empirical Sample Banks by Voltage -------------------
uV = sort(unique(round(vAll, 3)));
bins = struct('V', {}, 'n', {}, 'r', {}, 'r_post', {}, 'p_emp', {}, 'p_smooth', {});
alpha = 0.15;
for i = 1:numel(uV)
    mk = abs(vAll - uV(i)) < 5e-4;
    if nnz(mk) >= 3
        sv = sAll(mk);
        cntS = accumarray(sv(:), 1, [Kstar 1])';
        bins(end + 1) = struct( ...
            'V',        uV(i), ...
            'n',        nnz(mk), ...
            'r',        ratAll(mk), ...
            'r_post',   rPostAll(mk), ...
            'p_emp',    cntS / sum(cntS), ...
            'p_smooth', (cntS + alpha) / (sum(cntS) + Kstar * alpha)); %#ok<AGROW>
    end
end
vGrid = [bins.V]';
Pgrid = vertcat(bins.p_smooth);
PempM = vertcat(bins.p_emp);

vOpt     = zeros(1, Kstar);
peakSel  = zeros(1, Kstar);
rMedSt   = zeros(1, Kstar);
ratMedSt = zeros(1, Kstar);
for s = 1:Kstar
    [peakSel(s), bBest] = max(PempM(:, s));
    vOpt(s)     = vGrid(bBest);
    mkS         = (sAll == s);
    rMedSt(s)   = median(rPostAll(mkS));
    ratMedSt(s) = median(ratAll(mkS));
end

% ---- 4. P1: K*-Coloring on 2*K*-node Prism Graph -----------------------
[nP1, edP1, adjP1] = local_prism_graph(Kstar);
nSwP1 = 25; burnP1 = 5;
[p1Solve, p1Tts, p1Emean, p1Occ, p1Rec, p1Conf] = local_run_potts_coloring( ...
    bins, thStar, Pgrid, Kstar, nP1, edP1, adjP1, o.n_trials, nSwP1, burnP1, o.beta_potts, o.kl_tol_nats, rs, 0);

% ---- 5. P2: State-Targeted Consensus (one problem per state s*) --------
nP2 = 6; edP2 = [1 2; 2 3; 3 4; 4 5; 5 6; 6 1];
adjP2 = zeros(nP2);
for e = 1:size(edP2, 1); adjP2(edP2(e,1), edP2(e,2)) = 1; adjP2(edP2(e,2), edP2(e,1)) = 1; end
nSwP2 = 15;
p2Solve = zeros(1, Kstar);
p2Tts   = nan(1, Kstar);
p2Acc   = zeros(1, Kstar);
p2Leak  = 1 - peakSel;
for s = 1:Kstar
    [p2Solve(s), p2Tts(s), p2Acc(s)] = local_run_consensus_target( ...
        bins, thStar, Pgrid, Kstar, s, nP2, adjP2, o.n_trials, nSwP2, o.beta_potts, o.kl_tol_nats, rs);
end

% ---- 6. P3: 8-Node Max-K*-Cut & Leave-One-State-Out Ablation -----------
nP3 = 8;
edP3 = zeros(16, 2);
idxE = 0;
for i = 1:nP3
    idxE = idxE + 1; edP3(idxE, :) = [i, mod(i, nP3) + 1];
    idxE = idxE + 1; edP3(idxE, :) = [i, mod(i + 1, nP3) + 1];
end
adjP3 = zeros(nP3);
for e = 1:size(edP3, 1); adjP3(edP3(e,1), edP3(e,2)) = 1; adjP3(edP3(e,2), edP3(e,1)) = 1; end
nSwP3 = 20;
p3FullCut = local_run_maxkcut(bins, thStar, Pgrid, Kstar, nP3, edP3, adjP3, o.n_trials, nSwP3, o.beta_potts, o.kl_tol_nats, rs, 0);
p3AblDrop = zeros(1, Kstar);
p1AblDrop = zeros(1, Kstar);
for s = 1:Kstar
    cCutAbl = local_run_maxkcut(bins, thStar, Pgrid, Kstar, nP3, edP3, adjP3, o.n_trials, nSwP3, o.beta_potts, o.kl_tol_nats, rs, s);
    p3AblDrop(s) = p3FullCut - cCutAbl;
    [p1SolveAbl, ~, ~, ~, ~, ~] = local_run_potts_coloring( ...
        bins, thStar, Pgrid, Kstar, nP1, edP1, adjP1, o.n_trials, nSwP1, burnP1, o.beta_potts, o.kl_tol_nats, rs, s);
    p1AblDrop(s) = p1Solve - p1SolveAbl;
end

% ---- 7. P4: All K*(K*-1)/2 Pairwise Binary Ising Subsets ---------------
pairRows = struct([]);
p4MeanState = zeros(1, Kstar);
p4CntState  = zeros(1, Kstar);
J4 = [0 1 0 1; 1 0 1 0; 0 1 0 1; 1 0 1 0];
[PB_mc, ~, ~] = local_ising_exact(-J4, [0 0 0 0], o.beta_ising);
[PB_fe, ~, ~] = local_ising_exact( J4, [0 0 0 0], o.beta_ising);

for a = 1:(Kstar - 1)
    for b = (a + 1):Kstar
        thPair = sqrt(ratMedSt(a) * ratMedSt(b));
        vLoP   = min(vOpt(a), vOpt(b));
        vHiP   = max(vOpt(a), vOpt(b));
        inRange = (vGrid >= vLoP - 1e-4) & (vGrid <= vHiP + 1e-4);
        subB = bins(inRange);
        pPair = zeros(1, numel(subB));
        for j = 1:numel(subB); pPair(j) = mean(subB(j).r >= thPair); end
        [mcPgs, mcTvd] = local_run_binary_ising_subset(subB, pPair, thPair, -J4, PB_mc, [5 10], o.beta_ising, 25, 40, 8, rs);
        [fePgs, feTvd] = local_run_binary_ising_subset(subB, pPair, thPair,  J4, PB_fe, [0 15], o.beta_ising, 25, 40, 8, rs);
        meanPgs = 0.5 * (mcPgs + fePgs);
        avgTvd  = 0.5 * (mcTvd + feTvd);

        pr = struct('state_a', a, 'state_b', b, 'V_a_V', vOpt(a), 'V_b_V', vOpt(b), ...
            'th_ratio', thPair, 'maxcut_Pgs', mcPgs, 'ferro_Pgs', fePgs, ...
            'mean_Pgs', meanPgs, 'avg_TVD_B', avgTvd);
        if isempty(pairRows); pairRows = pr; else; pairRows(end + 1) = pr; end %#ok<AGROW>
        p4MeanState(a) = p4MeanState(a) + meanPgs; p4CntState(a) = p4CntState(a) + 1;
        p4MeanState(b) = p4MeanState(b) + meanPgs; p4CntState(b) = p4CntState(b) + 1;
    end
end
p4MeanState = p4MeanState ./ max(p4CntState, 1);

% ---- 8. Build Scorecard & Summary Text ---------------------------------
scoreRows = struct([]);
L = {};
L{end + 1} = sprintf('REAL-DATA STATE-COUNT DISCOVERY & PER-STATE BENCHMARK | source=%s | n_cycles=%d (cal=%d, upd=%d)', ...
    o.run_id, numel(ratAll), numel(rPreCal), nnz(mkU));
L{end + 1} = sprintf('DISCOVERED OPTIMAL K*=%d | th_ratios=%s | cen_ratios=%s', ...
    Kstar, mat2str(thStar, 3), mat2str(cenRatios, 3));
for i = 1:numel(bicTab)
    L{end + 1} = sprintf('  K=%d: BIC=%7.1f | dBIC=%+6.1f | minSep=%.2fx | minCnt=%2d | minPeakP=%.2f | adm=%d | sel=%d | ratios=%s', ...
        bicTab(i).K, bicTab(i).BIC, bicTab(i).dBIC_vs_prev, bicTab(i).min_sep, ...
        bicTab(i).min_cnt, bicTab(i).min_peakP, bicTab(i).admissible, bicTab(i).selected, bicTab(i).ratios_str); %#ok<AGROW>
end
L{end + 1} = sprintf('P1 %d-COLORING (%d-node prism): solve=%.1f%% | med_TTS=%.1f sw | <E>=%.3f | P3 Max-%d-Cut=%.3f', ...
    Kstar, nP1, 100 * p1Solve, p1Tts, p1Emean, Kstar, p3FullCut);

for s = 1:Kstar
    sr = struct( ...
        'state_s',              s, ...
        'n_samples',            nnz(sAll == s), ...
        'R_med_ohm',            rMedSt(s), ...
        'ratio_med',            ratMedSt(s), ...
        'V_opt_V',              vOpt(s), ...
        'peak_selectivity',     peakSel(s), ...
        'P1_recall',            p1Rec(s), ...
        'P1_occ',               p1Occ(s), ...
        'P1_conflict_rate',     p1Conf(s), ...
        'P1_ablation_col_drop', p1AblDrop(s), ...
        'P2_consensus_solve',   p2Solve(s), ...
        'P2_consensus_TTS',     p2Tts(s), ...
        'P2_final_acc',         p2Acc(s), ...
        'P2_leakage',           p2Leak(s), ...
        'P3_ablation_cut_drop', p3AblDrop(s), ...
        'P4_mean_binary_Pgs',   p4MeanState(s));
    if isempty(scoreRows); scoreRows = sr; else; scoreRows(end + 1) = sr; end %#ok<AGROW>
    L{end + 1} = sprintf(['STATE s=%d (n=%2d, R=%.1f Ohm, %.2fx, V*=%.3fV, peakP=%.2f): ' ...
        'P1_rec=%.2f P1_occ=%.2f colDrop=%.2f | P2_sol=%.0f%% (TTS=%.1fsw, acc=%.2f) | cutDrop=%+.3f | P4_binPgs=%.3f'], ...
        s, sr.n_samples, sr.R_med_ohm, sr.ratio_med, sr.V_opt_V, sr.peak_selectivity, ...
        sr.P1_recall, sr.P1_occ, sr.P1_ablation_col_drop, 100 * sr.P2_consensus_solve, ...
        sr.P2_consensus_TTS, sr.P2_final_acc, sr.P3_ablation_cut_drop, sr.P4_mean_binary_Pgs); %#ok<AGROW>
end
for p = 1:numel(pairRows)
    pr = pairRows(p);
    L{end + 1} = sprintf('P4 PAIR (%d,%d) V=[%.3f, %.3f]V th=%.2fx: maxcut_Pgs=%.3f | ferro_Pgs=%.3f | avg_TVD=%.3f', ...
        pr.state_a, pr.state_b, pr.V_a_V, pr.V_b_V, pr.th_ratio, pr.maxcut_Pgs, pr.ferro_Pgs, pr.avg_TVD_B); %#ok<AGROW>
end

res = struct('K_star', Kstar, 'th_ratios', thStar, 'cen_ratios', cenRatios, ...
    'bic', bicTab, 'bins', bins, 'scorecard', scoreRows, 'pairs', pairRows, ...
    'p1_solve', p1Solve, 'p1_tts', p1Tts, 'p1_Emean', p1Emean, 'p3_full_cut', p3FullCut, ...
    'out_dir', o.out_dir, 'lines', {L}, 'files', {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    fTxt = fullfile(o.out_dir, 'state_benchmark_summary.txt');
    fid = fopen(fTxt, 'w');
    if fid > 0; c = onCleanup(@() fclose(fid)); fprintf(fid, '%s\n', L{:}); res.files{end + 1} = fTxt; end
    fBic = fullfile(o.out_dir, 'state_bic_selection.csv');
    writetable(struct2table(bicTab), fBic); res.files{end + 1} = fBic;
    fSc = fullfile(o.out_dir, 'state_benchmark_scorecard.csv');
    writetable(struct2table(scoreRows), fSc); res.files{end + 1} = fSc;
    if ~isempty(pairRows)
        fPr = fullfile(o.out_dir, 'state_pairwise_ising.csv');
        writetable(struct2table(pairRows), fPr); res.files{end + 1} = fPr;
    end
    if o.plots
        fPng = fullfile(o.out_dir, 'van_state_benchmark_report.png');
        local_plot_benchmark(bicTab, bins, scoreRows, pairRows, Kstar, o.run_id, fPng);
        res.files{end + 1} = fPng;
    end
end
end

% ========================================================================
function [Kstar, thStar, bicTab, lbBest, cenBest] = local_discover_K(vAll, ratAll, kList)
mk = isfinite(ratAll) & (ratAll > 0);
vAll   = vAll(mk);
ratAll = ratAll(mk);
lr = log(ratAll(:));
n  = numel(lr);
[xs, ord] = sort(lr);
uV = unique(round(vAll, 3));

P1 = [0; cumsum(xs)];
P2 = [0; cumsum(xs.^2)];
kMax = max(kList);
dp   = inf(kMax, n);
prev = zeros(kMax, n);
for j = 1:n
    dp(1, j) = max(0, (P2(j + 1) - P2(1)) - (P1(j + 1) - P1(1))^2 / j);
end
for k = 2:kMax
    for j = k:n
        bestC = inf; bestT = k - 1;
        for t = (k - 1):(j - 1)
            segC = (P2(j + 1) - P2(t + 1)) - (P1(j + 1) - P1(t + 1))^2 / (j - t);
            tot  = dp(k - 1, t) + max(0, segC);
            if tot < bestC
                bestC = tot;
                bestT = t;
            end
        end
        dp(k, j)   = bestC;
        prev(k, j) = bestT;
    end
end

bicTab  = repmat(struct('K', 0, 'BIC', NaN, 'dBIC_vs_prev', 0, 'min_sep', NaN, ...
    'min_cnt', 0, 'min_peakP', NaN, 'admissible', 0, 'selected', 0, 'ratios_str', ''), numel(kList), 1);
allTh   = cell(numel(kList), 1);
allLb   = cell(numel(kList), 1);
allCen  = cell(numel(kList), 1);

for i = 1:numel(kList)
    K = kList(i);
    lbSorted = zeros(n, 1);
    cen = zeros(K, 1);
    cnt = zeros(1, K);
    hi = n;
    for k = K:-1:1
        if k == 1; lo = 1; else; lo = prev(k, hi) + 1; end
        lbSorted(lo:hi) = k;
        cen(k) = (P1(hi + 1) - P1(lo)) / (hi - lo + 1);
        cnt(k) = hi - lo + 1;
        hi = lo - 1;
    end
    lb = zeros(n, 1);
    lb(ord) = lbSorted;
    sse = dp(K, n);

    bicVal = n * log(max(sse / n, 1e-9)) + (2 * K - 1) * log(n);
    ratios = exp(cen(:)');
    minSep = min(ratios(2:end) ./ ratios(1:end-1));
    minCnt = min(cnt);

    pkP = zeros(1, K);
    for k = 1:K
        pk = 0;
        for vi = 1:numel(uV)
            mkV = abs(vAll(:) - uV(vi)) < 5e-4;
            if nnz(mkV) >= 3
                pk = max(pk, mean(lb(mkV) == k));
            end
        end
        pkP(k) = pk;
    end
    minPk = min(pkP);
    adm   = (minCnt >= max(2, floor(0.04 * n))) && (minSep >= 1.22) && (minPk >= 0.50);

    dBic = 0;
    if i > 1; dBic = bicVal - bicTab(i - 1).BIC; end

    bicTab(i).K            = K;
    bicTab(i).BIC          = bicVal;
    bicTab(i).dBIC_vs_prev = dBic;
    bicTab(i).min_sep      = minSep;
    bicTab(i).min_cnt      = minCnt;
    bicTab(i).min_peakP    = minPk;
    bicTab(i).admissible   = double(adm);
    bicTab(i).ratios_str   = mat2str(ratios, 3);

    allTh{i}  = exp(0.5 * (cen(1:end-1) + cen(2:end)))';
    allLb{i}  = lb;
    allCen{i} = ratios;
end

admIdx = find([bicTab.admissible] == 1);
if isempty(admIdx)
    bestIdx = 1;
else
    bestIdx = admIdx(1);
    for idx = admIdx(2:end)
        if bicTab(idx).BIC <= bicTab(bestIdx).BIC - 6.0
            bestIdx = idx;
        end
    end
end
bicTab(bestIdx).selected = 1;
Kstar   = bicTab(bestIdx).K;
thStar  = allTh{bestIdx};
lbBest  = allLb{bestIdx};
cenBest = allCen{bestIdx};
end

function s = local_assign_states(ratVec, th)
s = ones(size(ratVec));
for j = 1:numel(th)
    s = s + double(ratVec >= th(j));
end
end

function [nN, edges, adj] = local_prism_graph(K)
nN = 2 * K;
edges = zeros(0, 2);
for a = 1:(K - 1)
    for b = (a + 1):K
        edges(end + 1, :) = [a, b]; %#ok<AGROW>
        edges(end + 1, :) = [K + a, K + b]; %#ok<AGROW>
    end
end
for a = 1:K
    edges(end + 1, :) = [a, K + a]; %#ok<AGROW>
end
adj = zeros(nN);
for e = 1:size(edges, 1)
    adj(edges(e, 1), edges(e, 2)) = 1;
    adj(edges(e, 2), edges(e, 1)) = 1;
end
end

function bIdx = local_select_KL(Pgrid, qLoc, klTol, ablState, rs)
J = zeros(size(Pgrid, 1), 1);
for g = 1:size(Pgrid, 1)
    p  = max(Pgrid(g, :), 0);
    nz = p > 1e-12;
    J(g) = sum(p(nz) .* log(p(nz) ./ max(qLoc(nz), 1e-6)));
end
if ablState >= 1
    [~, domS] = max(Pgrid, [], 2);
    allow = find(domS ~= ablState);
    if ~isempty(allow)
        Jsub = J(allow);
        cand = allow(Jsub <= min(Jsub) + klTol);
        bIdx = cand(randi(rs, numel(cand)));
        return;
    end
end
cand = find(J <= min(J) + klTol);
bIdx = cand(randi(rs, numel(cand)));
end

function [solveRate, medTts, eMeanPost, occ, rec, confRate] = local_run_potts_coloring( ...
    bins, th, Pgrid, K, nN, edges, adj, nTrials, nSweeps, burnSweeps, beta, klTol, rs, ablState)
tts     = nan(nTrials, 1);
ePost   = [];
occCnt  = zeros(1, K);
recHit  = zeros(1, K);
recAtt  = zeros(1, K);
confHit = zeros(1, K);
confTot = zeros(1, K);

for tr = 1:nTrials
    sVec = ones(1, nN);
    for sw = 1:nSweeps
        ord = randperm(rs, nN);
        for kN = 1:nN
            nd = ord(kN);
            nb = sVec(adj(nd, :) == 1);
            eLoc = zeros(1, K);
            for c = 1:K; eLoc(c) = nnz(nb == c); end
            qEff = eLoc;
            if ablState >= 1; qEff(ablState) = qEff(ablState) + 1e3; end
            qRaw = exp(-beta * (qEff - min(qEff)));
            qLoc = qRaw / sum(qRaw);

            bIdx  = local_select_KL(Pgrid, qLoc, klTol, ablState, rs);
            rDraw = bins(bIdx).r(randi(rs, bins(bIdx).n));
            sNew  = local_assign_states(rDraw, th);
            sVec(nd) = sNew;

            minE = min(eLoc);
            if nnz(eLoc == minE) == 1
                [~, sOpt] = min(eLoc);
                recAtt(sOpt) = recAtt(sOpt) + 1;
                recHit(sOpt) = recHit(sOpt) + double(sNew == sOpt);
            end
        end
        eNow = 0;
        for e = 1:size(edges, 1)
            if sVec(edges(e, 1)) == sVec(edges(e, 2)); eNow = eNow + 1; end
        end
        if isnan(tts(tr)) && eNow == 0; tts(tr) = sw; end
        if sw > burnSweeps
            ePost(end + 1) = eNow; %#ok<AGROW>
            for s = 1:K
                occCnt(s) = occCnt(s) + nnz(sVec == s);
            end
            for iN = 1:nN
                sCur = sVec(iN);
                confTot(sCur) = confTot(sCur) + 1;
                if any(sVec(adj(iN, :) == 1) == sCur)
                    confHit(sCur) = confHit(sCur) + 1;
                end
            end
        end
    end
end

solveRate = nnz(isfinite(tts)) / nTrials;
finT = tts(isfinite(tts));
if isempty(finT); medTts = Inf; else; medTts = median(finT); end
eMeanPost = mean(ePost);
occ       = occCnt / max(sum(occCnt), 1);
rec       = recHit ./ max(recAtt, 1);
confRate  = confHit ./ max(confTot, 1);
end

function [solveRate, medTts, finalAcc] = local_run_consensus_target( ...
    bins, th, Pgrid, K, sTarget, nN, adj, nTrials, nSweeps, beta, klTol, rs)
tts    = nan(nTrials, 1);
accVec = zeros(nTrials, 1);

for tr = 1:nTrials
    sVec = mod(0:(nN - 1), K) + 1;
    for sw = 1:nSweeps
        ord = randperm(rs, nN);
        for kN = 1:nN
            nd = ord(kN);
            nb = sVec(adj(nd, :) == 1);
            eLoc = zeros(1, K);
            for c = 1:K
                eLoc(c) = -nnz(nb == c) - 1.2 * double(c == sTarget);
            end
            qRaw = exp(-beta * (eLoc - min(eLoc)));
            qLoc = qRaw / sum(qRaw);
            bIdx = local_select_KL(Pgrid, qLoc, klTol, 0, rs);
            rDraw = bins(bIdx).r(randi(rs, bins(bIdx).n));
            sVec(nd) = local_assign_states(rDraw, th);
        end
        if isnan(tts(tr)) && all(sVec == sTarget)
            tts(tr) = sw;
        end
    end
    accVec(tr) = mean(sVec == sTarget);
end
solveRate = nnz(isfinite(tts)) / nTrials;
finT = tts(isfinite(tts));
if isempty(finT); medTts = Inf; else; medTts = median(finT); end
finalAcc = mean(accVec);
end

function cutFrac = local_run_maxkcut(bins, th, Pgrid, K, nN, edges, adj, nTrials, nSweeps, beta, klTol, rs, ablState)
cutVec = zeros(nTrials, 1);
nE = size(edges, 1);
for tr = 1:nTrials
    sVec = ones(1, nN);
    for sw = 1:nSweeps
        ord = randperm(rs, nN);
        for kN = 1:nN
            nd = ord(kN);
            nb = sVec(adj(nd, :) == 1);
            eLoc = zeros(1, K);
            for c = 1:K; eLoc(c) = nnz(nb == c); end
            if ablState >= 1; eLoc(ablState) = eLoc(ablState) + 1e3; end
            qRaw = exp(-beta * (eLoc - min(eLoc)));
            qLoc = qRaw / sum(qRaw);
            bIdx = local_select_KL(Pgrid, qLoc, klTol, ablState, rs);
            rDraw = bins(bIdx).r(randi(rs, bins(bIdx).n));
            sVec(nd) = local_assign_states(rDraw, th);
        end
    end
    nDiff = 0;
    for e = 1:nE
        if sVec(edges(e, 1)) ~= sVec(edges(e, 2)); nDiff = nDiff + 1; end
    end
    cutVec(tr) = nDiff / nE;
end
cutFrac = mean(cutVec);
end

function [pGs, tvdB] = local_run_binary_ising_subset(subB, pPair, thPair, J, PB, gsCodes, beta, nTrials, nSweeps, burnSweeps, rs)
nS  = size(J, 1);
nc  = 2^nS;
cnt = zeros(nc, 1);
[ps, ord] = sort(pPair, 'ascend');
bs = subB(ord);

for tr = 1:nTrials
    mVec = 2 * (rand(rs, 1, nS) > 0.5) - 1;
    for sw = 1:nSweeps
        for sp = randperm(rs, nS)
            Iloc = mVec * J(:, sp);
            pTgt = 1 / (1 + exp(-2 * beta * Iloc));
            if pTgt <= ps(1)
                idx = 1;
            elseif pTgt >= ps(end)
                idx = numel(bs);
            else
                k = find(ps(1:end-1) <= pTgt & ps(2:end) >= pTgt, 1, 'first');
                if isempty(k)
                    [~, idx] = min(abs(ps - pTgt));
                else
                    wHi = (pTgt - ps(k)) / max(ps(k + 1) - ps(k), 1e-9);
                    if rand(rs) < wHi; idx = k + 1; else; idx = k; end
                end
            end
            rDraw = bs(idx).r(randi(rs, bs(idx).n));
            if rDraw >= thPair; mVec(sp) = +1; else; mVec(sp) = -1; end
            if sw > burnSweeps
                cd = sum((mVec + 1) / 2 .* 2.^(0:nS-1));
                cnt(cd + 1) = cnt(cd + 1) + 1;
            end
        end
    end
end
Pemp = cnt / max(sum(cnt), 1);
tvdB = 0.5 * sum(abs(Pemp - PB(:)));
pGs  = sum(Pemp(gsCodes + 1));
end

function [P, m, E] = local_ising_exact(J, h, beta)
h = h(:); n = numel(h);
codes = (0:2^n - 1)';
m = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
E = -0.5 * sum((m * J) .* m, 2) - m * h;
P = exp(-beta * (E - min(E))); P = P / sum(P);
end

function local_plot_benchmark(bicTab, bins, scoreRows, pairRows, Kstar, runId, pngPath)
f = figure('Visible', 'off', 'Position', [50 50 1380 860]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): BIC & Admissibility vs K
ax1 = nexttile(tl);
Ks   = [bicTab.K];
bics = [bicTab.BIC];
adm  = [bicTab.admissible] == 1;
sel  = [bicTab.selected] == 1;
plot(ax1, Ks, bics, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
hold(ax1, 'on');
plot(ax1, Ks(adm), bics(adm), 'bo', 'MarkerFaceColor', [0.2 0.5 0.85], 'MarkerSize', 8, 'DisplayName', 'Admissible K');
if any(~adm)
    plot(ax1, Ks(~adm), bics(~adm), 'rx', 'MarkerSize', 9, 'LineWidth', 1.6, 'DisplayName', 'Rejected (Sep/PeakP)');
end
plot(ax1, Ks(sel), bics(sel), 'gp', 'MarkerFaceColor', [0.1 0.75 0.25], 'MarkerSize', 14, 'DisplayName', sprintf('Selected K* = %d', Kstar));
grid(ax1, 'on'); xlabel(ax1, 'Candidate State Count K'); ylabel(ax1, 'Gaussian BIC (Lower = Better)');
legend(ax1, 'Location', 'best', 'FontSize', 8);
title(ax1, '(a) Real-Data State-Count Discovery (230926)');

% Panel (b): Empirical Selectivity P(s | |V|)
ax2 = nexttile(tl);
vx = [bins.V];
Pemp = vertcat(bins.p_emp);
cols = lines(Kstar);
for s = 1:Kstar
    plot(ax2, vx, Pemp(:, s), 'o-', 'Color', cols(s, :), 'MarkerFaceColor', cols(s, :), ...
        'LineWidth', 1.3, 'DisplayName', sprintf('s=%d (%.0f\\Omega)', s, scoreRows(s).R_med_ohm));
    hold(ax2, 'on');
end
grid(ax2, 'on'); ylim(ax2, [-0.05 1.08]);
xlabel(ax2, 'Attempt |V| (V)'); ylabel(ax2, 'Empirical P(s | |V|)');
legend(ax2, 'Location', 'best', 'FontSize', 7.5);
title(ax2, sprintf('(b) Empirical K*=%d Selectivity Across Real Voltages', Kstar));

% Panel (c): Per-State Problem-Set Scorecard
ax3 = nexttile(tl);
stIdx = 1:Kstar;
Y = [[scoreRows.peak_selectivity]', [scoreRows.P1_recall]', [scoreRows.P2_final_acc]', [scoreRows.P4_mean_binary_Pgs]'];
bar(ax3, stIdx, Y);
grid(ax3, 'on'); ylim(ax3, [0 1.12]);
xLbls = arrayfun(@(r) sprintf('s=%d (%.0f\\Omega)', r.state_s, r.R_med_ohm), scoreRows, 'UniformOutput', false);
set(ax3, 'XTick', stIdx, 'XTickLabel', xLbls);
ylabel(ax3, 'Score / Accuracy (0..1)');
legend(ax3, {'Peak Selectivity', 'P1 Coloring Recall', 'P2 Consensus Acc', 'P4 Pairwise Ising P_{gs}'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 7.5);
title(ax3, '(c) Per-State Solving Scorecard on Real 230926 Samples');

% Panel (d): Pairwise Binary Ising P_gs & Ablation Drop
ax4 = nexttile(tl);
M = nan(Kstar, Kstar);
for p = 1:numel(pairRows)
    a = pairRows(p).state_a; b = pairRows(p).state_b;
    M(a, b) = pairRows(p).mean_Pgs;
    M(b, a) = pairRows(p).mean_Pgs;
end
for s = 1:Kstar; M(s, s) = scoreRows(s).P1_ablation_col_drop; end
imagesc(ax4, M, [0 1]); colormap(ax4, parula); colorbar(ax4);
for r = 1:Kstar
    for c = 1:Kstar
        val = M(r, c);
        if val > 0.55; tc = 'k'; else; tc = 'w'; end
        if r == c
            txt = sprintf('Abl\n-%.0f%%', 100 * val);
        else
            txt = sprintf('%.2f', val);
        end
        text(ax4, c, r, txt, 'HorizontalAlignment', 'center', 'Color', tc, 'FontWeight', 'bold', 'FontSize', 8.5);
    end
end
set(ax4, 'XTick', 1:Kstar, 'XTickLabel', arrayfun(@(s) sprintf('s=%d', s), 1:Kstar, 'UniformOutput', false));
set(ax4, 'YTick', 1:Kstar, 'YTickLabel', arrayfun(@(s) sprintf('s=%d', s), 1:Kstar, 'UniformOutput', false));
title(ax4, '(d) Off-Diag: Pairwise Binary P_{gs} | Diag: P1 Ablation Drop');

title(tl, sprintf('018S R4C4 Empirical K*=%d Discovery & Per-State Benchmark (%s)', Kstar, runId), 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 130);
close(f);
end
