function ana = smtj_multistate_analyze(runDir, opts)
%SMTJ_MULTISTATE_ANALYZE  Qualitative multi-state p-bit analysis for R4C4 runs.
%
%   ana = SMTJ_MULTISTATE_ANALYZE(runDir, opts) reads measurement_data.csv
%   from a RUN_SMTJ run directory (never modifying raw data) and extracts
%   the three core observables required by gemini.md Section 2.1:
%       1. Discrete resistance/conductance plateaus (K = 1..4 states via
%          time-weighted KDE & 1D Gaussian-mixture BIC + hysteresis) and
%          dwell-time statistics per state;
%       2. Bias-modulated state occupancy P_UP(V_bias) and multi-state
%          occupancy P_k(V_bias);
%       3. Empirical K x K Markov state transition matrix T_ij(V_bias).
%   Also audits -0.05 V reference baselines (role 'ref_base') and 0 V rests
%   to detect any irreversible drift.
%
%   Compatible with RUN_SMTJ(..., struct('analyzer', 'smtj_multistate_analyze')).

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'min_rel_sep', 0.015);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_multistate_analyze:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end

runDir = char(runDir);
assert(isfolder(runDir), 'smtj_multistate_analyze:NoRun', 'Run directory not found: %s', runDir);
[~, runId] = fileparts(runDir);
csvFile = fullfile(runDir, 'measurement_data.csv');
assert(isfile(csvFile), 'smtj_multistate_analyze:NoCSV', 'measurement_data.csv missing in %s', runDir);

T = readtable(csvFile, 'VariableNamingRule', 'preserve', 'TextType', 'string');
[st, why] = local_run_status(fullfile(runDir, 'run_summary.txt'));

L = {};
L{end + 1} = sprintf('MULTISTATE P-BIT ANALYSIS | run=%s | status=%s%s | rows=%d', ...
    runId, st, local_paren(why), height(T));

% ---- 1. 0 V offset & -0.05 V baseline drift audit -----------------------
fz = (T.phase == "rest") & (abs(T.V_set_V) < 1e-6) & isfinite(T.I_A);
iZeroMed = 0;
if any(fz)
    iZeroMed = median(T.I_A(fz));
    L{end + 1} = sprintf('zero-bias rest: n=%d, median I0=%+.3g A, max|I0|=%.3g A', ...
        nnz(fz), iZeroMed, max(abs(T.I_A(fz))));
end

fRef = (T.seg_role == "ref_base") & (T.phase == "hold") & isfinite(T.R_ohm);
baseDriftPct = NaN;
rBaseInit = NaN;
rBaseFinal = NaN;
if any(fRef)
    uRef = unique(T.seg_index(fRef), 'stable');
    rMedRef = zeros(numel(uRef), 1);
    for j = 1:numel(uRef)
        sub = fRef & (T.seg_index == uRef(j));
        rMedRef(j) = median(abs(T.R_ohm(sub)));
    end
    rBaseInit  = rMedRef(1);
    rBaseFinal = rMedRef(end);
    baseDriftPct = 100 * (rBaseFinal - rBaseInit) / rBaseInit;
    maxExcPct    = 100 * max(abs(rMedRef - rBaseInit)) / rBaseInit;
    L{end + 1} = sprintf('baseline (-0.05 V ref_base): %d checkpoints, R_init=%.4g Ohm -> R_final=%.4g Ohm (net %+.2f%%, max excursion %.2f%%)', ...
        numel(uRef), rBaseInit, rBaseFinal, baseDriftPct, maxExcPct);
end

% ---- 2. Hold-by-hold discrete state, occupancy & transition matrix ------
fHold = (T.phase == "hold") & (T.seg_role ~= "ref_base") & isfinite(T.R_ohm) & (T.R_ohm > 0);
uSeg = unique(T.seg_index(fHold), 'stable');
holds = struct('seg_index', {}, 'label', {}, 'role', {}, 'V_V', {}, 'n', {}, 'dur_s', {}, ...
    'R_med_ohm', {}, 'R_cv_pct', {}, 'drift_pct', {}, 'n_states', {}, 'state_R_ohm', {}, ...
    'state_occ', {}, 'p_up', {}, 'dwell_mean_s', {}, 'n_transitions', {}, 'trans_matrix', {}, ...
    'dBIC_2v1', {}, 'sep_sigma', {}, 'is_multistate', {});

tmRows = struct('seg_index', {}, 'seg_label', {}, 'V_V', {}, 'n_states', {}, ...
    'from_state', {}, 'to_state', {}, 'from_R_ohm', {}, 'to_R_ohm', {}, 'prob', {}, 'count', {});

for k = 1:numel(uSeg)
    idx = (T.seg_index == uSeg(k)) & fHold;
    ts  = double(T.t_seg_s(idx));
    rv  = double(abs(T.R_ohm(idx)));
    vv  = median(double(T.V_set_V(idx)));
    lab = char(T.seg_label(find(idx, 1, 'first')));
    rol = char(T.seg_role(find(idx, 1, 'first')));
    if numel(rv) < 12; continue; end

    durS = max(ts) - min(ts);
    dtMed = median(diff(ts));
    if ~isfinite(dtMed) || dtMed <= 0; dtMed = 0.08; end

    % Linear drift check vs intrinsic switching
    nHalf = floor(numel(rv) / 2);
    driftPct = 100 * (median(rv(end-nHalf+1:end)) - median(rv(1:nHalf))) / median(rv);

    % Detrended log10(R) for discrete state clustering (1..4 states via BIC)
    xRaw = log10(rv);
    tRel = ts - mean(ts);
    slope = (tRel' * (xRaw - mean(xRaw))) / max(tRel' * tRel, 1e-12);
    xDet = xRaw - slope * tRel + mean(xRaw);

    ms = local_detect_multistate(xDet, rv, dtMed, o.min_rel_sep);

    h = struct( ...
        'seg_index',     double(uSeg(k)), ...
        'label',         lab, ...
        'role',          rol, ...
        'V_V',           vv, ...
        'n',             numel(rv), ...
        'dur_s',         durS, ...
        'R_med_ohm',     median(rv), ...
        'R_cv_pct',      100 * std(rv) / mean(rv), ...
        'drift_pct',     driftPct, ...
        'n_states',      ms.K, ...
        'state_R_ohm',   ms.state_R, ...
        'state_occ',     ms.occ, ...
        'p_up',          ms.p_up, ...
        'dwell_mean_s',  ms.dwell_s, ...
        'n_transitions', ms.n_trans, ...
        'trans_matrix',  ms.Tmat, ...
        'dBIC_2v1',      ms.dBIC_2v1, ...
        'sep_sigma',     ms.sep_sigma, ...
        'is_multistate', ms.is_multistate);
    holds(end + 1) = h; %#ok<AGROW>

    if ms.is_multistate
        stTxt = sprintf('MULTISTATE K=%d | R_states=%s Ohm | P=%s | P_UP=%.3f | mean_dwell=%s s | trans=%d', ...
            ms.K, mat2str(round(ms.state_R, 2)), mat2str(round(ms.occ, 3)), ms.p_up, ...
            mat2str(round(ms.dwell_s, 3)), ms.n_trans);
    else
        stTxt = sprintf('SINGLE-STATE (K=1) | dBIC=%.1f, sep=%.2f sigma | P_UP(median-split)=%.3f', ...
            ms.dBIC_2v1, ms.sep_sigma, ms.p_up);
    end
    L{end + 1} = sprintf('  hold %s (%+.3f V, %.1f s, n=%d): R_med=%.4g Ohm, CV=%.2f%%, drift=%+.2f%% -> %s', ...
        lab, vv, durS, numel(rv), median(rv), h.R_cv_pct, driftPct, stTxt); %#ok<AGROW>

    for iS = 1:ms.K
        for jS = 1:ms.K
            tmRows(end + 1) = struct( ...
                'seg_index',  double(uSeg(k)), ...
                'seg_label',  lab, ...
                'V_V',        vv, ...
                'n_states',   ms.K, ...
                'from_state', iS, ...
                'to_state',   jS, ...
                'from_R_ohm', ms.state_R(iS), ...
                'to_R_ohm',   ms.state_R(jS), ...
                'prob',       ms.Tmat(iS, jS), ...
                'count',      ms.Cmat(iS, jS)); %#ok<AGROW>
        end
    end
end

nMulti = nnz([holds.is_multistate]);
if isempty(holds)
    L{end + 1} = 'SMTJ VERDICT multistate: no hold segments in this run.';
elseif nMulti > 0
    vMulti = unique([holds([holds.is_multistate]).V_V]);
    L{end + 1} = sprintf('SMTJ VERDICT multistate YES: discrete switching detected in %d/%d hold(s) at V = %s V.', ...
        nMulti, numel(holds), mat2str(vMulti, 3));
else
    L{end + 1} = sprintf('SMTJ VERDICT multistate NO: 0/%d hold(s) met discrete multi-state switching criteria.', ...
        numel(holds));
end

ana = struct('run_dir', runDir, 'run_id', runId, 'status', st, 'reason', why, ...
    'i_zero_med_A', iZeroMed, 'r_base_init_ohm', rBaseInit, 'r_base_final_ohm', rBaseFinal, ...
    'base_drift_pct', baseDriftPct, 'holds', holds, 'tm_rows', tmRows, 'lines', {L}, 'files', {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    txtPath = fullfile(o.out_dir, 'multistate_summary.txt');
    fid = fopen(txtPath, 'w');
    if fid > 0
        c = onCleanup(@() fclose(fid));
        fprintf(fid, '%s\n', L{:});
        ana.files{end + 1} = txtPath;
    end
    if ~isempty(holds)
        hCsv = fullfile(o.out_dir, 'hold_metrics.csv');
        local_write_hold_csv(holds, hCsv);
        ana.files{end + 1} = hCsv;
    end
    if ~isempty(tmRows)
        tmCsv = fullfile(o.out_dir, 'transition_matrices.csv');
        writetable(struct2table(tmRows), tmCsv);
        ana.files{end + 1} = tmCsv;
    end
    if o.plots && ~isempty(holds)
        pngPath = fullfile(o.out_dir, 'multistate_report.png');
        try
            local_plot_report(T, holds, runId, pngPath);
            ana.files{end + 1} = pngPath;
        catch
        end
    end
end
end

% ========================================================================
function ms = local_detect_multistate(x, rv, dt, minRelSep)
% Pure base-MATLAB 1D Gaussian Mixture EM for K = 1..4 on log10(R), BIC + hysteresis.
n = numel(x);
mu1 = mean(x);
s1  = max(std(x), 1e-6);
ll1 = sum(-0.5 * log(2 * pi * s1^2) - 0.5 * ((x - mu1) ./ s1).^2);
bic1 = -2 * ll1 + 2 * log(n);

models = cell(4, 1);
bics   = inf(4, 1);
bics(1) = bic1;
models{1} = struct('K', 1, 'mu', mu1, 'sig', s1, 'w', 1);

for K = 2:4
    if n < 15 * K; break; end
    m = local_fit_gmm1d(x, K);
    % Check minimum separation & weight so sub-noise splits are rejected
    relStep = 10.^diff(m.mu) - 1;
    sepSig  = diff(m.mu) ./ sqrt(0.5 * (m.sig(1:end-1).^2 + m.sig(2:end).^2));
    if all(m.w >= 0.03) && all(relStep >= minRelSep) && all(sepSig >= 2.8)
        bics(K) = m.bic;
        models{K} = m;
    else
        models{K} = m; % keep for diagnostics on K=2
    end
end

m2 = models{2};
if ~isempty(m2)
    dBIC_2v1 = bic1 - m2.bic;
    sep2 = (m2.mu(2) - m2.mu(1)) / sqrt(0.5 * (m2.sig(1)^2 + m2.sig(2)^2));
else
    dBIC_2v1 = -Inf;
    sep2 = 0;
end

% Best valid K with delta-BIC >= 10 over K = 1
bestK = 1;
bestBic = bic1 - 10;
for K = 2:4
    if bics(K) < bestBic
        bestBic = bics(K);
        bestK   = K;
    end
end

if bestK == 1
    % Single plateau; also report median-split P_UP for smooth comparator reference
    Cmat  = n - 1;
    Tmat  = 1;
    pUp   = mean(rv > median(rv));
    ms = struct('K', 1, 'state_R', median(rv), 'occ', 1, 'p_up', pUp, ...
        'dwell_s', n * dt, 'n_trans', 0, 'Tmat', Tmat, 'Cmat', Cmat, ...
        'dBIC_2v1', dBIC_2v1, 'sep_sigma', sep2, 'is_multistate', false);
    return;
end

mk = models{bestK};
stSeq = local_hysteresis_assign(x, mk.mu);
nTrans = nnz(diff(stSeq) ~= 0);

% Require >= 4 transitions across states to qualify as dynamic stochastic p-bit switching
if nTrans < 4
    ms = struct('K', 1, 'state_R', median(rv), 'occ', 1, 'p_up', mean(rv > median(rv)), ...
        'dwell_s', n * dt, 'n_trans', nTrans, 'Tmat', 1, 'Cmat', n - 1, ...
        'dBIC_2v1', dBIC_2v1, 'sep_sigma', sep2, 'is_multistate', false);
    return;
end

stateR = zeros(1, bestK);
occ    = zeros(1, bestK);
dwellS = zeros(1, bestK);
for k = 1:bestK
    mask = (stSeq == k);
    occ(k) = mean(mask);
    if any(mask)
        stateR(k) = median(rv(mask));
    else
        stateR(k) = 10^mk.mu(k);
    end
    runs = local_run_lengths(mask);
    if isempty(runs)
        dwellS(k) = 0;
    else
        dwellS(k) = mean(runs) * dt;
    end
end

Cmat = zeros(bestK, bestK);
for t = 1:(n - 1)
    Cmat(stSeq(t), stSeq(t + 1)) = Cmat(stSeq(t), stSeq(t + 1)) + 1;
end
rowSum = sum(Cmat, 2);
Tmat = Cmat ./ max(rowSum, 1);

% P_UP defined as occupancy of the highest-R state (for K=2, AP state; for K>2, sum above lowest or top state)
pUp = sum(occ(2:end));

ms = struct('K', bestK, 'state_R', stateR, 'occ', occ, 'p_up', pUp, ...
    'dwell_s', dwellS, 'n_trans', nTrans, 'Tmat', Tmat, 'Cmat', Cmat, ...
    'dBIC_2v1', dBIC_2v1, 'sep_sigma', sep2, 'is_multistate', true);
end

function m = local_fit_gmm1d(x, K)
n = numel(x);
xs = sort(x);
q = linspace(0, 1, K + 2);
q = q(2:end-1);
mu  = xs(max(1, min(n, round(q * n))))';
sig = repmat(max(std(x) / K, 1e-5), 1, K);
w   = repmat(1 / K, 1, K);
minSig = max(1.4826 * median(abs(diff(x))) / sqrt(2) * 0.35, 1e-5);

llOld = -Inf;
for it = 1:80
    logP = zeros(n, K);
    for k = 1:K
        logP(:, k) = log(max(w(k), 1e-12)) - 0.5 * log(2 * pi * sig(k)^2) - 0.5 * ((x - mu(k)) ./ sig(k)).^2;
    end
    mx = max(logP, [], 2);
    P  = exp(logP - mx);
    sP = sum(P, 2);
    ll = sum(mx + log(sP));
    gam = P ./ sP;
    nk = sum(gam, 1);
    w  = nk / n;
    for k = 1:K
        if nk(k) > 1
            mu(k)  = sum(gam(:, k) .* x) / nk(k);
            v      = sum(gam(:, k) .* (x - mu(k)).^2) / nk(k);
            sig(k) = max(sqrt(v), minSig);
        end
    end
    if abs(ll - llOld) < 1e-6; break; end
    llOld = ll;
end
[mu, ord] = sort(mu);
sig = sig(ord);
w   = w(ord);
nParams = 3 * K - 1;
bic = -2 * llOld + nParams * log(n);
m = struct('K', K, 'mu', mu, 'sig', sig, 'w', w, 'll', llOld, 'bic', bic);
end

function st = local_hysteresis_assign(x, mu)
% Assign states 1..K with 25% deadband hysteresis between adjacent centroids
n = numel(x);
st = zeros(n, 1);
[~, st(1)] = min(abs(x(1) - mu));
for t = 2:n
    cur = st(t - 1);
    [~, near] = min(abs(x(t) - mu));
    if near > cur
        % require crossing 62.5% of the way from cur to cur+1
        thr = mu(cur) + 0.625 * (mu(cur + 1) - mu(cur));
        if x(t) >= thr; cur = near; end
    elseif near < cur
        thr = mu(cur) - 0.625 * (mu(cur) - mu(cur - 1));
        if x(t) <= thr; cur = near; end
    end
    st(t) = cur;
end
end

function runs = local_run_lengths(mask)
d = diff([0; double(mask(:)); 0]);
s = find(d == 1);
e = find(d == -1) - 1;
runs = e - s + 1;
end

function local_write_hold_csv(holds, csvPath)
rows = struct('seg_index', {}, 'label', {}, 'role', {}, 'V_V', {}, 'n', {}, 'dur_s', {}, ...
    'R_med_ohm', {}, 'R_cv_pct', {}, 'drift_pct', {}, 'is_multistate', {}, 'n_states', {}, ...
    'p_up', {}, 'n_transitions', {}, 'dBIC_2v1', {}, 'sep_sigma', {});
for k = 1:numel(holds)
    h = holds(k);
    rows(k) = struct('seg_index', h.seg_index, 'label', h.label, 'role', h.role, 'V_V', h.V_V, ...
        'n', h.n, 'dur_s', h.dur_s, 'R_med_ohm', h.R_med_ohm, 'R_cv_pct', h.R_cv_pct, ...
        'drift_pct', h.drift_pct, 'is_multistate', double(h.is_multistate), 'n_states', h.n_states, ...
        'p_up', h.p_up, 'n_transitions', h.n_transitions, 'dBIC_2v1', h.dBIC_2v1, 'sep_sigma', h.sep_sigma);
end
writetable(struct2table(rows), csvPath);
end

function local_plot_report(T, holds, runId, pngPath)
f = figure('Visible', 'off', 'Position', [80 80 1200 720]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Tile 1: Full R(t) trajectory
ax1 = nexttile(tl);
ok = isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.01);
plot(ax1, T.t_s(ok), abs(T.R_ohm(ok)), '.', 'MarkerSize', 5);
grid(ax1, 'on');
xlabel(ax1, 'Time (s)');
ylabel(ax1, '|R| (\Omega)');
title(ax1, 'Resistance Trajectory');

% Tile 2: R_med and CV vs V_bias
ax2 = nexttile(tl);
vb = [holds.V_V];
rm = [holds.R_med_ohm];
ms = [holds.is_multistate];
hold(ax2, 'on');
plot(ax2, vb(~ms), rm(~ms), 'bo', 'MarkerSize', 6, 'DisplayName', 'Single-state');
if any(ms)
    plot(ax2, vb(ms), rm(ms), 'rs', 'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', 'Multi-state');
end
grid(ax2, 'on');
xlabel(ax2, 'V_{bias} (V)');
ylabel(ax2, 'Median |R| (\Omega)');
legend(ax2, 'Location', 'best');
title(ax2, 'Median R vs Bias');

% Tile 3: P_UP(V_bias)
ax3 = nexttile(tl);
pu = [holds.p_up];
hold(ax3, 'on');
plot(ax3, vb, pu, 'ko-', 'MarkerFaceColor', [0.2 0.5 0.85]);
ylim(ax3, [-0.05 1.05]);
grid(ax3, 'on');
xlabel(ax3, 'V_{bias} (V)');
ylabel(ax3, 'P_{UP}(V_{bias})');
title(ax3, 'State Occupancy P_{UP} vs Bias');

% Tile 4: Latest / strongest multi-state transition matrix (or CV vs bias)
ax4 = nexttile(tl);
if any(ms)
    idxM = find(ms);
    [~, bestJ] = max([holds(idxM).n_transitions]);
    hm = holds(idxM(bestJ));
    imagesc(ax4, hm.trans_matrix, [0 1]);
    colorbar(ax4);
    K = hm.n_states;
    set(ax4, 'XTick', 1:K, 'YTick', 1:K);
    xlabel(ax4, 'State(t + \Delta t)');
    ylabel(ax4, 'State(t)');
    title(ax4, sprintf('Transition Matrix T_{ij} at %+.3f V (K=%d)', hm.V_V, K));
else
    plot(ax4, vb, [holds.R_cv_pct], 'd-', 'Color', [0.8 0.3 0.1], 'MarkerFaceColor', [0.8 0.3 0.1]);
    grid(ax4, 'on');
    xlabel(ax4, 'V_{bias} (V)');
    ylabel(ax4, 'CV (%)');
    title(ax4, 'Relative Fluctuation CV (%) vs Bias');
end

title(tl, sprintf('Multi-State p-bit Report: %s', runId), 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 120);
close(f);
end

function [st, why] = local_run_status(sumFile)
st = 'unknown';
why = '';
if ~isfile(sumFile); return; end
txt = fileread(sumFile);
m1 = regexp(txt, 'status\s*:\s*([^\r\n]+)', 'tokens', 'once');
if ~isempty(m1); st = strtrim(m1{1}); end
m2 = regexp(txt, 'reason\s*:\s*([^\r\n]+)', 'tokens', 'once');
if ~isempty(m2); why = strtrim(m2{1}); end
end

function s = local_paren(x)
if isempty(x); s = ''; else; s = [' (' x ')']; end
end
