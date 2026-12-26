function ana = van_multistate_analyze(runDir, opts)
%VAN_MULTISTATE_ANALYZE  State catalog, dwell stats & transition/rate matrices for BTO-NiFe VAN runs.
%
%   ana = VAN_MULTISTATE_ANALYZE(runDir, opts) reads measurement_data.csv and
%   van_events.csv from a RUN_VAN_MULTISTATE_TEST run directory (never writing
%   to raw data) and exports to opts.out_dir:
%       1. hold_metrics.csv
%       2. transition_matrices.csv (T_ij probabilities & Q_ij rates [1/s])
%       3. state_catalog.csv (all resistance regimes mapped to BTO-NiFe VAN)
%       4. van_multistate_summary.txt
%       5. van_multistate_report.png (4-panel diagnostic & transition heatmap)

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'min_rel_sep', 0.015);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'van_multistate_analyze:UnknownOpt', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end

runDir = char(runDir);
assert(isfolder(runDir), 'van_multistate_analyze:NoRun', 'Run directory not found: %s', runDir);
[~, runId] = fileparts(runDir);

csvFile = fullfile(runDir, 'measurement_data.csv');
assert(isfile(csvFile), 'van_multistate_analyze:NoCSV', 'measurement_data.csv missing in %s', runDir);
T = readtable(csvFile, 'VariableNamingRule', 'preserve', 'TextType', 'string');

evFile = fullfile(runDir, 'van_events.csv');
E = table();
if isfile(evFile)
    E = readtable(evFile, 'VariableNamingRule', 'preserve', 'TextType', 'string');
end

[st, why] = local_run_status(fullfile(runDir, 'run_summary.txt'));

L = {};
L{end + 1} = sprintf('VAN MULTISTATE ANALYSIS | run=%s | status=%s%s | rows=%d', ...
    runId, st, local_paren(why), height(T));

% ---- 1. Hold-by-hold analysis ------------------------------------------
isHold = (abs(T.V_set_V) >= 0.04) & ~startsWith(T.seg_label, "rest_") & ...
         ~startsWith(T.seg_label, "ref_") & ~startsWith(T.seg_label, "chk_") & ...
         ~startsWith(T.seg_label, "ret_") & ~startsWith(T.seg_label, "ramp_") & ...
         ~contains(T.seg_label, "_wk_") & ~endsWith(T.seg_label, "_iv") & ...
         isfinite(T.R_ohm) & (T.R_ohm > 0);
uSeg = unique(T.seg_index(isHold), 'stable');

holds = struct('seg_index', {}, 'phase_name', {}, 'seg_label', {}, 'V_V', {}, 'n', {}, ...
    'dur_s', {}, 'R_med_ohm', {}, 'R_cv_pct', {}, 'drift_pct', {}, 'psd_slope', {}, ...
    'regime', {}, 'K', {}, 'state_R_ohm', {}, 'state_occ', {}, 'p_up', {}, ...
    'dwell_mean_s', {}, 'dwell_med_s', {}, 'n_transitions', {}, 'dBIC_2v1', {}, ...
    'trans_matrix', {}, 'rate_matrix', {}, 'is_multistate', {}, 'used_tail', {}, ...
    't_seg', {}, 'r_abs', {}, 'st_seq', {});

tmRows = struct('phase_name', {}, 'seg_index', {}, 'seg_label', {}, 'V_V', {}, 'n_states', {}, ...
    'from_state', {}, 'to_state', {}, 'from_R_ohm', {}, 'to_R_ohm', {}, ...
    'prob_Tij', {}, 'rate_Qij_hz', {}, 'count', {});

for k = 1:numel(uSeg)
    idx0 = (T.seg_index == uSeg(k)) & isHold;
    if nnz(idx0) < 12; continue; end
    vv  = mode(round(double(T.V_set_V(idx0)), 4));
    idx = idx0 & (abs(double(T.V_set_V) - vv) <= 1.5e-3);
    ts  = double(T.t_s(idx));
    rv  = double(abs(T.R_ohm(idx)));
    pnm = char(T.phase_name(find(idx, 1, 'first')));
    lbl = char(T.seg_label(find(idx, 1, 'first')));
    if numel(rv) < 12; continue; end

    tsRel = ts - ts(1);
    durS  = max(tsRel);
    dtMed = median(diff(tsRel));
    if ~isfinite(dtMed) || dtMed <= 0; dtMed = 0.08; end

    nHalf = floor(numel(rv) / 2);
    driftPct = 100 * (median(rv(end-nHalf+1:end)) - median(rv(1:nHalf))) / max(median(rv), 1e-12);
    psdSlope = local_welch_slope(tsRel, log10(max(rv, 1e-6)));

    ms = local_detect_multistate(tsRel, rv, dtMed, o.min_rel_sep);
    reg = local_classify_regime(median(rv));

    h = struct( ...
        'seg_index',     double(uSeg(k)), ...
        'phase_name',    pnm, ...
        'seg_label',     lbl, ...
        'V_V',           vv, ...
        'n',             numel(rv), ...
        'dur_s',         durS, ...
        'R_med_ohm',     median(rv), ...
        'R_cv_pct',      100 * std(rv) / max(mean(rv), 1e-12), ...
        'drift_pct',     driftPct, ...
        'psd_slope',     psdSlope, ...
        'regime',        reg, ...
        'K',             ms.K, ...
        'state_R_ohm',   ms.state_R, ...
        'state_occ',     ms.occ, ...
        'p_up',          ms.p_up, ...
        'dwell_mean_s',  ms.dwell_mean_s, ...
        'dwell_med_s',   ms.dwell_med_s, ...
        'n_transitions', ms.n_trans, ...
        'dBIC_2v1',      ms.dBIC_2v1, ...
        'trans_matrix',  ms.Tmat, ...
        'rate_matrix',   ms.Qmat, ...
        'is_multistate', ms.is_multistate, ...
        'used_tail',     ms.used_tail, ...
        't_seg',         ms.t_sub, ...
        'r_abs',         ms.r_sub, ...
        'st_seq',        ms.st_seq);
    holds(end + 1) = h; %#ok<AGROW>

    if ms.is_multistate
        tailTag = '';
        if ms.used_tail; tailTag = ' [settled-75%-tail]'; end
        L{end + 1} = sprintf('  [%s] %s (%+.3f V, %.1f s)%s: R_med=%.4g Ohm, K=%d %s Ohm, P=%s, P_UP=%.3f, dwell_mean=%s s, trans=%d (up=%d, dn=%d)', ...
            pnm, lbl, vv, durS, tailTag, h.R_med_ohm, ms.K, mat2str(round(ms.state_R, 2)), ...
            mat2str(round(ms.occ, 3)), ms.p_up, mat2str(round(ms.dwell_mean_s, 3)), ms.n_trans, ms.n_up, ms.n_dn); %#ok<AGROW>
    else
        L{end + 1} = sprintf('  [%s] %s (%+.3f V, %.1f s): R_med=%.4g Ohm [%s], CV=%.2f%%, drift=%+.2f%%, PSD=%.2f (K=1, dBIC=%.1f)', ...
            pnm, lbl, vv, durS, h.R_med_ohm, reg, h.R_cv_pct, driftPct, psdSlope, ms.dBIC_2v1); %#ok<AGROW>
    end

    for iS = 1:ms.K
        for jS = 1:ms.K
            tmRows(end + 1) = struct( ...
                'phase_name', pnm, ...
                'seg_index',  double(uSeg(k)), ...
                'seg_label',  lbl, ...
                'V_V',        vv, ...
                'n_states',   ms.K, ...
                'from_state', iS, ...
                'to_state',   jS, ...
                'from_R_ohm', ms.state_R(iS), ...
                'to_R_ohm',   ms.state_R(jS), ...
                'prob_Tij',   ms.Tmat(iS, jS), ...
                'rate_Qij_hz', ms.Qmat(iS, jS), ...
                'count',      ms.Cmat(iS, jS)); %#ok<AGROW>
        end
    end
end

% ---- 2. State Catalog across all 4 BTO-NiFe VAN regimes ----------------
catalog = local_build_state_catalog(T, holds);
L{end + 1} = 'STATE CATALOG (BTO-NiFe VAN Microstructure Mapping):';
for c = 1:numel(catalog)
    if catalog(c).n_samples > 0
        L{end + 1} = sprintf('  %-20s | n=%4d (%.1f%%) | R_med=%.4g Ohm [%.4g..%.4g] | CV=%.2f%% | %s', ...
            catalog(c).regime, catalog(c).n_samples, 100 * catalog(c).occ_frac, ...
            catalog(c).R_med_ohm, catalog(c).R_min_ohm, catalog(c).R_max_ohm, ...
            catalog(c).mean_cv_pct, catalog(c).physical_inference); %#ok<AGROW>
    end
end

if ~isempty(E)
    L{end + 1} = sprintf('EVENTS LOGGED: %d total (wake=%d, partial=%d, early_exit=%d, high_i_enter=%d, high_i_relaxed=%d, high_i_cooldown=%d)', ...
        height(E), nnz(E.event_kind == "WAKE_SUCCESS"), ...
        nnz(E.event_kind == "WAKE_PARTIAL"), ...
        nnz(E.event_kind == "WAKE_EARLY_EXIT"), ...
        nnz(E.event_kind == "HIGH_CURRENT_ENTER"), ...
        nnz(E.event_kind == "HIGH_CURRENT_RELAXED"), ...
        nnz(E.event_kind == "HIGH_CURRENT_COOLDOWN"));
end

ana = struct( ...
    'run_dir',  runDir, ...
    'out_dir',  o.out_dir, ...
    'run_id',   runId, ...
    'status',   st, ...
    'reason',   why, ...
    'holds',    holds, ...
    'tm_rows',  tmRows, ...
    'catalog',  catalog, ...
    'lines',    {L}, ...
    'files',    {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    txtPath = fullfile(o.out_dir, 'van_multistate_summary.txt');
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
    catCsv = fullfile(o.out_dir, 'state_catalog.csv');
    writetable(struct2table(catalog), catCsv);
    ana.files{end + 1} = catCsv;

    if o.plots && height(T) > 0
        pngPath = fullfile(o.out_dir, 'van_multistate_report.png');
        local_plot_report(T, holds, runId, pngPath);
        ana.files{end + 1} = pngPath;
    end
end
end

% ========================================================================
function ms = local_detect_multistate(tsRel, rv, dt, minRelSep)
ms = local_detect_sub(tsRel, rv, dt, minRelSep, false);
if ~ms.is_multistate && numel(rv) >= 40
    i0 = floor(0.25 * numel(rv)) + 1;
    msTail = local_detect_sub(tsRel(i0:end) - tsRel(i0), rv(i0:end), dt, minRelSep, true);
    if msTail.is_multistate
        ms = msTail;
    end
end
end

function ms = local_detect_sub(tSub, rSub, dt, minRelSep, isTail)
n = numel(rSub);
xRaw = log10(max(rSub(:), 1e-6));
tC   = tSub(:) - mean(tSub);
sl   = (tC' * (xRaw - mean(xRaw))) / max(tC' * tC, 1e-12);
x    = xRaw - sl * tC + mean(xRaw);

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
    relStep = 10.^diff(m.mu) - 1;
    sepSig  = diff(m.mu) ./ sqrt(0.5 * (m.sig(1:end-1).^2 + m.sig(2:end).^2));
    models{K} = m;
    if all(m.w >= 0.03) && all(relStep >= minRelSep) && all(sepSig >= 2.8)
        bics(K) = m.bic;
    end
end

m2 = models{2};
if ~isempty(m2)
    dBIC_2v1 = bic1 - m2.bic;
else
    dBIC_2v1 = -Inf;
end

bestK   = 1;
bestBic = bic1 - 10;
for K = 2:4
    if bics(K) < bestBic
        bestBic = bics(K);
        bestK   = K;
    end
end

if bestK == 1
    ms = struct('K', 1, 'state_R', median(rSub), 'occ', 1, 'p_up', mean(rSub > median(rSub)), ...
        'dwell_mean_s', n * dt, 'dwell_med_s', n * dt, 'n_trans', 0, 'n_up', 0, 'n_dn', 0, ...
        'Tmat', 1, 'Qmat', 0, 'Cmat', n - 1, 'dBIC_2v1', dBIC_2v1, ...
        'is_multistate', false, 'used_tail', isTail, 't_sub', tSub, 'r_sub', rSub, ...
        'st_seq', ones(n, 1));
    return;
end

mk = models{bestK};
stSeq = local_hysteresis_assign(x, mk.mu);
ds     = diff(stSeq);
nTrans = nnz(ds ~= 0);
nUp    = nnz(ds > 0);
nDn    = nnz(ds < 0);

if nUp < 2 || nDn < 2 || nTrans < 4
    ms = struct('K', 1, 'state_R', median(rSub), 'occ', 1, 'p_up', mean(rSub > median(rSub)), ...
        'dwell_mean_s', n * dt, 'dwell_med_s', n * dt, 'n_trans', nTrans, 'n_up', nUp, 'n_dn', nDn, ...
        'Tmat', 1, 'Qmat', 0, 'Cmat', n - 1, 'dBIC_2v1', dBIC_2v1, ...
        'is_multistate', false, 'used_tail', isTail, 't_sub', tSub, 'r_sub', rSub, ...
        'st_seq', ones(n, 1));
    return;
end

stateR   = nan(1, bestK);
occ      = zeros(1, bestK);
dwellMn  = zeros(1, bestK);
dwellMd  = zeros(1, bestK);
totalT   = zeros(bestK, 1);
for k = 1:bestK
    mask = (stSeq == k);
    occ(k) = mean(mask);
    totalT(k) = max(nnz(mask) * dt, dt);
    if any(mask)
        stateR(k) = median(rSub(mask));
    end
    runs = local_run_lengths(mask);
    if ~isempty(runs)
        dwellMn(k) = mean(runs) * dt;
        dwellMd(k) = median(runs) * dt;
    end
end

ordOk = all(isfinite(stateR)) && all(diff(stateR) > 0) && ...
        all(diff(stateR) ./ stateR(1:end-1) >= minRelSep);
if ~ordOk || dBIC_2v1 < 10
    ms = struct('K', 1, 'state_R', median(rSub), 'occ', 1, 'p_up', mean(rSub > median(rSub)), ...
        'dwell_mean_s', n * dt, 'dwell_med_s', n * dt, 'n_trans', nTrans, 'n_up', nUp, 'n_dn', nDn, ...
        'Tmat', 1, 'Qmat', 0, 'Cmat', n - 1, 'dBIC_2v1', dBIC_2v1, ...
        'is_multistate', false, 'used_tail', isTail, 't_sub', tSub, 'r_sub', rSub, ...
        'st_seq', ones(n, 1));
    return;
end

Cmat = zeros(bestK, bestK);
for t = 1:(n - 1)
    Cmat(stSeq(t), stSeq(t + 1)) = Cmat(stSeq(t), stSeq(t + 1)) + 1;
end
Tmat = Cmat ./ max(sum(Cmat, 2), 1);
Qmat = zeros(bestK, bestK);
for i = 1:bestK
    for j = 1:bestK
        if i ~= j
            Qmat(i, j) = Cmat(i, j) / totalT(i);
        end
    end
    Qmat(i, i) = -sum(Qmat(i, :));
end

pUp = sum(occ(2:end));

ms = struct('K', bestK, 'state_R', stateR, 'occ', occ, 'p_up', pUp, ...
    'dwell_mean_s', dwellMn, 'dwell_med_s', dwellMd, 'n_trans', nTrans, ...
    'n_up', nUp, 'n_dn', nDn, 'Tmat', Tmat, 'Qmat', Qmat, 'Cmat', Cmat, ...
    'dBIC_2v1', dBIC_2v1, 'is_multistate', true, 'used_tail', isTail, ...
    't_sub', tSub, 'r_sub', rSub, 'st_seq', stSeq);
end

function m = local_fit_gmm1d(x, K)
n = numel(x);
xs = sort(x);
q = linspace(0, 1, K + 2);
mu  = xs(max(1, min(n, round(q(2:end-1) * n))))';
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
            sig(k) = max(sqrt(sum(gam(:, k) .* (x - mu(k)).^2) / nk(k)), minSig);
        end
    end
    if abs(ll - llOld) < 1e-6; break; end
    llOld = ll;
end
[mu, ord] = sort(mu);
sig = sig(ord);
w   = w(ord);
bic = -2 * llOld + (3 * K - 1) * log(n);
m = struct('K', K, 'mu', mu, 'sig', sig, 'w', w, 'll', llOld, 'bic', bic);
end

function st = local_hysteresis_assign(x, mu)
n = numel(x);
st = zeros(n, 1);
[~, st(1)] = min(abs(x(1) - mu));
for t = 2:n
    cur = st(t - 1);
    [~, near] = min(abs(x(t) - mu));
    if near > cur && x(t) >= mu(cur) + 0.625 * (mu(cur + 1) - mu(cur))
        cur = near;
    elseif near < cur && x(t) <= mu(cur) - 0.625 * (mu(cur) - mu(cur - 1))
        cur = near;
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

function slope = local_welch_slope(t, y)
slope = NaN;
n = numel(y);
if n < 24; return; end
dt = median(diff(t));
if ~isfinite(dt) || dt <= 0; return; end
y = y - mean(y);
nfft = 2^nextpow2(n);
Y = fft(y, nfft);
P = abs(Y(2:floor(nfft/2))).^2;
f = (1:floor(nfft/2)-1)' / (nfft * dt);
keep = (f >= 0.1) & (f <= 4.0) & (P > 0);
if nnz(keep) < 4; return; end
p = polyfit(log10(f(keep)), log10(P(keep)), 1);
slope = p(1);
end

function reg = local_classify_regime(R)
if ~isfinite(R)
    reg = 'Unknown';
elseif R < 100
    reg = 'Metallic_LR';
elseif R <= 50e3
    reg = 'Intermediate_Nanogap';
elseif R <= 5e6
    reg = 'Tunneling_HR';
else
    reg = 'Deep_Trapped_HRS';
end
end

function cat = local_build_state_catalog(T, holds)
regimes = {'Metallic_LR', 'Intermediate_Nanogap', 'Tunneling_HR', 'Deep_Trapped_HRS'};
infs = { ...
    'Direct metallic percolation through bridged Ni-Fe nanopillar(s)', ...
    'Partial percolation / critical BTO interfacial bridge & discrete trap switching', ...
    'Intact nanoscale BTO/interfacial tunnel barrier at pillar tip(s)', ...
    'Pinched-off ferroelectric BTO barrier / oxygen-vacancy depletion (metastable sticking)'};

valid = isfinite(T.R_ohm) & (T.R_ohm > 0) & (abs(T.V_set_V) >= 0.04);
nTot  = max(nnz(valid), 1);

cat = struct('regime', {}, 'n_samples', {}, 'occ_frac', {}, 'R_med_ohm', {}, ...
    'R_min_ohm', {}, 'R_max_ohm', {}, 'mean_cv_pct', {}, 'n_multistate_holds', {}, ...
    'physical_inference', {});

for c = 1:numel(regimes)
    nm = regimes{c};
    m = valid & (T.state_regime == nm);
    nS = nnz(m);
    if nS > 0
        rv = abs(double(T.R_ohm(m)));
        rMed = median(rv); rMin = min(rv); rMax = max(rv);
    else
        rMed = NaN; rMin = NaN; rMax = NaN;
    end
    mh = false(size(holds));
    for j = 1:numel(holds)
        mh(j) = strcmp(holds(j).regime, nm);
    end
    if any(mh)
        meanCv = mean([holds(mh).R_cv_pct], 'omitnan');
        nMs    = nnz([holds(mh).is_multistate]);
    else
        meanCv = NaN;
        nMs    = 0;
    end
    cat(c) = struct( ...
        'regime',             nm, ...
        'n_samples',          nS, ...
        'occ_frac',           nS / nTot, ...
        'R_med_ohm',          rMed, ...
        'R_min_ohm',          rMin, ...
        'R_max_ohm',          rMax, ...
        'mean_cv_pct',        meanCv, ...
        'n_multistate_holds', nMs, ...
        'physical_inference', infs{c});
end
end

function local_write_hold_csv(holds, csvPath)
rows = struct('phase_name', {}, 'seg_index', {}, 'seg_label', {}, 'V_V', {}, 'n', {}, ...
    'dur_s', {}, 'R_med_ohm', {}, 'R_cv_pct', {}, 'drift_pct', {}, 'psd_slope', {}, ...
    'regime', {}, 'is_multistate', {}, 'K', {}, 'state_R_ohm', {}, 'state_occ', {}, ...
    'p_up', {}, 'dwell_mean_s', {}, 'dwell_med_s', {}, 'n_transitions', {}, 'dBIC_2v1', {});
for k = 1:numel(holds)
    h = holds(k);
    rows(k) = struct( ...
        'phase_name',    h.phase_name, ...
        'seg_index',     h.seg_index, ...
        'seg_label',     h.seg_label, ...
        'V_V',           h.V_V, ...
        'n',             h.n, ...
        'dur_s',         h.dur_s, ...
        'R_med_ohm',     h.R_med_ohm, ...
        'R_cv_pct',      h.R_cv_pct, ...
        'drift_pct',     h.drift_pct, ...
        'psd_slope',     h.psd_slope, ...
        'regime',        h.regime, ...
        'is_multistate', double(h.is_multistate), ...
        'K',             h.K, ...
        'state_R_ohm',   mat2str(round(h.state_R_ohm, 2)), ...
        'state_occ',     mat2str(round(h.state_occ, 3)), ...
        'p_up',          h.p_up, ...
        'dwell_mean_s',  mat2str(round(h.dwell_mean_s, 3)), ...
        'dwell_med_s',   mat2str(round(h.dwell_med_s, 3)), ...
        'n_transitions', h.n_transitions, ...
        'dBIC_2v1',      h.dBIC_2v1);
end
writetable(struct2table(rows), csvPath);
end

function local_plot_report(T, holds, runId, pngPath)
f = figure('Visible', 'off', 'Position', [60 60 1320 820]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Full trajectory with HRS holds, <2 V wakeups, and -0.10 V refs
ax1 = nexttile(tl);
ok = isfinite(T.R_ohm) & (T.R_ohm > 0) & (abs(T.V_set_V) >= 0.01);
semilogy(ax1, T.t_s(ok), abs(T.R_ohm(ok)), '.', 'Color', [0.2 0.45 0.85], 'MarkerSize', 5, 'DisplayName', 'All Biases');
hold(ax1, 'on');
fHrs = ok & (T.phase_name == "hrs_hold");
if any(fHrs)
    semilogy(ax1, T.t_s(fHrs), abs(T.R_ohm(fHrs)), 'o', 'Color', [0.65 0.2 0.75], 'MarkerSize', 4, 'DisplayName', 'HRS Hold');
end
fWk = ok & (T.phase_name == "hrs_wakeup");
if any(fWk)
    semilogy(ax1, T.t_s(fWk), abs(T.R_ohm(fWk)), 'g^', 'MarkerSize', 5, 'DisplayName', '<2 V Wakeup');
end
fRef = ok & startsWith(T.seg_label, "ref_");
if any(fRef)
    semilogy(ax1, T.t_s(fRef), abs(T.R_ohm(fRef)), 'ro', 'MarkerSize', 4, 'DisplayName', '-0.10 V Ref');
end
grid(ax1, 'on');
xlabel(ax1, 'Time (s)');
ylabel(ax1, '|R| (\Omega, log scale)');
legend(ax1, 'Location', 'best');
title(ax1, '(a) Full Trajectory: HRS Hold, <2 V Wakeup & Active Regimes');

% Panel (b): Best sustained multi-state R(t) trace
ax2 = nexttile(tl);
msIdx = find([holds.is_multistate]);
bestH = [];
if ~isempty(msIdx)
    s3Ms = msIdx(strcmp({holds(msIdx).phase_name}, 's3_sustain'));
    if ~isempty(s3Ms)
        [~, j] = max([holds(s3Ms).n_transitions]);
        bestH = holds(s3Ms(j));
    else
        [~, j] = max([holds(msIdx).n_transitions]);
        bestH = holds(msIdx(j));
    end
end
if ~isempty(bestH)
    plot(ax2, bestH.t_seg, bestH.r_abs, 'k.-', 'LineWidth', 0.9, 'MarkerSize', 5);
    hold(ax2, 'on');
    cols = lines(bestH.K);
    for s = 1:bestH.K
        yline(ax2, bestH.state_R_ohm(s), '--', sprintf('S%d: %.1f \\Omega', s, bestH.state_R_ohm(s)), ...
            'Color', cols(s, :), 'LineWidth', 1.3);
    end
    grid(ax2, 'on');
    xlabel(ax2, 'Hold Time t_{seg} (s)');
    ylabel(ax2, '|R| (\Omega)');
    title(ax2, sprintf('(b) Best Switching Trace: %s (%+.3f V, K=%d, %d trans)', ...
        bestH.seg_label, bestH.V_V, bestH.K, bestH.n_transitions), 'Interpreter', 'none');
else
    text(ax2, 0.5, 0.5, 'No multi-state hold >= 4 transitions detected', 'HorizontalAlignment', 'center');
    title(ax2, '(b) Discrete Switching Trace');
end

% Panel (c): Bias-modulated occupancy P_UP(V_bias) & multi-state P_k(V_bias)
ax3 = nexttile(tl);
if ~isempty(holds)
    s3All = holds(strcmp({holds.phase_name}, 's3_sustain'));
    if isempty(s3All); s3All = holds; end
    [vb, ord] = sort([s3All.V_V]);
    pu = [s3All(ord).p_up];
    plot(ax3, vb, pu, 'ko-', 'LineWidth', 1.3, 'MarkerFaceColor', [0.2 0.55 0.85], 'DisplayName', 'P_{UP}(V)');
    ylim(ax3, [-0.05 1.05]);
    grid(ax3, 'on');
    xlabel(ax3, 'V_{bias} (V)');
    ylabel(ax3, 'State Occupancy P_{UP}');
    legend(ax3, 'Location', 'best');
    title(ax3, '(c) Bias-Modulated State Occupancy P_{UP}(V_{bias})');
else
    title(ax3, '(c) Bias-Modulated Occupancy');
end

% Panel (d): Transition matrix heatmap T_ij(V*)
ax4 = nexttile(tl);
if ~isempty(bestH)
    Tmat = bestH.trans_matrix;
    K = bestH.K;
    imagesc(ax4, Tmat, [0 1]);
    colorbar(ax4);
    set(ax4, 'XTick', 1:K, 'YTick', 1:K);
    for i = 1:K
        for j = 1:K
            txtCol = 'k';
            if Tmat(i, j) < 0.45; txtCol = 'w'; end
            text(ax4, j, i, sprintf('%.3f', Tmat(i, j)), 'HorizontalAlignment', 'center', ...
                'Color', txtCol, 'FontWeight', 'bold');
        end
    end
    xlabel(ax4, 'Next State j');
    ylabel(ax4, 'Current State i');
    title(ax4, sprintf('(d) Empirical Transition Matrix T_{ij} (%+.3f V, K=%d)', bestH.V_V, K));
else
    text(ax4, 0.5, 0.5, 'Single-state regime (T = [1])', 'HorizontalAlignment', 'center');
    title(ax4, '(d) Empirical Transition Matrix T_{ij}');
end

title(tl, sprintf('BTO-NiFe VAN Multi-State Report: %s', runId), 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 130);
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
