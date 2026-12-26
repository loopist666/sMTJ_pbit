function ana = van_multipillar_analyze(runDir, opts)
%VAN_MULTIPILLAR_ANALYZE  Multi-nanopillar parallel-conductance & K-state analyzer.
%
%   ana = VAN_MULTIPILLAR_ANALYZE(runDir, opts) reads measurement_data.csv
%   and van_events.csv from a VAN run directory (pure base MATLAB; zero
%   toolbox dependencies) and models discrete combinatorial conductance
%   levels K = 2..8 driven by parallel Ni-Fe nanopillars in a BTO matrix
%   (SI HAADF 340 kx combine.tif), without requiring long stable dwell
%   windows or symmetric RTN switching.
%
%   Exports to opts.out_dir:
%       1. multipillar_holds.csv
%       2. multipillar_transition_matrices.csv
%       3. multipillar_dg_quanta.csv
%       4. multipillar_summary.txt
%       5. van_multipillar_report.png

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'min_rel_sep', 0.015, ...
           'min_plat', 2, 'pen_scale', 3.5, 'max_K', 8);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'van_multipillar_analyze:UnknownOpt', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end

runDir = char(runDir);
assert(isfolder(runDir), 'van_multipillar_analyze:NoRun', 'Run directory not found: %s', runDir);
[~, runId] = fileparts(runDir);

csvFile = fullfile(runDir, 'measurement_data.csv');
assert(isfile(csvFile), 'van_multipillar_analyze:NoCSV', 'measurement_data.csv missing in %s', runDir);
T = readtable(csvFile, 'VariableNamingRule', 'preserve', 'TextType', 'string');

evFile = fullfile(runDir, 'van_events.csv');
E = table();
if isfile(evFile)
    E = readtable(evFile, 'VariableNamingRule', 'preserve', 'TextType', 'string');
end

[st, why] = local_run_status(fullfile(runDir, 'run_summary.txt'));

isHold = (abs(T.V_set_V) >= 0.04) & ~startsWith(T.seg_label, "rest_") & ...
         ~startsWith(T.seg_label, "ref_") & ~startsWith(T.seg_label, "chk_") & ...
         ~startsWith(T.seg_label, "ret_") & ~startsWith(T.seg_label, "ramp_") & ...
         ~contains(T.seg_label, "_wk") & ~endsWith(T.seg_label, "_iv") & ...
         isfinite(T.R_ohm) & (T.R_ohm > 0);
uSeg = unique(T.seg_index(isHold), 'stable');

holds  = struct([]);
tmRows = struct([]);
dgRows = struct([]);
L = {};
L{end + 1} = sprintf('VAN MULTI-PILLAR ANALYSIS | run=%s | status=%s%s | rows=%d', ...
    runId, st, local_paren(why), height(T));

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

    gv = 1 ./ max(rv, 1e-6);
    mp = local_analyze_hold(tsRel, gv, rv, dtMed, o);
    reg = local_classify_regime(median(rv));

    h = struct( ...
        'seg_index',              double(uSeg(k)), ...
        'phase_name',             pnm, ...
        'seg_label',              lbl, ...
        'V_V',                    vv, ...
        'n',                      numel(rv), ...
        'dur_s',                  durS, ...
        'G_med_S',                median(gv), ...
        'R_med_ohm',              median(rv), ...
        'K',                      mp.K, ...
        'n_plateaus',             mp.n_plateaus, ...
        'n_transitions',          mp.n_trans, ...
        'n_up',                   mp.n_up, ...
        'n_dn',                   mp.n_dn, ...
        'n_single_step',          mp.n_single, ...
        'n_multi_step',           mp.n_multi, ...
        'asymmetry_index',        mp.asym, ...
        'shannon_entropy_bits',   mp.entropy, ...
        'n_eff_pillars_binary',   ceil(log2(max(mp.K, 1))), ...
        'n_eff_pillars_additive', max(mp.K - 1, 0), ...
        'state_G_S',              mp.state_G, ...
        'state_R_ohm',            mp.state_R, ...
        'dG_quanta_S',            mp.dG_quanta, ...
        'state_occ',              mp.occ, ...
        'dwell_mean_s',           mp.dwell_mean_s, ...
        'dwell_min_s',            mp.dwell_min_s, ...
        'med_abs_dG_step_S',      mp.med_abs_dG_step, ...
        'sigG_S',                 mp.sigG, ...
        'dBIC_best_vs_1',         mp.dBIC, ...
        'regime',                 reg, ...
        'is_multistate',          mp.is_multistate, ...
        'trans_matrix',           mp.Tmat, ...
        'rate_matrix',            mp.Qmat, ...
        't_seg',                  tsRel, ...
        'g_seg',                  gv, ...
        'g_fit',                  mp.g_fit, ...
        'st_seq',                 mp.st_seq);
    if isempty(holds); holds = h; else; holds(end + 1) = h; end %#ok<AGROW>

    if mp.is_multistate
        L{end + 1} = sprintf('  [%s] %s (%+.3f V, %.1f s): K=%d (%d plat, trans=%d [+%.0f/-%.0f, multi=%d], H=%.2f bits), G_states=%s S, dG=%s S, P=%s', ...
            pnm, lbl, vv, durS, mp.K, mp.n_plateaus, mp.n_trans, mp.n_up, mp.n_dn, mp.n_multi, mp.entropy, ...
            local_fmt_vec(mp.state_G, '%.3g'), local_fmt_vec(mp.dG_quanta, '%.2g'), mat2str(round(mp.occ, 3))); %#ok<AGROW>
    else
        L{end + 1} = sprintf('  [%s] %s (%+.3f V, %.1f s): K=1 [%s], G_med=%.3g S (R_med=%.4g Ohm), plat=%d, sigG=%.2g S', ...
            pnm, lbl, vv, durS, reg, median(gv), median(rv), mp.n_plateaus, mp.sigG); %#ok<AGROW>
    end

    for iS = 1:mp.K
        for jS = 1:mp.K
            tr = struct( ...
                'phase_name',  pnm, ...
                'seg_index',   double(uSeg(k)), ...
                'seg_label',   lbl, ...
                'V_V',         vv, ...
                'n_states',    mp.K, ...
                'from_state',  iS, ...
                'to_state',    jS, ...
                'from_G_S',    mp.state_G(iS), ...
                'to_G_S',      mp.state_G(jS), ...
                'delta_G_S',   mp.state_G(jS) - mp.state_G(iS), ...
                'step_order',  jS - iS, ...
                'prob_Tij',    mp.Tmat(iS, jS), ...
                'rate_Qij_hz', mp.Qmat(iS, jS), ...
                'count',       mp.Cmat(iS, jS));
            if isempty(tmRows); tmRows = tr; else; tmRows(end + 1) = tr; end %#ok<AGROW>
        end
    end

    for dIdx = 1:numel(mp.step_rows)
        sr = mp.step_rows(dIdx);
        dr = struct( ...
            'phase_name',   pnm, ...
            'seg_index',    double(uSeg(k)), ...
            'seg_label',    lbl, ...
            'V_V',          vv, ...
            't_step_s',     sr.t_step_s, ...
            'G_before_S',   sr.G_before_S, ...
            'G_after_S',    sr.G_after_S, ...
            'dG_S',         sr.dG_S, ...
            'rel_step_pct', sr.rel_step_pct);
        if isempty(dgRows); dgRows = dr; else; dgRows(end + 1) = dr; end %#ok<AGROW>
    end
end

if ~isempty(holds)
    msMask = [holds.is_multistate];
    nMs = nnz(msMask);
    maxK = max([holds.K]);
    L{end + 1} = sprintf('SUMMARY: %d holds analyzed, %d multi-state (K=2..8), max K=%d, %d total conductance step quanta logged', ...
        numel(holds), nMs, maxK, numel(dgRows));
    if nMs > 0
        msH = holds(msMask);
        [~, rOrd] = sort([msH.K] * 10 + [msH.shannon_entropy_bits] * 2 + [msH.n_transitions] * 0.1, 'descend');
        L{end + 1} = 'TOP MULTI-STATE BIAS WINDOWS:';
        for j = 1:min(5, numel(rOrd))
            hh = msH(rOrd(j));
            L{end + 1} = sprintf('  #%d %-16s (%+.3f V): K=%d, H=%.2f bits, trans=%d (up=%d, dn=%d, multi=%d), N_eff=%d..%d pillars', ...
                j, hh.seg_label, hh.V_V, hh.K, hh.shannon_entropy_bits, hh.n_transitions, ...
                hh.n_up, hh.n_dn, hh.n_multi_step, hh.n_eff_pillars_binary, hh.n_eff_pillars_additive); %#ok<AGROW>
        end
    end
end

if ~isempty(E)
    L{end + 1} = sprintf('EVENTS LOGGED: %d total (wake=%d, high_i_enter=%d, high_i_relaxed=%d, high_i_cooldown=%d)', ...
        height(E), nnz(E.event_kind == "WAKE_SUCCESS"), ...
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
    'dg_rows',  dgRows, ...
    'lines',    {L}, ...
    'files',    {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    txtPath = fullfile(o.out_dir, 'multipillar_summary.txt');
    fid = fopen(txtPath, 'w');
    if fid > 0
        c = onCleanup(@() fclose(fid));
        fprintf(fid, '%s\n', L{:});
        ana.files{end + 1} = txtPath;
    end
    if ~isempty(holds)
        hCsv = fullfile(o.out_dir, 'multipillar_holds.csv');
        local_write_holds_csv(holds, hCsv);
        ana.files{end + 1} = hCsv;
    end
    if ~isempty(tmRows)
        tmCsv = fullfile(o.out_dir, 'multipillar_transition_matrices.csv');
        writetable(struct2table(tmRows), tmCsv);
        ana.files{end + 1} = tmCsv;
    end
    if ~isempty(dgRows)
        dgCsv = fullfile(o.out_dir, 'multipillar_dg_quanta.csv');
        writetable(struct2table(dgRows), dgCsv);
        ana.files{end + 1} = dgCsv;
    end
    if o.plots && height(T) > 0
        pngPath = fullfile(o.out_dir, 'van_multipillar_report.png');
        local_plot_report(T, holds, runId, pngPath);
        ana.files{end + 1} = pngPath;
    end
end
end

% ========================================================================
function mp = local_analyze_hold(tsRel, gv, rv, dt, o)
n = numel(gv);
sigG = max(1.4826 * median(abs(diff(gv))) / sqrt(2), 1e-12);
dynRatio = max(gv) / max(min(gv), 1e-12);
useLinear = (dynRatio <= 4.0);
if useLinear
    yScale = max(median(gv), 1e-12);
    y = gv(:) / yScale;
else
    y = log10(max(gv(:), 1e-12));
end
sigY = max(1.4826 * median(abs(diff(y))) / sqrt(2), 1e-6);

cps = local_binseg(y, gv, sigY, o.min_plat, o.pen_scale, 60, o.min_rel_sep);
bounds = [1; cps(:) + 1; n + 1];
nPlat  = numel(bounds) - 1;
platG  = zeros(nPlat, 1);
platY  = zeros(nPlat, 1);
platLen = zeros(nPlat, 1);
gFit   = zeros(n, 1);
for p = 1:nPlat
    seg = bounds(p):(bounds(p + 1) - 1);
    platG(p)   = median(gv(seg));
    platY(p)   = median(y(seg));
    platLen(p) = numel(seg);
    gFit(seg)  = platG(p);
end

stepRows = struct('t_step_s', {}, 'G_before_S', {}, 'G_after_S', {}, 'dG_S', {}, 'rel_step_pct', {});
dGSteps = zeros(max(nPlat - 1, 0), 1);
for p = 1:(nPlat - 1)
    idxS = bounds(p + 1);
    dgVal = platG(p + 1) - platG(p);
    dGSteps(p) = dgVal;
    relPct = 100 * dgVal / max(platG(p), 1e-12);
    stepRows(p) = struct('t_step_s', tsRel(idxS), 'G_before_S', platG(p), ...
        'G_after_S', platG(p + 1), 'dG_S', dgVal, 'rel_step_pct', relPct);
end
if isempty(dGSteps); medAbsDG = 0; else; medAbsDG = median(abs(dGSteps)); end

if nPlat < 2
    mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG);
    return;
end

% Multi-state GMM clustering across K = 2..o.max_K without linear detrending
mu1  = mean(y);
s1   = max(std(y), 1e-6);
bic1 = -2 * sum(-0.5 * log(2 * pi * s1^2) - 0.5 * ((y - mu1) ./ s1).^2) + 2 * log(n);

bestBic = bic1 - 10;
bestM   = [];
maxK    = min([o.max_K, max(2, nPlat), max(2, floor(n / 6))]);
for K = 2:maxK
    m = local_fit_gmm1d(y, K);
    if useLinear
        gCand = m.mu * yScale;
    else
        gCand = 10.^m.mu;
    end
    relStep = diff(gCand) ./ max(gCand(1:end-1), 1e-12);
    sepSig  = diff(m.mu) ./ sqrt(0.5 * (m.sig(1:end-1).^2 + m.sig(2:end).^2));
    if all(m.w >= 0.005) && all(diff(gCand) > 0) && all(relStep >= o.min_rel_sep) && all(sepSig >= 1.8) && m.bic < bestBic
        bestBic = m.bic;
        bestM   = m;
    end
end

if isempty(bestM)
    mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG);
    return;
end

% Assign each segmented plateau cleanly to nearest state center
platSt = zeros(nPlat, 1);
for p = 1:nPlat
    [~, platSt(p)] = min(abs(platY(p) - bestM.mu));
end
usedIds = unique(platSt, 'sorted');
if numel(usedIds) < 2
    mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG);
    return;
end
% Re-index densely to 1..Kactive so every state in T_ij has >= 1 visit
Kact = numel(usedIds);
stSeq = zeros(n, 1);
for p = 1:nPlat
    seg = bounds(p):(bounds(p + 1) - 1);
    stSeq(seg) = find(usedIds == platSt(p), 1);
end

ds       = diff(stSeq);
nTrans   = nnz(ds ~= 0);
if nTrans < 2
    mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG);
    return;
end

nUp      = nnz(ds > 0);
nDn      = nnz(ds < 0);
nSingle  = nnz(abs(ds) == 1);
nMulti   = nnz(abs(ds) >= 2);
asym     = (nUp - nDn) / max(nUp + nDn, 1);

stateG   = zeros(1, Kact);
stateR   = zeros(1, Kact);
occ      = zeros(1, Kact);
dwellMn  = zeros(1, Kact);
dwellMin = zeros(1, Kact);
totalT   = zeros(Kact, 1);
for k = 1:Kact
    mask = (stSeq == k);
    occ(k)    = mean(mask);
    totalT(k) = max(nnz(mask) * dt, dt);
    stateG(k) = median(gv(mask));
    stateR(k) = median(rv(mask));
    runs      = local_run_lengths(mask);
    dwellMn(k)  = mean(runs) * dt;
    dwellMin(k) = min(runs) * dt;
end

% Enforce strict monotonic ascending stateG ordering after consolidation
[stateG, sOrd] = sort(stateG);
if ~all(diff(stateG) ./ max(stateG(1:end-1), 1e-12) >= o.min_rel_sep)
    mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG);
    return;
end
if ~isequal(sOrd, 1:Kact)
    invOrd = zeros(1, Kact);
    invOrd(sOrd) = 1:Kact;
    stSeq    = invOrd(stSeq)';
    ds       = diff(stSeq);
    nUp      = nnz(ds > 0);
    nDn      = nnz(ds < 0);
    nSingle  = nnz(abs(ds) == 1);
    nMulti   = nnz(abs(ds) >= 2);
    asym     = (nUp - nDn) / max(nUp + nDn, 1);
    stateR   = stateR(sOrd);
    occ      = occ(sOrd);
    dwellMn  = dwellMn(sOrd);
    dwellMin = dwellMin(sOrd);
    totalT   = totalT(sOrd);
end

pPos = occ(occ > 0);
ent  = -sum(pPos .* log2(pPos));

Cmat = zeros(Kact, Kact);
for t = 1:(n - 1)
    Cmat(stSeq(t), stSeq(t + 1)) = Cmat(stSeq(t), stSeq(t + 1)) + 1;
end
Tmat = Cmat ./ max(sum(Cmat, 2), 1);
Qmat = zeros(Kact, Kact);
for i = 1:Kact
    for j = 1:Kact
        if i ~= j
            Qmat(i, j) = Cmat(i, j) / totalT(i);
        end
    end
    Qmat(i, i) = -sum(Qmat(i, :));
end

mp = struct( ...
    'K',               Kact, ...
    'n_plateaus',      nPlat, ...
    'n_trans',         nTrans, ...
    'n_up',            nUp, ...
    'n_dn',            nDn, ...
    'n_single',        nSingle, ...
    'n_multi',         nMulti, ...
    'asym',            asym, ...
    'entropy',         ent, ...
    'state_G',         stateG, ...
    'state_R',         stateR, ...
    'dG_quanta',       diff(stateG), ...
    'occ',             occ, ...
    'dwell_mean_s',    dwellMn, ...
    'dwell_min_s',     dwellMin, ...
    'med_abs_dG_step', medAbsDG, ...
    'sigG',            sigG, ...
    'dBIC',            bic1 - bestBic, ...
    'is_multistate',   true, ...
    'Tmat',            Tmat, ...
    'Qmat',            Qmat, ...
    'Cmat',            Cmat, ...
    'g_fit',           gFit, ...
    'st_seq',          stSeq, ...
    'step_rows',       stepRows);
end

function mp = local_single_state(gv, rv, dt, nPlat, gFit, stepRows, medAbsDG, sigG)
n = numel(gv);
mp = struct( ...
    'K',               1, ...
    'n_plateaus',      nPlat, ...
    'n_trans',         0, ...
    'n_up',            0, ...
    'n_dn',            0, ...
    'n_single',        0, ...
    'n_multi',         0, ...
    'asym',            0, ...
    'entropy',         0, ...
    'state_G',         median(gv), ...
    'state_R',         median(rv), ...
    'dG_quanta',       0, ...
    'occ',             1, ...
    'dwell_mean_s',    n * dt, ...
    'dwell_min_s',     n * dt, ...
    'med_abs_dG_step', medAbsDG, ...
    'sigG',            sigG, ...
    'dBIC',            0, ...
    'is_multistate',   false, ...
    'Tmat',            1, ...
    'Qmat',            0, ...
    'Cmat',            n - 1, ...
    'g_fit',           gFit, ...
    'st_seq',          ones(n, 1), ...
    'step_rows',       stepRows);
end

function cps = local_binseg(y, gv, sigY, minPlat, penScale, maxSegs, minRelSep)
n = numel(y);
S1 = [0; cumsum(y(:))];
S2 = [0; cumsum(y(:).^2)];
pen = penScale * (sigY^2) * log(max(n, 4));
segs = [1, n];
cps  = [];

while size(segs, 1) < maxSegs
    bestGain = -Inf;
    bestRow  = 0;
    bestSp   = 0;
    for r = 1:size(segs, 1)
        a = segs(r, 1);
        b = segs(r, 2);
        len = b - a + 1;
        if len < 2 * minPlat; continue; end
        s1All = S1(b + 1) - S1(a);
        s2All = S2(b + 1) - S2(a);
        sseAll = s2All - (s1All^2) / len;
        spVec = (a + minPlat - 1):(b - minPlat);
        nL = spVec - a + 1;
        nR = b - spVec;
        s1L = S1(spVec + 1) - S1(a);
        s1R = s1All - s1L;
        sseSplit = s2All - (s1L.^2) ./ nL(:) - (s1R.^2) ./ nR(:);
        [mxG, idxMx] = max(sseAll - sseSplit);
        if mxG > bestGain
            spCand = spVec(idxMx);
            mL = mean(y(a:spCand));
            mR = mean(y((spCand + 1):b));
            gL = median(gv(a:spCand));
            gR = median(gv((spCand + 1):b));
            relG = abs(gR - gL) / max(min(gL, gR), 1e-12);
            if mxG > pen && abs(mR - mL) >= 2.2 * sigY && relG >= minRelSep
                bestGain = mxG;
                bestRow  = r;
                bestSp   = spCand;
            end
        end
    end
    if bestRow == 0; break; end
    a0 = segs(bestRow, 1);
    b0 = segs(bestRow, 2);
    segs(bestRow, :) = [a0, bestSp];
    segs(end + 1, :) = [bestSp + 1, b0]; %#ok<AGROW>
    cps(end + 1) = bestSp; %#ok<AGROW>
end
cps = sort(cps);
end

function m = local_fit_gmm1d(x, K)
n  = numel(x);
xs = sort(x(:));
q  = linspace(0, 1, K + 2);
mu = xs(max(1, min(n, round(q(2:end-1) * n))))';
sig = repmat(max(std(x) / K, 1e-5), 1, K);
w   = repmat(1 / K, 1, K);
minSig = max(1.4826 * median(abs(diff(x))) / sqrt(2) * 0.35, 1e-5);
llOld = -Inf;
for it = 1:70
    logP = zeros(n, K);
    for k = 1:K
        logP(:, k) = log(max(w(k), 1e-12)) - 0.5 * log(2 * pi * sig(k)^2) - 0.5 * ((x - mu(k)) ./ sig(k)).^2;
    end
    mx  = max(logP, [], 2);
    P   = exp(logP - mx);
    sP  = sum(P, 2);
    ll  = sum(mx + log(sP));
    gam = P ./ sP;
    nk  = sum(gam, 1);
    w   = nk / n;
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

function runs = local_run_lengths(mask)
d = diff([0; double(mask(:)); 0]);
s = find(d == 1);
e = find(d == -1) - 1;
runs = e - s + 1;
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

function s = local_fmt_vec(v, fmt)
if isempty(v); s = '[]'; return; end
parts = cell(1, numel(v));
for i = 1:numel(v)
    parts{i} = sprintf(fmt, v(i));
end
s = ['[' strjoin(parts, ' ') ']'];
end

function local_write_holds_csv(holds, csvPath)
rows = struct([]);
for k = 1:numel(holds)
    h = holds(k);
    r = struct( ...
        'seg_index',              h.seg_index, ...
        'phase_name',             h.phase_name, ...
        'seg_label',              h.seg_label, ...
        'V_V',                    h.V_V, ...
        'n',                      h.n, ...
        'dur_s',                  h.dur_s, ...
        'G_med_S',                h.G_med_S, ...
        'R_med_ohm',              h.R_med_ohm, ...
        'K',                      h.K, ...
        'n_plateaus',             h.n_plateaus, ...
        'n_transitions',          h.n_transitions, ...
        'n_up',                   h.n_up, ...
        'n_dn',                   h.n_dn, ...
        'n_single_step',          h.n_single_step, ...
        'n_multi_step',           h.n_multi_step, ...
        'asymmetry_index',        h.asymmetry_index, ...
        'shannon_entropy_bits',   h.shannon_entropy_bits, ...
        'n_eff_pillars_binary',   h.n_eff_pillars_binary, ...
        'n_eff_pillars_additive', h.n_eff_pillars_additive, ...
        'state_G_S',              local_fmt_vec(h.state_G_S, '%.4g'), ...
        'state_R_ohm',            local_fmt_vec(h.state_R_ohm, '%.2f'), ...
        'dG_quanta_S',            local_fmt_vec(h.dG_quanta_S, '%.3g'), ...
        'state_occ',              mat2str(round(h.state_occ, 3)), ...
        'dwell_mean_s',           mat2str(round(h.dwell_mean_s, 3)), ...
        'dwell_min_s',            mat2str(round(h.dwell_min_s, 3)), ...
        'med_abs_dG_step_S',      h.med_abs_dG_step_S, ...
        'sigG_S',                 h.sigG_S, ...
        'dBIC_best_vs_1',         h.dBIC_best_vs_1, ...
        'regime',                 h.regime);
    if isempty(rows); rows = r; else; rows(end + 1) = r; end %#ok<AGROW>
end
writetable(struct2table(rows), csvPath);
end

function local_plot_report(T, holds, runId, pngPath)
f = figure('Visible', 'off', 'Position', [60 60 1380 860]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Conductance G(t) across full run
ax1 = nexttile(tl);
ok = isfinite(T.R_ohm) & (T.R_ohm > 0) & (abs(T.V_set_V) >= 0.01);
gvAll = 1 ./ abs(T.R_ohm(ok));
tAll  = T.t_s(ok);
semilogy(ax1, tAll, gvAll, '.', 'Color', [0.18 0.45 0.85], 'MarkerSize', 5, 'DisplayName', 'All Biases');
hold(ax1, 'on');
fRef = ok & startsWith(T.seg_label, "ref_");
if any(fRef)
    semilogy(ax1, T.t_s(fRef), 1 ./ abs(T.R_ohm(fRef)), 'ro', 'MarkerSize', 4, 'DisplayName', '-0.10 V Ref');
end
fWk = ok & (T.phase_name == "hrs_wakeup");
if any(fWk)
    semilogy(ax1, T.t_s(fWk), 1 ./ abs(T.R_ohm(fWk)), 'g^', 'MarkerSize', 5, 'DisplayName', '<2 V Wakeup');
end
grid(ax1, 'on');
xlabel(ax1, 'Time (s)');
ylabel(ax1, 'G = 1/|R| (S, log scale)');
legend(ax1, 'Location', 'best');
title(ax1, '(a) Full Conductance Trajectory G(t)');

% Pick richest multi-state hold (K >= 3 first, then max K + entropy + transitions)
ax2 = nexttile(tl);
msIdx = find([holds.is_multistate]);
bestH = [];
if ~isempty(msIdx)
    sc = [holds(msIdx).K] * 10 + [holds(msIdx).shannon_entropy_bits] * 2 + [holds(msIdx).n_transitions] * 0.1;
    [~, j] = max(sc);
    bestH = holds(msIdx(j));
end
if ~isempty(bestH)
    plot(ax2, bestH.t_seg, bestH.g_seg * 1e3, '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 6, 'DisplayName', 'Measured G(t)');
    hold(ax2, 'on');
    plot(ax2, bestH.t_seg, bestH.g_fit * 1e3, 'k-', 'LineWidth', 1.3, 'DisplayName', 'Piecewise Fit');
    cols = lines(bestH.K);
    for s = 1:bestH.K
        yline(ax2, bestH.state_G_S(s) * 1e3, '--', sprintf('S%d: %.3g mS (%.0f\\Omega)', ...
            s, bestH.state_G_S(s) * 1e3, bestH.state_R_ohm(s)), 'Color', cols(s, :), 'LineWidth', 1.1);
    end
    grid(ax2, 'on');
    xlabel(ax2, 'Hold Time t_{seg} (s)');
    ylabel(ax2, 'Conductance G (mS)');
    title(ax2, sprintf('(b) Richest Multi-Pillar Trace: %s (%+.2f V, K=%d, H=%.2f bits, %d trans)', ...
        bestH.seg_label, bestH.V_V, bestH.K, bestH.shannon_entropy_bits, bestH.n_transitions), 'Interpreter', 'none');
else
    text(ax2, 0.5, 0.5, 'No multi-state hold >= 2 transitions detected', 'HorizontalAlignment', 'center');
    title(ax2, '(b) Multi-Pillar Conductance Trace');
end

% Panel (c): Multi-state richness K(V) and Shannon entropy H(V)
ax3 = nexttile(tl);
if ~isempty(holds)
    [~, ord] = sort([holds.V_V]);
    hs = holds(ord);
    vb = [hs.V_V];
    kv = [hs.K];
    hv = [hs.shannon_entropy_bits];
    yyaxis(ax3, 'left');
    stem(ax3, vb, kv, 'filled', 'LineWidth', 1.3, 'Color', [0.15 0.45 0.85], 'DisplayName', 'Active States K');
    ylabel(ax3, 'Active State Count K');
    ylim(ax3, [0, max(kv) + 1.5]);
    yyaxis(ax3, 'right');
    plot(ax3, vb, hv, 'rs-', 'LineWidth', 1.2, 'MarkerFaceColor', [0.85 0.25 0.2], 'DisplayName', 'Entropy H (bits)');
    ylabel(ax3, 'Shannon Entropy H (bits)');
    ylim(ax3, [0, max([hv, 1]) * 1.25]);
    grid(ax3, 'on');
    xlabel(ax3, 'V_{bias} (V)');
    title(ax3, '(c) Multi-State Richness K(V) & Entropy H(V)');
else
    title(ax3, '(c) Multi-State Richness Across Bias');
end

% Panel (d): K x K Empirical Transition Matrix T_ij(V*)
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
            text(ax4, j, i, sprintf('%.2f', Tmat(i, j)), 'HorizontalAlignment', 'center', ...
                'Color', txtCol, 'FontWeight', 'bold', 'FontSize', max(7, 11 - K));
        end
    end
    xlabel(ax4, 'Next State j');
    ylabel(ax4, 'Current State i');
    title(ax4, sprintf('(d) T_{ij} (%+.2f V, K=%d | single=%d, multi=%d, asym=%+.2f)', ...
        bestH.V_V, K, bestH.n_single_step, bestH.n_multi_step, bestH.asymmetry_index));
else
    text(ax4, 0.5, 0.5, 'Single-state regime (T = [1])', 'HorizontalAlignment', 'center');
    title(ax4, '(d) Empirical Transition Matrix T_{ij}');
end

title(tl, sprintf('BTO-NiFe VAN Multi-Nanopillar Report: %s', runId), 'Interpreter', 'none');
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
