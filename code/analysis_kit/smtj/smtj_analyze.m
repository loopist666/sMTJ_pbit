function ana = smtj_analyze(runDir, opts)
%SMTJ_ANALYZE  Analysis of one sMTJ p-bit run: conformance, p-curves, multi-level write, Ising.
%
%   ana = SMTJ_ANALYZE(runDir) reads a run directory of RUN_SMTJ_TEST (it never
%   writes there) and returns the results. ana = SMTJ_ANALYZE(runDir, opts)
%   with any of
%       out_dir  folder for smtj_analysis.txt, smtj_analysis.mat and the PNG
%                plots ('' = return the struct only; default '')
%       plots    true; false = text and mat only
%       n_boot   200 chains of the ideal Gibbs sampler for the TVD baseline
%       sections cell array, a subset of {'check', 'holds', 'conformance',
%                'pcurves', 'compare', 'mlw', 'gibbs'} (default all); the
%                others are skipped (conformance and mlw use holds, compare
%                and gibbs use pcurves)
%       overview true; false = no smtj_overview.png
%
%   Sections (only for the segments the run has):
%       check        contact and ladder resistance; I at -1 V of the ladder
%                    (state before any prep; reference initial 24.6-27.2 mA)
%       holds        every hold: mean |I|, sigma_resid (causal EMA 2 s), std,
%                    residual AC1, tail fraction, 0.2-3 Hz band RMS, drift,
%                    R = V/I (SMTJ_TRACE_METRICS, windows of SMTJ_REFERENCE)
%       conformance  criteria C1-C4 of SMTJ_REFERENCE on the long -1 V reads
%                    of every cycle: CONFORMS | PARTIAL | NOT
%       pcurves      every calibration (pcurve segment or Gibbs calibration):
%                    P(bit | delta) with Wilson 95 % intervals, logistic fit
%                    (w, d0), gain d(x_dec - B)/d(delta), decision noise and
%                    its lag-1 correlation between consecutive blocks, the
%                    width the noise predicts, w_pred = noise / (1.702 gain),
%                    variants with an EMA baseline and with the first test
%                    reading, residual bit autocorrelation, and a K = 4
%                    multi-valued read (quartiles of x_dec - B at delta = 0)
%       pc_repro     the same curve (tag, V_ref) in different cycles
%       pc_prog      w, d0 and gain versus V_ref and branch
%       mlw          multi-level write: level per write bias (and duration),
%                    repeat spread, branch and P(switch) per write (threshold
%                    halfway between the two reset levels), d' of adjacent
%                    levels, distinguishable levels (d' >= 2 and z >= 3
%                    against the between-read spread: repeats, else the reset
%                    reads of the same branch; and >= 0.5 mA apart),
%                    leave-one-out nearest-centroid accuracy (>= 2 repeats)
%       gibbs        per Gibbs segment: state distribution vs the Boltzmann
%                    law, TVD, KL, P(ground states), <m_i>, <m_i m_j>, energy
%                    AC1, TVD of an ideal sampler with the same sweeps (median,
%                    95th percentile), realized beta_eff and input offset
%                    (logistic fit of the bits vs the input) and the law they
%                    imply, the law the calibration implies with the clip,
%                    and the comparator noise memory: lag-1 correlation of the
%                    block noise (x_dec - B minus the calibration line) for
%                    calibration pairs, Gibbs pairs and Gibbs pairs after
%                    random chopping, with the fraction of chopped blocks
%   ana.lines holds the result lines ("SMTJ VERDICT" lines included);
%   ana.errors lists sections that failed (the others still run).
%
%   See also RUN_SMTJ, RUN_SMTJ_TEST, SMTJ_REFERENCE, SMTJ_TRACE_METRICS,
%   SMTJ_LOGIT_FIT, SMTJ_ISING_EXACT.

if nargin < 2 || isempty(opts); opts = struct(); end
secs = {'check', 'holds', 'conformance', 'pcurves', 'compare', 'mlw', 'gibbs'};
o = struct('out_dir', '', 'plots', true, 'n_boot', 200, 'sections', {secs}, 'overview', true);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_analyze:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
if ischar(o.sections) || isstring(o.sections); o.sections = cellstr(o.sections); end
if ~iscellstr(o.sections) || ~all(ismember(o.sections, secs))
    error('smtj_analyze:BadSections', 'opts.sections must be a subset of {%s}.', strjoin(secs, ', '));
end
runDir = char(runDir);
if ~isfolder(runDir)
    error('smtj_analyze:NoRun', 'Run directory not found: %s', runDir);
end
pf = fullfile(runDir, 'smtj_plan.mat');
if ~isfile(pf)
    error('smtj_analyze:NoPlan', 'smtj_plan.mat is missing in %s.', runDir);
end
S = load(pf, 'plan');
plan = S.plan;
online = struct([]);
if isfile(fullfile(runDir, 'smtj_online.mat'))
    S = load(fullfile(runDir, 'smtj_online.mat'), 'online');
    online = S.online;
end
[~, runId] = fileparts(runDir);
ref = smtj_reference();
T = local_read(fullfile(runDir, 'measurement_data.csv'), {'seg_label', 'seg_kind', 'seg_role', 'phase', 'status'});
D = local_read(fullfile(runDir, 'smtj_decisions.csv'), {'seg_label', 'kind'});
[st, why] = local_status(fullfile(runDir, 'run_summary.txt'));

ana = struct('run_dir', runDir, 'run_id', runId, 'plan_name', plan.name, 'status', st, 'reason', why, ...
    'check', [], 'holds', [], 'conformance', [], 'pcurves', [], 'pc_repro', [], 'pc_prog', [], ...
    'mlw', [], 'gibbs', [], 'lines', {{}}, 'errors', {{}}, 'files', {{}});

nSeg = 0;
if ~isempty(T); nSeg = numel(unique(T.seg_index(isfinite(T.seg_index)))); end
L = {sprintf('run %s: plan %s, status %s%s; %d of %d segments reached, %d readings, %d decisions', ...
    runId, plan.name, st, local_paren(why), nSeg, numel(plan.segs), height(T), height(D))};
for j = 1:numel(online)
    if ~isempty(online(j).stop)
        L{end + 1} = sprintf('stop in segment %d %s: %s', online(j).index, online(j).label, online(j).stop); %#ok<AGROW>
    end
end

for k = 1:numel(secs)
    if ~any(strcmp(secs{k}, o.sections)); continue; end
    try
        switch secs{k}
            case 'check'
                [ana.check, L] = local_check(T, plan, ref, L);
            case 'holds'
                [ana.holds, L] = local_holds(T, plan, ref, L);
            case 'conformance'
                [ana.conformance, L] = local_conformance(ana.holds, ref, L);
            case 'pcurves'
                [ana.pcurves, L] = local_pcurves(T, D, plan, L);
            case 'compare'
                [ana.pc_repro, ana.pc_prog, L] = local_pc_compare(ana.pcurves, L);
            case 'mlw'
                [ana.mlw, L] = local_mlw(ana.holds, L);
            otherwise
                [ana.gibbs, L] = local_gibbs(D, plan, online, ana.pcurves, o.n_boot, L);
        end
    catch ex
        ana.errors{end + 1} = local_err(secs{k}, ex);
        L{end + 1} = sprintf('section %s FAILED: %s', secs{k}, ex.message); %#ok<AGROW>
    end
end
ana.lines = L;

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    if o.plots
        try
            ana.files = local_plots(ana, T, o.out_dir, o.overview);
        catch ex
            ana.errors{end + 1} = local_err('plots', ex);
            ana.lines{end + 1} = sprintf('plots FAILED: %s', ex.message);
        end
    end
    local_write_lines(fullfile(o.out_dir, 'smtj_analysis.txt'), ana.lines);
    save(fullfile(o.out_dir, 'smtj_analysis.mat'), 'ana');
end
end

% ======================================================================== input
function T = local_read(file, textVars)
T = table();
if ~isfile(file); return; end
o = detectImportOptions(file, 'Delimiter', ',', 'VariableNamingRule', 'preserve');
o.VariableNamesLine = 1;
o.DataLines = [2 Inf];
names = o.VariableNames;
txt = names(ismember(names, textVars));
num = names(~ismember(names, textVars));
if ~isempty(txt); o = setvartype(o, txt, 'char'); end
if ~isempty(num); o = setvartype(o, num, 'double'); end
T = readtable(file, o);
end

function [st, why] = local_status(file)
st = 'unknown';
why = '';
if ~isfile(file); return; end
txt = fileread(file);
t = regexp(txt, '^status\s*:\s*([^\r\n]*)', 'tokens', 'once', 'lineanchors');
if ~isempty(t); st = strtrim(t{1}); end
t = regexp(txt, '^reason\s*:\s*([^\r\n]*)', 'tokens', 'once', 'lineanchors');
if ~isempty(t); why = strtrim(t{1}); end
end

% ======================================================================== check
function [C, L] = local_check(T, plan, ref, L)
C = struct('contact_V', NaN, 'contact_R_ohm', NaN, 'contact_status', '', 'ladder', struct([]), ...
    'I_m1V_mA', NaN);
k = find(strcmp({plan.segs.kind}, 'check'), 1);
if isempty(k) || isempty(T); return; end
r = T.seg_index == k;
rc = find(r & strcmp(T.phase, 'contact'), 1);
if ~isempty(rc)
    C.contact_V = T.V_set_V(rc);
    C.contact_R_ohm = T.R_ohm(rc);
    C.contact_status = T.status{rc};
end
rs = r & strcmp(T.phase, 'step');
Vs = unique(T.V_set_V(rs), 'stable');
lad = struct('V', {}, 'R_med_ohm', {}, 'I_med_mA', {}, 'n', {}, 'hits', {});
for v = Vs(:)'
    q = rs & T.V_set_V == v;
    lad(end + 1) = struct('V', v, 'R_med_ohm', median(T.R_ohm(q), 'omitnan'), ...
        'I_med_mA', 1e3 * median(T.I_A(q), 'omitnan'), 'n', nnz(q), 'hits', sum(T.compliance_hit(q))); %#ok<AGROW>
end
C.ladder = lad;
txt = strjoin(arrayfun(@(a) sprintf('%+.2f V %.2f Ohm', a.V, a.R_med_ohm), lad, 'UniformOutput', false), ' | ');
L{end + 1} = sprintf('check: contact %+.3f V R = %.2f Ohm (%s); ladder %s', C.contact_V, C.contact_R_ohm, ...
    C.contact_status, txt);
j = find(abs([lad.V] - ref.read_V) < 1e-9, 1);
if ~isempty(j)
    C.I_m1V_mA = lad(j).I_med_mA;
    L{end + 1} = sprintf(['check: |I| at %.1f V before this run''s preps = %.2f mA (reference initial state ' ...
        '%.1f-%.1f mA, after +1.5 V %.1f-%.1f, after -1.5 V %.1f-%.1f)'], ref.read_V, abs(C.I_m1V_mA), ...
        ref.initial.mean_mA, ref.after_pos15.mean_mA, ref.after_neg15.mean_mA);
end
end

% ======================================================================== holds
function [H, L] = local_holds(T, plan, ref, L)
H = struct([]);
if isempty(T); return; end
for k = 1:numel(plan.segs)
    s = plan.segs(k);
    if ~strcmp(s.kind, 'hold'); continue; end
    r = T.seg_index == k & strcmp(T.phase, 'hold');
    if nnz(r) < 1; continue; end
    t = T.t_s(r);
    I = T.I_A(r);
    dt = median(diff(t));
    if ~isfinite(dt); dt = 0; end
    tt = t - t(1) + dt;
    switch s.role
        case 'read_long'
            win = ref.window_long_s;
        case 'read_short'
            win = ref.window_short_s;
        otherwise
            win = ref.window_other_s;
    end
    m = smtj_trace_metrics(tt, abs(I), win, ref.ema_tau_s);
    h = struct('index', k, 'label', s.label, 'role', s.role, 'tag', s.tag, 'cycle', s.cycle, 'V', s.V, ...
        'info', s.info, 'n', nnz(r), 'T_s', m.T_s, 'mean_mA', 1e3 * m.mean_A, ...
        'sigma_uA', 1e6 * m.sigma_resid_A, 'std_uA', 1e6 * m.std_A, 'ac1', m.ac1_resid, ...
        'tail_frac', m.tail_frac, 'band_uA', 1e6 * m.band_rms_A, 'drift_uA_per_s', 1e6 * m.drift_A_per_s, ...
        'R_med_ohm', median(s.V ./ I, 'omitnan'), 'hit_frac', mean(T.compliance_hit(r), 'omitnan'), ...
        'window', [m.t_lo m.t_hi], 'note', m.window_note, 't', tt, 'I', I);
    if isempty(H); H = h; else; H(end + 1) = h; end %#ok<AGROW>
end
if isempty(H); return; end
show = numel(H) <= 30;
for j = 1:numel(H)
    h = H(j);
    if ~show && ~any(strcmp(h.role, {'read_long', 'read_short', 'prep'})); continue; end
    nt = '';
    if ~isempty(h.note); nt = [' [' h.note ']']; end
    if h.hit_frac > 0; nt = sprintf('%s [compliance %.0f %% of readings]', nt, 100 * h.hit_frac); end
    L{end + 1} = sprintf(['hold %-22s %-10s %+.2f V: mean|I| %7.3f mA, sigma_resid %7.1f uA, std %7.1f uA, ' ...
        'AC1 %+.2f, band %6.1f uA, drift %+6.2f uA/s, R %6.2f Ohm, n %d%s'], h.label, h.role, h.V, ...
        h.mean_mA, h.sigma_uA, h.std_uA, h.ac1, h.band_uA, h.drift_uA_per_s, h.R_med_ohm, h.n, nt); %#ok<AGROW>
end
end

% ======================================================================== conformance
function [C, L] = local_conformance(H, ref, L)
C = struct('verdict', 'n/a', 'cycles', struct([]), 'all_C1', false, 'all_C2', false, 'all_C3', false, ...
    'short', [], 'prep', []);
if isempty(H); return; end
isLong = strcmp({H.role}, 'read_long');
if ~any(isLong); return; end
cr = ref.crit;
cyc = unique([H(isLong).cycle]);
rows = struct('cycle', {}, 'prep_V', {}, 'pos_mA', {}, 'neg_mA', {}, 'gap_mA', {}, 'sig_quiet_uA', {}, ...
    'sig_active_uA', {}, 'ratio', {}, 'C1', {}, 'C2', {}, 'C3', {}, 'note', {});
for c = cyc
    P = H(isLong & [H.cycle] == c & strcmp({H.tag}, 'after_pos'));
    N = H(isLong & [H.cycle] == c & strcmp({H.tag}, 'after_neg'));
    rw = struct('cycle', c, 'prep_V', NaN, 'pos_mA', NaN, 'neg_mA', NaN, 'gap_mA', NaN, 'sig_quiet_uA', NaN, ...
        'sig_active_uA', NaN, 'ratio', NaN, 'C1', false, 'C2', false, 'C3', false, 'note', '');
    if isempty(P) || isempty(N)
        rw.note = 'incomplete cycle (a long read is missing)';
    else
        if isfield(P(1).info, 'prep_V'); rw.prep_V = abs(P(1).info.prep_V); end
        pm = [P.mean_mA];
        nm = [N.mean_mA];
        ps = [P.sigma_uA];
        ns = [N.sigma_uA];
        rw.pos_mA = mean(pm);
        rw.neg_mA = mean(nm);
        rw.gap_mA = rw.pos_mA - rw.neg_mA;
        rw.sig_quiet_uA = median(ps);
        rw.sig_active_uA = median(ns);
        rw.ratio = rw.sig_active_uA / rw.sig_quiet_uA;
        rw.C1 = rw.gap_mA >= cr.C1_min_gap_mA;
        rw.C2 = all(pm >= cr.C2_pos_mA(1) & pm <= cr.C2_pos_mA(2)) && ...
                all(nm >= cr.C2_neg_mA(1) & nm <= cr.C2_neg_mA(2));
        rw.C3 = rw.ratio >= cr.C3_ratio_min && max(ps) < cr.C3_quiet_max_uA && min(ns) > cr.C3_active_min_uA;
        rw.note = sprintf('reads after +prep %s mA, after -prep %s mA; sigma %s / %s uA', ...
            mat2str(pm, 4), mat2str(nm, 4), mat2str(ps, 3), mat2str(ns, 3));
    end
    rows(end + 1) = rw; %#ok<AGROW>
end
C.cycles = rows;
C.all_C1 = all([rows.C1]);
C.all_C2 = all([rows.C2]);
C.all_C3 = all([rows.C3]);
if C.all_C1 && C.all_C2 && C.all_C3
    C.verdict = 'CONFORMS';
elseif C.all_C1 && C.all_C3
    C.verdict = 'PARTIAL';
else
    C.verdict = 'NOT';
end
for j = 1:numel(rows)
    rw = rows(j);
    L{end + 1} = sprintf(['conformance cycle %d (prep +-%.1f V): +prep %.2f mA, -prep %.2f mA, gap %.2f mA ' ...
        '[C1 %s]; bands [%.1f %.1f] / [%.1f %.1f] mA [C2 %s]; sigma quiet %.1f uA, active %.1f uA, ratio %.1f ' ...
        '[C3 %s]; %s'], rw.cycle, rw.prep_V, rw.pos_mA, rw.neg_mA, rw.gap_mA, local_ok(rw.C1), ...
        cr.C2_pos_mA, cr.C2_neg_mA, local_ok(rw.C2), rw.sig_quiet_uA, rw.sig_active_uA, rw.ratio, ...
        local_ok(rw.C3), rw.note); %#ok<AGROW>
end
% informational: short reads and prep currents
sr = strcmp({H.role}, 'read_short');
sp = sr & strcmp({H.tag}, 'after_pos');
sn = sr & strcmp({H.tag}, 'after_neg');
C.short = struct('pos_mA', mean([H(sp).mean_mA]), 'neg_mA', mean([H(sn).mean_mA]));
pr = strcmp({H.role}, 'prep');
pp = pr & [H.V] > 0;
pn = pr & [H.V] < 0;
C.prep = struct('pos_mA', mean([H(pp).mean_mA]), 'neg_mA', mean([H(pn).mean_mA]), ...
    'pos_V', max([H(pp).V, NaN]), 'neg_V', min([H(pn).V, NaN]));
L{end + 1} = sprintf(['conformance info: short reads %.2f / %.2f mA (reference %.1f / %.1f); prep |I| %.1f mA ' ...
    'at %+.2f V, %.1f mA at %+.2f V (reference +-1.5 V: %.1f / %.1f mA, +-2 V clamped at %.0f mA)'], ...
    C.short.pos_mA, C.short.neg_mA, ref.short_after_pos_mA, ref.short_after_neg_mA, C.prep.pos_mA, ...
    C.prep.pos_V, C.prep.neg_mA, C.prep.neg_V, ref.prep_mA.pos15, ref.prep_mA.neg15, ref.prep_mA.pm20);
L{end + 1} = sprintf(['SMTJ VERDICT conformance: %s (C1 gap >= %g mA: %s; C2 bands: %s; C3 sigma ratio >= %g, ' ...
    'quiet < %g uA, active > %g uA: %s; C4 every one of %d cycle(s))'], C.verdict, cr.C1_min_gap_mA, ...
    local_ok(C.all_C1), local_ok(C.all_C2), cr.C3_ratio_min, cr.C3_quiet_max_uA, cr.C3_active_min_uA, ...
    local_ok(C.all_C3), numel(rows));
end

% ======================================================================== p-curves
function [P, L] = local_pcurves(T, D, plan, L)
P = struct([]);
if isempty(D) || ~ismember('kind', D.Properties.VariableNames); return; end
rc = strcmp(D.kind, 'cal');
if ~any(rc); return; end
keys = unique([D.seg_index(rc), D.cal_index(rc)], 'rows');
for g = 1:size(keys, 1)
    k = keys(g, 1);
    ci = keys(g, 2);
    s = plan.segs(k);
    p = s.params;
    pol = sign(s.V);
    r = find(rc & D.seg_index == k & D.cal_index == ci);
    [~, oo] = sort(D.block(r));
    r = r(oo);
    d = D.delta_mV(r);
    y = D.bit(r);
    B = D.baseline_A(r);
    x = D.xdec_A(r);
    blk = D.block(r);
    fit = smtj_logit_fit(d, y);
    lev = unique(d(isfinite(d)))';
    levels = struct('delta_mV', {}, 'n', {}, 'k', {}, 'p', {}, 'lo', {}, 'hi', {});
    for v = lev
        q = d == v & isfinite(y);
        [lo, hi] = local_wilson(sum(y(q)), nnz(q));
        levels(end + 1) = struct('delta_mV', v, 'n', nnz(q), 'k', sum(y(q)), 'p', mean(y(q)), ...
            'lo', lo, 'hi', hi); %#ok<AGROW>
    end
    G = x - B;
    ok = isfinite(d) & isfinite(G);
    gain = NaN;
    noise = NaN;
    nac1 = NaN;
    if nnz(ok) > 3 && numel(unique(d(ok))) > 1
        pc = polyfit(d(ok), G(ok), 1);
        gain = pc(1);
        noise = std(G(ok) - polyval(pc, d(ok)));
        % lag-1 correlation of the decision noise between consecutive blocks
        en = G - polyval(pc, d);
        kp = find([false; diff(blk) == 1] & ok & [false; ok(1:end - 1)]);
        nac1 = local_corr1(en(kp), en(kp - 1));
    end
    wPred = NaN;
    if gain > 0; wPred = noise / (1.702 * gain); end

    % variants from the readings: EMA baseline, first test reading
    fitE = smtj_logit_fit([], []);
    fit1 = fitE;
    if ~isempty(T)
        rr = T.seg_index == k & strcmp(T.phase, 'ref');
        [tr, oo] = sort(T.t_s(rr));
        xr = pol * T.I_A(rr);
        xr = xr(oo);
        br = T.block(rr);
        br = br(oo);
        e = local_ema_series(tr, xr, p.tau_B_s);
        rt = T.seg_index == k & strcmp(T.phase, 'test');
        tb = T.block(rt);
        xt = pol * T.I_A(rt);
        Bema = NaN(size(blk));
        x1 = NaN(size(blk));
        for j = 1:numel(blk)
            i = find(br == blk(j), 1, 'last');
            if ~isempty(i); Bema(j) = e(i); end
            i = find(tb == blk(j), 1, 'first');
            if ~isempty(i); x1(j) = xt(i); end
        end
        yE = double(x > Bema);
        yE(~isfinite(Bema) | ~isfinite(x)) = NaN;
        y1 = double(x1 > B);
        y1(~isfinite(x1) | ~isfinite(B)) = NaN;
        fitE = smtj_logit_fit(d, yE);
        fit1 = smtj_logit_fit(d, y1);
    end

    % residual bit autocorrelation (blocks in time order)
    ac1 = NaN;
    if fit.ok
        res = y - 1 ./ (1 + exp(-(d - fit.d0) / fit.w));
        res = res(isfinite(res));
        if numel(res) > 10 && std(res) > 0
            cc = corrcoef(res(1:end - 1), res(2:end));
            ac1 = cc(1, 2);
        end
    end

    % K = 4 multi-valued read: quartiles of G at delta = 0
    G0 = G(d == 0 & isfinite(G));
    base = 'delta 0';
    if numel(G0) < 8
        G0 = G(isfinite(G));
        base = 'all deltas';
    end
    thr = local_quantile(G0, [0.25 0.5 0.75]);
    lvl = 1 + (G > thr(1)) + (G > thr(2)) + (G > thr(3));
    Pm = NaN(numel(lev), 4);
    ml = NaN(1, numel(lev));
    for i = 1:numel(lev)
        q = d == lev(i) & isfinite(G);
        if ~any(q); continue; end
        Pm(i, :) = accumarray(lvl(q), 1, [4 1])' / nnz(q);
        ml(i) = mean(lvl(q));
    end
    tvdExt = NaN;
    if numel(lev) >= 2; tvdExt = 0.5 * sum(abs(Pm(1, :) - Pm(end, :))); end
    k4 = struct('base', base, 'thr_A', thr, 'deltas_mV', lev, 'P', Pm, 'mean_level', ml, 'tvd_ext', tvdExt);

    pcur = struct('seg_index', k, 'label', s.label, 'kind', s.kind, 'tag', s.tag, 'cycle', s.cycle, ...
        'V_ref', s.V, 'cal_index', ci, 'n', nnz(isfinite(y)), 'levels', levels, 'fit', fit, ...
        'gain_uA_per_mV', 1e6 * gain, 'noise_uA', 1e6 * noise, 'noise_ac1', nac1, 'w_pred_mV', wPred, ...
        'p0', mean(y(d == 0), 'omitnan'), 'ac1', ac1, 'fit_ema', fitE, 'fit_t1', fit1, 'k4', k4, ...
        'baseline', p.baseline);
    if isempty(P); P = pcur; else; P(end + 1) = pcur; end %#ok<AGROW>

    sep = '';
    if fit.separable; sep = ' SEPARABLE (deterministic on this grid: w is a regularized bound)'; end
    L{end + 1} = sprintf(['pcurve %s cal %d (%s, V_ref %+.2f V): n %d, w %.3g +- %.2g mV, d0 %+.3g +- %.2g mV%s' ...
        ' | gain %.3g uA/mV, noise %.3g uA (block lag-1 %+.2f) -> w_pred %.3g mV | P(0) %.2f | bit AC1 %+.2f | ' ...
        'EMA-baseline w %.3g, d0 %+.3g | first-test w %.3g, d0 %+.3g'], s.label, ci, s.tag, s.V, pcur.n, fit.w, ...
        fit.se_w, fit.d0, fit.se_d0, sep, pcur.gain_uA_per_mV, pcur.noise_uA, nac1, wPred, pcur.p0, ac1, ...
        fitE.w, fitE.d0, fit1.w, fit1.d0); %#ok<AGROW>
    L{end + 1} = sprintf(['  K=4 read (%s): thresholds %s uA; mean level %s at delta %s mV; P(level) at ' ...
        'extremes %s / %s; TVD %.2f'], base, mat2str(1e6 * thr, 3), mat2str(ml, 3), mat2str(lev), ...
        mat2str(Pm(1, :), 2), mat2str(Pm(end, :), 2), tvdExt); %#ok<AGROW>
end
end

function [R, G, L] = local_pc_compare(P, L)
R = struct('key', {}, 'cycles', {}, 'w', {}, 'd0', {}, 'z_w', {}, 'z_d0', {}, 'rel_dw', {}, ...
    'reproducible', {}, 'note', {});
G = struct('cycle', {}, 'tag', {}, 'V_ref', {}, 'w', {}, 'se_w', {}, 'd0', {}, 'se_d0', {}, ...
    'separable', {}, 'gain', {}, 'noise', {});
if isempty(P); return; end
Q = P(strcmp({P.kind}, 'pcurve'));
if isempty(Q); return; end
for j = 1:numel(Q)
    q = Q(j);
    G(end + 1) = struct('cycle', q.cycle, 'tag', q.tag, 'V_ref', q.V_ref, 'w', q.fit.w, 'se_w', q.fit.se_w, ...
        'd0', q.fit.d0, 'se_d0', q.fit.se_d0, 'separable', q.fit.separable, 'gain', q.gain_uA_per_mV, ...
        'noise', q.noise_uA); %#ok<AGROW>
end
keys = arrayfun(@(q) sprintf('%s@%+.2fV', q.tag, q.V_ref), Q, 'UniformOutput', false);
uk = unique(keys, 'stable');
for i = 1:numel(uk)
    j = find(strcmp(keys, uk{i}));
    if numel(j) < 2; continue; end
    a = Q(j(1));
    for jj = j(2:end)
        b = Q(jj);
        r = struct('key', uk{i}, 'cycles', [a.cycle b.cycle], 'w', [a.fit.w b.fit.w], 'd0', [a.fit.d0 b.fit.d0], ...
            'z_w', NaN, 'z_d0', NaN, 'rel_dw', NaN, 'reproducible', false, 'note', '');
        if a.fit.separable && b.fit.separable
            r.reproducible = true;
            r.note = 'deterministic (separable) in both';
        elseif a.fit.separable || b.fit.separable
            r.note = 'separable in one cycle only';
        elseif a.fit.ok && b.fit.ok
            r.z_w = (b.fit.w - a.fit.w) / hypot(a.fit.se_w, b.fit.se_w);
            r.z_d0 = (b.fit.d0 - a.fit.d0) / hypot(a.fit.se_d0, b.fit.se_d0);
            wm = 0.5 * (a.fit.w + b.fit.w);
            r.rel_dw = (b.fit.w - a.fit.w) / wm;
            okW = abs(r.z_w) <= 2 || abs(r.rel_dw) <= 0.2;
            okD = abs(r.z_d0) <= 2 || abs(b.fit.d0 - a.fit.d0) <= 0.5 * wm;
            r.reproducible = okW && okD;
        else
            r.note = 'a fit failed';
        end
        R(end + 1) = r; %#ok<AGROW>
        L{end + 1} = sprintf(['pcurve repro %s cycles %d->%d: w %.3g -> %.3g mV (z %+.1f, %+.0f %%), d0 %+.3g -> ' ...
            '%+.3g mV (z %+.1f): %s %s'], r.key, r.cycles, r.w, r.z_w, 100 * r.rel_dw, r.d0, r.z_d0, ...
            local_yes(r.reproducible, 'reproducible', 'NOT reproducible'), r.note); %#ok<AGROW>
    end
end
% programmability: w versus V_ref within a branch, and between branches
cyc = unique([G.cycle]);
progTxt = {};
for c = cyc
    gn = G([G.cycle] == c & strcmp({G.tag}, 'after_neg'));
    if numel(gn) >= 2
        [~, oo] = sort(abs([gn.V_ref]));
        gn = gn(oo);
        progTxt{end + 1} = sprintf('cycle %d after_neg: %s', c, strjoin(arrayfun(@(q) sprintf( ...
            'V_ref %+.2f V w %.3g+-%.2g mV gain %.3g uA/mV noise %.3g uA', q.V_ref, q.w, q.se_w, q.gain, q.noise), ...
            gn, 'UniformOutput', false), '; ')); %#ok<AGROW>
        [wMax, iMax] = max([gn.w]);
        [wMin, iMin] = min([gn.w]);
        z = (wMax - wMin) / hypot(gn(iMax).se_w, gn(iMin).se_w);
        progTxt{end + 1} = sprintf('cycle %d: w range %.3g-%.3g mV over V_ref (z %.1f): %s', c, wMin, wMax, z, ...
            local_yes(z > 3, 'w changes with V_ref', 'no significant change with V_ref')); %#ok<AGROW>
    end
    gp = G([G.cycle] == c & strcmp({G.tag}, 'after_pos'));
    g1 = gn(abs([gn.V_ref] + 1) < 1e-9);
    if ~isempty(gp) && ~isempty(g1)
        progTxt{end + 1} = sprintf('cycle %d branch at -1.00 V: after_pos w %.3g mV%s vs after_neg w %.3g mV', ...
            c, gp(1).w, local_yes(gp(1).separable, ' (separable: deterministic)', ''), g1(1).w); %#ok<AGROW>
    end
end
for j = 1:numel(progTxt)
    L{end + 1} = ['pcurve programmability ' progTxt{j}]; %#ok<AGROW>
end
if ~isempty(R)
    L{end + 1} = sprintf('SMTJ VERDICT pcurve reproducibility: %d of %d repeated curves reproducible', ...
        nnz([R.reproducible]), numel(R));
end
end

% ======================================================================== multi-level write
function [M, L] = local_mlw(H, L)
M = struct('threshold_mA', NaN, 'reset_pos_mA', NaN, 'reset_neg_mA', NaN, 'branch_std_mA', [NaN NaN], ...
    'reads', struct([]), 'groups', struct([]), 'n_distinct', NaN, 'loo_acc', NaN, 'curves', struct([]));
if isempty(H); return; end
iw = find(strcmp({H.role}, 'read_write'));
if isempty(iw); return; end
ir = find(strcmp({H.role}, 'read_reset'));
rv = arrayfun(@(h) local_info(h, 'reset_V'), H(ir));
rp = [H(ir(rv > 0)).mean_mA];
rn = [H(ir(rv < 0)).mean_mA];
M.reset_pos_mA = mean(rp);
M.reset_neg_mA = mean(rn);
M.threshold_mA = 0.5 * (M.reset_pos_mA + M.reset_neg_mA);
L{end + 1} = sprintf(['mlw resets: after +1.5 V %.3f +- %.3f mA (n %d), after -1.5 V %.3f +- %.3f mA (n %d); ' ...
    'branch threshold %.2f mA'], M.reset_pos_mA, local_std(rp), numel(rp), M.reset_neg_mA, local_std(rn), ...
    numel(rn), M.threshold_mA);
reads = struct('write_V', {}, 'write_s', {}, 'repeat', {}, 'mean_mA', {}, 'sigma_uA', {}, 'std_uA', {}, ...
    'quiet', {}, 'switched', {}, 'label', {});
for j = iw
    h = H(j);
    wv = local_info(h, 'write_V');
    qu = h.mean_mA > M.threshold_mA;
    reads(end + 1) = struct('write_V', wv, 'write_s', local_info(h, 'write_s'), ...
        'repeat', local_info(h, 'repeat'), 'mean_mA', h.mean_mA, 'sigma_uA', h.sigma_uA, 'std_uA', h.std_uA, ...
        'quiet', qu, 'switched', (wv > 0 && qu) || (wv < 0 && ~qu), 'label', h.label); %#ok<AGROW>
end
M.reads = reads;
key = [[reads.write_V]', [reads.write_s]'];
[uk, ~, gi] = unique(key, 'rows');
groups = struct('write_V', {}, 'write_s', {}, 'n', {}, 'mean_mA', {}, 'rep_std_mA', {}, 'within_std_mA', {}, ...
    'between_std_mA', {}, 'sigma_uA', {}, 'p_switch', {}, 'p_quiet', {});
for g = 1:size(uk, 1)
    q = reads(gi == g);
    groups(end + 1) = struct('write_V', uk(g, 1), 'write_s', uk(g, 2), 'n', numel(q), ...
        'mean_mA', mean([q.mean_mA]), 'rep_std_mA', local_std([q.mean_mA]), ...
        'within_std_mA', 1e-3 * mean([q.std_uA]), 'between_std_mA', NaN, 'sigma_uA', mean([q.sigma_uA]), ...
        'p_switch', mean([q.switched]), 'p_quiet', mean([q.quiet])); %#ok<AGROW>
end
% Spread of a level between reads: the repeat std (n >= 3), else the spread of
% the reset reads of the same branch (the same -1 V read after every reset),
% never below the within-read std. One read per setting cannot show the
% read-to-read wander of a branch, so the within-read std alone overcounts.
M.branch_std_mA = [local_std(rp), local_std(rn)];
for g = 1:numel(groups)
    sb = NaN;
    if groups(g).n >= 3
        sb = groups(g).rep_std_mA;
    elseif groups(g).mean_mA > M.threshold_mA && numel(rp) >= 3
        sb = M.branch_std_mA(1);
    elseif groups(g).mean_mA <= M.threshold_mA && numel(rn) >= 3
        sb = M.branch_std_mA(2);
    end
    if ~isfinite(sb); sb = 0; end
    groups(g).between_std_mA = max(sb, groups(g).within_std_mA);
end
M.groups = groups;
for g = 1:numel(groups)
    q = groups(g);
    L{end + 1} = sprintf(['mlw write %+.2f V %g s: level %.3f mA (repeat std %.3f mA, n %d), within-read std %.3f mA, ' ...
        'between-read spread used %.3f mA, sigma_resid %.0f uA, P(quiet) %.2f, P(switch) %.2f'], q.write_V, ...
        q.write_s, q.mean_mA, q.rep_std_mA, q.n, q.within_std_mA, q.between_std_mA, q.sigma_uA, q.p_quiet, ...
        q.p_switch); %#ok<AGROW>
end
% separation of the levels: distinct = readable (d' >= 2), not a chance
% difference of the means (z >= 3 with the standard errors of the means) and
% at least minSep apart (a quiet branch wanders by only ~uA between reads,
% which would otherwise make tens of uA count as separate levels)
minSep = 0.5; % mA
[mu, oo] = sort([groups.mean_mA]);
sg = [groups.between_std_mA];
sg = sg(oo);
ng = [groups.n];
ng = ng(oo);
nd = 1;
last = 1;
dp = NaN(1, numel(mu) - 1);
for i = 2:numel(mu)
    dp(i - 1) = (mu(i) - mu(i - 1)) / sqrt(0.5 * (sg(i)^2 + sg(i - 1)^2));
    dl = mu(i) - mu(last);
    dpl = dl / sqrt(0.5 * (sg(i)^2 + sg(last)^2));
    zl = dl / sqrt(sg(i)^2 / ng(i) + sg(last)^2 / ng(last));
    if dpl >= 2 && zl >= 3 && dl >= minSep
        nd = nd + 1;
        last = i;
    end
end
M.n_distinct = nd;
M.min_sep_mA = minSep;
% leave-one-out nearest centroid (needs repeats)
acc = NaN;
if any([groups.n] >= 2)
    hit = [];
    for j = 1:numel(reads)
        others = setdiff(1:numel(reads), j);
        if ~any(gi(others) == gi(j)); continue; end
        cen = NaN(1, numel(groups));
        for g = 1:numel(groups)
            q = others(gi(others) == g);
            if ~isempty(q); cen(g) = mean([reads(q).mean_mA]); end
        end
        [~, gp] = min(abs(cen - reads(j).mean_mA));
        hit(end + 1) = gp == gi(j); %#ok<AGROW>
    end
    if ~isempty(hit); acc = mean(hit); end
end
M.loo_acc = acc;
% write probability curves P(switch | |V_write|) per polarity (18 s writes)
curves = struct('polarity', {}, 'fit', {}, 'V_mV', {}, 'p', {});
for sgn = [1 -1]
    q = reads(sign([reads.write_V]) == sgn & [reads.write_s] == mode([reads.write_s]));
    if numel(unique([q.write_V])) < 3; continue; end
    fit = smtj_logit_fit(1e3 * abs([q.write_V]), double([q.switched]));
    curves(end + 1) = struct('polarity', sgn, 'fit', fit, 'V_mV', 1e3 * abs([q.write_V]), ...
        'p', double([q.switched])); %#ok<AGROW>
    if fit.ok
        L{end + 1} = sprintf('mlw write curve %s: P(switch) = 1/2 at |V| %.0f mV, width %.0f mV%s', ...
            local_yes(sgn > 0, '(+, toward quiet)', '(-, toward active)'), fit.d0, fit.w, ...
            local_yes(fit.separable, ' (separable: a threshold, not a probability)', '')); %#ok<AGROW>
    else
        L{end + 1} = sprintf('mlw write curve %s: P(switch) %s at |V| %s mV (no logistic fit)', ...
            local_yes(sgn > 0, '(+)', '(-)'), mat2str(double([q.switched]), 2), mat2str(1e3 * abs([q.write_V]))); %#ok<AGROW>
    end
end
M.curves = curves;
L{end + 1} = sprintf(['SMTJ VERDICT mlw: %d distinguishable read level(s) from %d write setting(s) (d'' >= 2 ' ...
    'and z >= 3 against the between-read spread and >= %g mA apart; branch spread quiet %s / active %s mA from ' ...
    'the reset reads); adjacent d'' %s; leave-one-out accuracy %s'], nd, numel(groups), minSep, ...
    local_num(M.branch_std_mA(1), '%.3f'), local_num(M.branch_std_mA(2), '%.3f'), mat2str(dp, 3), ...
    local_num(acc, '%.2f'));
end

% ======================================================================== Gibbs
function [G, L] = local_gibbs(D, plan, online, P, nBoot, L)
G = struct([]);
ks = find(strcmp({plan.segs.kind}, 'gibbs'));
for k = ks
    s = plan.segs(k);
    p = s.params;
    J = p.J;
    h = p.h(:)';
    n = numel(h);
    beta = p.beta;
    g = struct('seg_index', k, 'label', s.label, 'problem', p.problem, 'beta', beta, 'n_sweeps', 0, ...
        'burn', 0, 'skipped', false, 'skip_reason', '', 'emp', [], 'boltzmann', [], 'tvd', NaN, 'kl', NaN, ...
        'p_gs_emp', NaN, 'p_gs_exact', NaN, 'mean_m_emp', [], 'mean_m_exact', [], 'corr_emp', [], ...
        'corr_exact', [], 'ac1_E', NaN, 'tvd_ideal_med', NaN, 'tvd_ideal_p95', NaN, 'beta_eff', NaN, ...
        'se_beta_eff', NaN, 'offset_I', NaN, 'model_eff', [], 'tvd_model_eff', NaN, 'model_clip', [], ...
        'tvd_clip', NaN, 'cal_w', [], 'cal_d0', [], 'w_used', [], 'noise_ac1_cal', NaN, ...
        'noise_ac1_gibbs', NaN, 'noise_ac1_eff', NaN, 'noise_ac1_n', 0, 'chop_frac', NaN, ...
        'verdict', 'not reached');
    if isstruct(online) && ~isempty(online)
        j = find([online.index] == k, 1);
        if ~isempty(j) && isfield(online(j).info, 'skipped') && online(j).info.skipped
            g.skipped = true;
            g.skip_reason = online(j).info.skip_reason;
            g.verdict = 'skipped';
        end
    end
    if ~isempty(P)
        pk = P([P.seg_index] == k);
        g.cal_w = arrayfun(@(q) q.fit.w, pk);
        g.cal_d0 = arrayfun(@(q) q.fit.d0, pk);
    else
        pk = struct([]);
    end
    r = [];
    if ~isempty(D); r = find(strcmp(D.kind, 'gibbs') & D.seg_index == k); end
    if isempty(r)
        if g.skipped
            L{end + 1} = sprintf('SMTJ VERDICT ising %s: SKIPPED (%s)', s.label, g.skip_reason); %#ok<AGROW>
        end
        if isempty(G); G = g; else; G(end + 1) = g; end %#ok<AGROW>
        continue;
    end
    [~, oo] = sort(D.block(r));
    r = r(oo);
    states = D.state_code(r(D.spin(r) == n));
    states = states(isfinite(states));
    ns = numel(states);
    burn = floor(0.1 * ns);
    keep = states(burn + 1:end);
    [Pex, mm, E] = smtj_ising_exact(J, h, beta);
    emp = accumarray(keep + 1, 1, [2^n 1]) / max(numel(keep), 1);
    g.n_sweeps = ns;
    g.burn = burn;
    g.emp = emp;
    g.boltzmann = Pex;
    g.tvd = 0.5 * sum(abs(emp - Pex));
    q = emp > 0;
    g.kl = sum(emp(q) .* log(emp(q) ./ Pex(q)));
    gs = E <= min(E) + 1e-9;
    g.p_gs_emp = sum(emp(gs));
    g.p_gs_exact = sum(Pex(gs));
    Mk = local_decode(keep, n);
    g.mean_m_emp = mean(Mk, 1);
    g.mean_m_exact = (Pex' * mm);
    g.corr_emp = (Mk' * Mk) / max(size(Mk, 1), 1);
    g.corr_exact = mm' * (mm .* Pex);
    Ek = E(keep + 1);
    if numel(Ek) > 10 && std(Ek) > 0
        cc = corrcoef(Ek(1:end - 1), Ek(2:end));
        g.ac1_E = cc(1, 2);
    end
    tv = local_ideal_tvd(J, h, beta, ns, burn, nBoot, Pex);
    g.tvd_ideal_med = local_quantile(tv, 0.5);
    g.tvd_ideal_p95 = local_quantile(tv, 0.95);
    % realized temperature and offset: P(bit | input) = 1 / (1 + exp(-2 beta_eff (input - offset)))
    fb = smtj_logit_fit(D.input(r), D.bit(r));
    betaNote = '';
    if fb.ok && ~fb.separable
        g.beta_eff = 1 / (2 * fb.w);
        g.se_beta_eff = fb.se_w / (2 * fb.w^2);
        g.offset_I = fb.d0;
        g.model_eff = smtj_ising_exact(J, h - fb.d0, g.beta_eff);
        g.tvd_model_eff = 0.5 * sum(abs(emp - g.model_eff));
    elseif fb.separable
        betaNote = ' (beta_eff not estimable: every bit followed the sign of its input, separable)';
    else
        betaNote = ' (beta_eff not estimable: logistic fit of the bits failed)';
    end
    % the law the calibration in use implies with the clip at +-dmax (the
    % logged (w, d0) that set delta, else the most used calibration's fit)
    w = NaN;
    d0 = NaN;
    if ismember('w_used_mV', D.Properties.VariableNames) && any(isfinite(D.w_used_mV(r)))
        g.w_used = unique(D.w_used_mV(r(isfinite(D.w_used_mV(r)))), 'stable')';
        w = median(D.w_used_mV(r), 'omitnan');
        d0 = median(D.d0_used_mV(r), 'omitnan');
    else
        ci = mode(D.cal_index(r));
        pc = pk([pk.cal_index] == ci);
        if ~isempty(pc) && pc(1).fit.ok
            w = pc(1).fit.w;
            d0 = pc(1).fit.d0;
        end
    end
    if isfinite(w) && isfinite(d0)
        dm = p.dmax_mV;
        pfun = @(I) 1 ./ (1 + exp(-(min(max(d0 + 2 * beta * w * I, -dm), dm) - d0) / w));
        g.model_clip = local_scan_stationary(J, h, pfun);
        g.tvd_clip = 0.5 * sum(abs(g.model_clip - Pex));
    end
    % comparator noise memory (correlated block noise acts as a coupling
    % between consecutively updated spins unless the blocks are chopped)
    [g.noise_ac1_cal, g.noise_ac1_gibbs, g.noise_ac1_eff, g.noise_ac1_n, g.chop_frac] = local_noise_ac1(D, k);
    if g.tvd <= g.tvd_ideal_p95
        g.verdict = 'matches the Boltzmann law (within the ideal-sampler spread)';
    elseif g.tvd <= g.tvd_ideal_p95 + 0.1
        g.verdict = 'close to the Boltzmann law';
    else
        g.verdict = 'BIASED (TVD above the ideal-sampler spread + 0.1)';
    end
    if isempty(G); G = g; else; G(end + 1) = g; end %#ok<AGROW>
    L{end + 1} = sprintf(['gibbs %s (%s, beta %.2g): %d sweeps (burn-in %d), TVD %.3f vs Boltzmann (ideal sampler ' ...
        'median %.3f, p95 %.3f), KL %.3f, P(ground states) %.3f (exact %.3f), energy AC1 %+.2f'], s.label, ...
        p.problem, beta, ns, burn, g.tvd, g.tvd_ideal_med, g.tvd_ideal_p95, g.kl, g.p_gs_emp, g.p_gs_exact, ...
        g.ac1_E); %#ok<AGROW>
    L{end + 1} = sprintf(['  <m> %s (exact %s); beta_eff %.2f +- %.2f (target %.2f)%s, input offset %+.2f, TVD to ' ...
        'the beta_eff law %.3f; clip-model TVD %.3g; calibrations w %s mV, d0 %s mV; w used %s mV'], ...
        mat2str(g.mean_m_emp, 2), mat2str(g.mean_m_exact', 2), g.beta_eff, g.se_beta_eff, beta, betaNote, ...
        g.offset_I, g.tvd_model_eff, g.tvd_clip, mat2str(g.cal_w, 3), mat2str(g.cal_d0, 3), ...
        mat2str(g.w_used, 3)); %#ok<AGROW>
    L{end + 1} = sprintf('  states %s: empirical %s, Boltzmann %s', local_codes(n), mat2str(emp', 2), ...
        mat2str(Pex', 2)); %#ok<AGROW>
    if g.chop_frac > 0
        chopTxt = sprintf('after chopping %+.2f (%.0f %% of the Gibbs blocks chopped)', g.noise_ac1_eff, ...
            100 * g.chop_frac);
    else
        chopTxt = 'no chopping';
    end
    L{end + 1} = sprintf(['  block noise lag-1 correlation (x_dec - B minus the calibration line): calibration ' ...
        '%+.2f, Gibbs %+.2f, %s; %d Gibbs pairs'], g.noise_ac1_cal, g.noise_ac1_gibbs, chopTxt, ...
        g.noise_ac1_n); %#ok<AGROW>
    L{end + 1} = sprintf('SMTJ VERDICT ising %s: %s', s.label, g.verdict); %#ok<AGROW>
end
% programmable temperature: the same problem at two or more beta
if numel(G) >= 2
    pr = {G.problem};
    for u = unique(pr)
        gg = G(strcmp(pr, u{1}) & isfinite([G.beta_eff]));
        b = [gg.beta];
        if numel(unique(b)) < 2; continue; end
        [~, oo] = sort(b);
        gg = gg(oo);
        ratio = gg(end).beta_eff / gg(1).beta_eff;
        L{end + 1} = sprintf('SMTJ VERDICT ising temperature %s: beta %s -> beta_eff %s; ratio %.2f (target %.2f)', ...
            u{1}, mat2str([gg.beta], 3), mat2str([gg.beta_eff], 3), ratio, gg(end).beta / gg(1).beta); %#ok<AGROW>
    end
end
end

function [aCal, aGib, aEff, nG, fChop] = local_noise_ac1(D, k)
% Lag-1 correlation of the comparator noise e = (x_dec - B) - (a + gain delta)
% between consecutive blocks of segment k (line fitted to the segment's
% calibration blocks): calibration pairs, Gibbs pairs, and Gibbs pairs of the
% effective noise c e (c = chop sign of the block, 1 if the column is
% missing); nG Gibbs pairs; fChop = fraction of Gibbs blocks with c = -1.
aCal = NaN;
aGib = NaN;
aEff = NaN;
nG = 0;
fChop = NaN;
r = find(D.seg_index == k & isfinite(D.xdec_A) & isfinite(D.baseline_A) & isfinite(D.delta_mV));
if isempty(r); return; end
[~, o] = sort(D.block(r));
r = r(o);
isCal = strcmp(D.kind(r), 'cal');
isG = strcmp(D.kind(r), 'gibbs');
x = D.delta_mV(r);
y = D.xdec_A(r) - D.baseline_A(r);
c = ones(numel(r), 1);
if ismember('chop', D.Properties.VariableNames)
    cc = D.chop(r);
    c(isfinite(cc)) = cc(isfinite(cc));
end
if any(isG); fChop = mean(c(isG) < 0); end
if nnz(isCal) < 3 || numel(unique(x(isCal))) < 2; return; end
pc = polyfit(x(isCal), y(isCal), 1);
e = y - polyval(pc, x);
pair = [false; diff(D.block(r)) == 1];
kc = find(pair & isCal & [false; isCal(1:end - 1)]);
kg = find(pair & isG & [false; isG(1:end - 1)]);
aCal = local_corr1(e(kc), e(kc - 1));
aGib = local_corr1(e(kg), e(kg - 1));
aEff = local_corr1(c(kg) .* e(kg), c(kg - 1) .* e(kg - 1));
nG = numel(kg);
end

function r = local_corr1(a, b)
% Pearson correlation (NaN for fewer than 10 pairs or zero spread).
r = NaN;
if numel(a) < 10; return; end
a = a - mean(a);
b = b - mean(b);
den = sqrt(sum(a .^ 2) * sum(b .^ 2));
if den > 0; r = sum(a .* b) / den; end
end

function tv = local_ideal_tvd(J, h, beta, nSweeps, burn, nChains, Pex)
% TVD of exact sequential Gibbs chains of the same length (finite-sample spread).
tv = NaN(nChains, 1);
if nSweeps < 1; return; end
rs = RandStream('mt19937ar', 'Seed', 7);
n = numel(h);
w2 = 2 .^ (0:n - 1);
for c = 1:nChains
    m = 2 * double(rand(rs, 1, n) > 0.5) - 1;
    cnt = zeros(2^n, 1);
    for sw = 1:nSweeps
        for i = 1:n
            I = h(i) + J(i, :) * m';
            m(i) = 2 * double(rand(rs) < 1 / (1 + exp(-2 * beta * I))) - 1;
        end
        if sw > burn
            code = sum((m + 1) / 2 .* w2);
            cnt(code + 1) = cnt(code + 1) + 1;
        end
    end
    tv(c) = 0.5 * sum(abs(cnt / max(sum(cnt), 1) - Pex));
end
end

function st = local_scan_stationary(J, h, pfun)
% Stationary law of the sequential-scan kernel with P(m_i = +1) = pfun(I_i).
n = numel(h);
N = 2^n;
M = local_decode((0:N - 1)', n);
w2 = 2 .^ (0:n - 1);
K = eye(N);
for i = 1:n
    Ki = zeros(N);
    for s = 1:N
        m = M(s, :);
        p = pfun(h(i) + J(i, :) * m');
        m(i) = 1;
        sp = sum((m + 1) / 2 .* w2) + 1;
        m(i) = -1;
        sm = sum((m + 1) / 2 .* w2) + 1;
        Ki(s, sp) = Ki(s, sp) + p;
        Ki(s, sm) = Ki(s, sm) + 1 - p;
    end
    K = K * Ki;
end
st = ones(1, N) / N;
for it = 1:20000
    sn = st * K;
    if max(abs(sn - st)) < 1e-15
        st = sn;
        break;
    end
    st = sn;
end
st = st(:) / sum(st);
end

function M = local_decode(codes, n)
codes = double(codes(:));
M = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
end

function s = local_codes(n)
% State labels in code order, spin 1 first: e.g. '--- +-- -+- ...'
c = cell(1, 2^n);
for k = 0:2^n - 1
    b = bitget(k, 1:n);
    t = repmat('-', 1, n);
    t(b == 1) = '+';
    c{k + 1} = t;
end
s = strjoin(c, ' ');
end

% ======================================================================== plots
function files = local_plots(ana, T, outDir, overview)
files = {};
if isempty(T); return; end
if overview
    files{end + 1} = local_plot_overview(ana, T, outDir);
end
if ~isempty(ana.holds)
    files{end + 1} = local_plot_holds(ana, outDir);
end
if ~isempty(ana.pcurves)
    files{end + 1} = local_plot_pcurves(ana, outDir);
end
if isstruct(ana.mlw) && ~isempty(ana.mlw.reads)
    files{end + 1} = local_plot_mlw(ana, outDir);
end
if ~isempty(ana.gibbs) && any([ana.gibbs.n_sweeps] > 0)
    files{end + 1} = local_plot_gibbs(ana, outDir);
end
end

function f = local_plot_overview(ana, T, outDir)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 700]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
title(tl, ana.run_id, 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
kinds = {'check', 'hold', 'pcurve', 'gibbs'};
cols = local_colors();
[sc, un] = local_iscale(T.I_A(~strcmp(T.phase, 'rest')));
for i = 1:numel(kinds)
    r = strcmp(T.seg_kind, kinds{i}) & ~strcmp(T.phase, 'rest');
    if ~any(r); continue; end
    plot(ax, T.t_s(r), sc * abs(T.I_A(r)), '.', 'MarkerSize', 3, 'Color', cols(i, :), 'DisplayName', kinds{i});
end
ylabel(ax, sprintf('|I| (%s)', un));
legend(ax, 'Location', 'best');
grid(ax, 'on');
ax2 = nexttile(tl);
stairs(ax2, T.t_s, T.V_set_V, '-', 'Color', [0.2 0.2 0.2]);
xlabel(ax2, 't (s)');
ylabel(ax2, 'V_{set} (V)');
grid(ax2, 'on');
linkaxes([ax ax2], 'x');
f = fullfile(outDir, 'smtj_overview.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function [sc, un] = local_iscale(I)
% Plot scale for currents: mA, uA (TeX \muA) or nA, from the largest |I|.
m = max(abs(I(isfinite(I))));
if isempty(m) || m >= 1e-3
    sc = 1e3;
    un = 'mA';
elseif m >= 1e-6
    sc = 1e6;
    un = '\muA';
else
    sc = 1e9;
    un = 'nA';
end
end

function f = local_plot_holds(ana, outDir)
H = ana.holds;
ref = smtj_reference();
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 800]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
title(tl, [ana.run_id ' holds'], 'Interpreter', 'none');
roles = unique({H.role}, 'stable');
cols = local_colors();
ax = nexttile(tl);
hold(ax, 'on');
x = [H.index];
patch(ax, [min(x) - 1, max(x) + 1, max(x) + 1, min(x) - 1], ref.crit.C2_pos_mA([1 1 2 2]), [0.85 0.92 1], ...
    'EdgeColor', 'none', 'DisplayName', 'C2 band after +prep');
patch(ax, [min(x) - 1, max(x) + 1, max(x) + 1, min(x) - 1], ref.crit.C2_neg_mA([1 1 2 2]), [1 0.9 0.85], ...
    'EdgeColor', 'none', 'DisplayName', 'C2 band after -prep');
for i = 1:numel(roles)
    q = strcmp({H.role}, roles{i});
    plot(ax, [H(q).index], [H(q).mean_mA], 'o', 'Color', cols(mod(i - 1, size(cols, 1)) + 1, :), ...
        'MarkerFaceColor', cols(mod(i - 1, size(cols, 1)) + 1, :), 'DisplayName', roles{i});
end
xlabel(ax, 'segment');
ylabel(ax, 'mean |I| (mA)');
legend(ax, 'Location', 'bestoutside', 'Interpreter', 'none');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(roles)
    q = strcmp({H.role}, roles{i});
    semilogy(ax, [H(q).index], max([H(q).sigma_uA], 0.1), 'o', 'Color', cols(mod(i - 1, size(cols, 1)) + 1, :), ...
        'MarkerFaceColor', cols(mod(i - 1, size(cols, 1)) + 1, :), 'DisplayName', roles{i});
end
set(ax, 'YScale', 'log');
yline(ax, ref.crit.C3_quiet_max_uA, '--', 'quiet < 30 uA');
yline(ax, ref.crit.C3_active_min_uA, ':', 'active > 50 uA');
xlabel(ax, 'segment');
ylabel(ax, '\sigma_{resid} (\muA)');
grid(ax, 'on');
pick = {find(strcmp({H.role}, 'read_long') & strcmp({H.tag}, 'after_pos'), 1), ...
        find(strcmp({H.role}, 'read_long') & strcmp({H.tag}, 'after_neg'), 1)};
if isempty(pick{1}) && isempty(pick{2})
    % no long reads (prob / ising runs): show other holds, else the preps
    nr = find(~strcmp({H.role}, 'prep'));
    if isempty(nr); nr = 1:numel(H); end
    pick = {nr(1:min(1, end)), nr(2:min(2, end))};
end
for i = 1:2
    ax = nexttile(tl);
    if isempty(pick{i}); axis(ax, 'off'); continue; end
    h = H(pick{i});
    plot(ax, h.t, 1e6 * (abs(h.I) - mean(abs(h.I), 'omitnan')), '-', 'Color', cols(i, :));
    xlabel(ax, 't in hold (s)');
    ylabel(ax, '|I| - mean (\muA)');
    title(ax, sprintf('%s: %.2f mA, \\sigma_{resid} %.1f \\muA', local_tex(h.label), h.mean_mA, h.sigma_uA), ...
        'Interpreter', 'tex');
    grid(ax, 'on');
end
f = fullfile(outDir, 'smtj_holds.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_pcurves(ana, outDir)
P = ana.pcurves;
nP = min(numel(P), 12);
nc = ceil(sqrt(nP));
nr = ceil(nP / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 360 * nc + 100, 300 * nr + 100]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact');
title(tl, [ana.run_id ' P(bit | delta)'], 'Interpreter', 'none');
for j = 1:nP
    q = P(j);
    ax = nexttile(tl);
    hold(ax, 'on');
    lv = q.levels;
    d = [lv.delta_mV];
    pp = [lv.p];
    errorbar(ax, d, pp, pp - [lv.lo], [lv.hi] - pp, 'o', 'Color', [0 0.447 0.741], ...
        'MarkerFaceColor', [0 0.447 0.741]);
    if q.fit.ok
        dd = linspace(min(d), max(d), 200);
        plot(ax, dd, 1 ./ (1 + exp(-(dd - q.fit.d0) / q.fit.w)), '-', 'Color', [0.85 0.325 0.098]);
    end
    ylim(ax, [-0.05 1.05]);
    xlabel(ax, '\delta (mV)');
    ylabel(ax, 'P(bit = 1)');
    grid(ax, 'on');
    title(ax, sprintf('%s cal %d: w %.3g mV, d_0 %+.3g mV', q.label, q.cal_index, q.fit.w, q.fit.d0), ...
        'Interpreter', 'none', 'FontSize', 8);
end
f = fullfile(outDir, 'smtj_pcurves.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_mlw(ana, outDir)
M = ana.mlw;
R = M.reads;
g = M.groups;
% with several write durations, groups of the same bias sit side by side
ud = unique([R.write_s]);
ud = ud(isfinite(ud));
spread = numel(ud) > 1;
xr = [R.write_V];
xg = [g.write_V];
xl = 'write bias (V)';
if spread
    xr = xr + local_dur_x([R.write_s], ud);
    xg = xg + local_dur_x([g.write_s], ud);
    xl = 'write bias (V), points spread by write duration';
end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 520]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
title(tl, [ana.run_id ' multi-level write'], 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
plot(ax, xr, [R.mean_mA], 'o', 'Color', [0 0.447 0.741], 'MarkerFaceColor', [0 0.447 0.741]);
errorbar(ax, xg, [g.mean_mA], [g.between_std_mA], 's', 'Color', [0.85 0.325 0.098]);
if spread
    for j = 1:numel(g)
        text(ax, xg(j), g(j).mean_mA + 0.6, sprintf('%g s', g(j).write_s), 'Rotation', 90, 'FontSize', 7);
    end
end
yline(ax, M.threshold_mA, '--', 'branch threshold');
xlabel(ax, xl);
ylabel(ax, 'mean |I| at -1 V after the write (mA)');
grid(ax, 'on');
ax = nexttile(tl);
semilogy(ax, xr, max([R.sigma_uA], 0.1), 'o', 'Color', [0.466 0.674 0.188], ...
    'MarkerFaceColor', [0.466 0.674 0.188]);
xlabel(ax, xl);
ylabel(ax, '\sigma_{resid} (\muA)');
grid(ax, 'on');
f = fullfile(outDir, 'smtj_mlw.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function dx = local_dur_x(s, ud)
% x offset (V) of each point by its write duration: 0.08 V apart, centred.
n = numel(ud);
off = 0.08 * ((1:n) - (n + 1) / 2);
dx = zeros(size(s));
for j = 1:numel(s)
    q = find(ud == s(j), 1);
    if ~isempty(q); dx(j) = off(q); end
end
end

function f = local_plot_gibbs(ana, outDir)
G = ana.gibbs([ana.gibbs.n_sweeps] > 0);
nG = numel(G);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 480 * nG + 100, 460]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, nG, 'TileSpacing', 'compact');
title(tl, [ana.run_id ' Ising p-bits'], 'Interpreter', 'none');
for j = 1:nG
    g = G(j);
    ax = nexttile(tl);
    Y = [g.emp(:), g.boltzmann(:)];
    if ~isempty(g.model_eff); Y = [Y, g.model_eff(:)]; end %#ok<AGROW>
    bar(ax, 0:numel(g.emp) - 1, Y, 'grouped');
    n = round(log2(numel(g.emp)));
    xticks(ax, 0:numel(g.emp) - 1);
    xticklabels(ax, strsplit(local_codes(n), ' '));
    leg = {'device', 'Boltzmann'};
    if size(Y, 2) > 2; leg{end + 1} = 'beta_eff law'; end %#ok<AGROW>
    legend(ax, leg, 'Location', 'best', 'Interpreter', 'none');
    ylabel(ax, 'probability');
    title(ax, sprintf('%s beta %.2g: TVD %.3f (ideal p95 %.3f), beta_eff %.2f', g.label, g.beta, g.tvd, ...
        g.tvd_ideal_p95, g.beta_eff), 'Interpreter', 'none', 'FontSize', 8);
    grid(ax, 'on');
end
f = fullfile(outDir, 'smtj_gibbs.png');
exportgraphics(fig, f, 'Resolution', 110);
end

% ======================================================================== helpers
function e = local_ema_series(t, x, tau)
% Causal EMA as RUN_SMTJ_TEST computes it online (seeded by the first reading).
e = NaN(size(x));
B = NaN;
tp = NaN;
for i = 1:numel(x)
    if isfinite(x(i))
        if ~isfinite(B)
            B = x(i);
        else
            B = B + (1 - exp(-(t(i) - tp) / tau)) * (x(i) - B);
        end
        tp = t(i);
    end
    e(i) = B;
end
end

function v = local_quantile(x, q)
x = sort(x(isfinite(x)));
n = numel(x);
v = NaN(size(q));
if n == 0; return; end
if n == 1; v(:) = x; return; end
pos = 1 + (n - 1) * q;
lo = floor(pos);
hi = min(lo + 1, n);
fr = pos - lo;
v = reshape(x(lo), size(q)) .* (1 - fr) + reshape(x(hi), size(q)) .* fr;
end

function [lo, hi] = local_wilson(k, n)
lo = NaN;
hi = NaN;
if n < 1; return; end
z = 1.96;
ph = k / n;
den = 1 + z^2 / n;
cen = (ph + z^2 / (2 * n)) / den;
hw = z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2)) / den;
lo = max(0, cen - hw);
hi = min(1, cen + hw);
end

function v = local_info(h, f)
v = NaN;
if isstruct(h.info) && isfield(h.info, f); v = h.info.(f); end
end

function s = local_std(x)
s = NaN;
x = x(isfinite(x));
if numel(x) >= 2; s = std(x); end
end

function s = local_ok(tf)
if tf; s = 'ok'; else; s = 'FAIL'; end
end

function s = local_yes(tf, a, b)
if tf; s = a; else; s = b; end
end

function s = local_num(v, fmt)
if isfinite(v); s = sprintf(fmt, v); else; s = 'n/a'; end
end

function s = local_paren(r)
if isempty(r); s = ''; else; s = sprintf(' (%s)', r); end
end

function s = local_tex(s)
% escape the tex specials of a label (underscores would turn into subscripts)
s = regexprep(char(s), '([_^{}\\])', '\\$1');
end

function s = local_err(sec, ex)
w = '';
if ~isempty(ex.stack); w = sprintf(' (%s line %d)', ex.stack(1).name, ex.stack(1).line); end
s = sprintf('%s: %s%s', sec, ex.message, w);
end

function c = local_colors()
c = [0 0.447 0.741; 0.85 0.325 0.098; 0.466 0.674 0.188; 0.494 0.184 0.556; 0.929 0.694 0.125; ...
     0.301 0.745 0.933; 0.635 0.078 0.184; 0.25 0.25 0.25];
end

function local_write_lines(file, L)
fid = fopen(file, 'w');
if fid < 0; return; end
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', L{:});
end
