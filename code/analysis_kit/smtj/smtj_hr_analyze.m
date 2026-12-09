function ana = smtj_hr_analyze(runDir, opts)
%SMTJ_HR_ANALYZE  Analysis of one run of the high-resistance (HR) plans of 018S R4C4.
%
%   ana = SMTJ_HR_ANALYZE(runDir) reads a run directory of RUN_SMTJ_TEST (it
%   never writes there); ana = SMTJ_HR_ANALYZE(runDir, opts) with any of
%       out_dir  folder for smtj_hr_analysis.txt / .mat and hr_*.png ('' =
%                struct only; default '')
%       plots    true; false = text and mat only
%       n_boot   200 ideal Gibbs chains (pairs) for the TVD baselines
%
%   Sections (criteria of smtj_hr_spec_table, fixed before the data):
%       offset  0 V rests: median and MAD, overall and per segment
%       check   ladder R_raw = median(V / I), R_cor = V / (I_med - offset),
%               symmetry, nonlinearity G(-1 V) / G(-0.05 V); identity gate:
%               R(-0.1 V) in [50 kOhm, 2 MOhm], R(-1 V) in [71.5, 214.5]
%               kOhm, R(+1 V) in [50 kOhm, 1 MOhm] (full ladder only)
%       holds   per hold (|I| linearly detrended): sigma, sigma / |I|, lag-1,
%               drift; telegraph test (2-Gaussian EM: dBIC >= 10, separation
%               >= 3 sigma, minor weight >= 5 %, >= 10 hysteresis
%               transitions per 60 s), dwell times; Welch PSD slopes; repeated
%               noise holds; R change and rule-7 margin of prep/reset/write
%       prep    H2: Delta(a) = mean|I| after +a minus after -a per round;
%               programmable if >= 2 rounds agree in sign and min |Delta| >=
%               3 x the pooled SD of repeated read means
%       native  N1: P(high |I| level | V) per pass, logistic fit, dwell
%       pbit    p-curves and Gibbs segments via SMTJ_ANALYZE (pcurves, gibbs)
%       b1      repeated curves: |dw| / w <= 25 % and |dd0| <= max(3 mV,
%               2 se); bias-programmable: w monotonic in |V_ref|, steps > 2 se
%       multi   K = 3 / K = 4 level reads of x_dec - B, P(level | delta),
%               round-to-round TVD against a permutation null
%       ising   TVD vs ideal p95 and beta_eff per Gibbs segment (weak test
%               when the ideal p95 >= 0.5); repeated AND gate: TVD between
%               the two vs ideal chain pairs (p95; inconclusive at p95 >= 0.9)
%       mlw     level per write bias, repeat spread, d', distinguishable
%               levels (greedy, d' >= 2), monotonicity
%   ana.lines holds the result lines ("SMTJ VERDICT" lines included);
%   ana.errors lists failed sections (the others still run).
%
%   See also RUN_SMTJ_HR, SMTJ_HR_PLANS, SMTJ_ANALYZE.

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'n_boot', 200);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_hr_analyze:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
runDir = char(runDir);
if ~isfolder(runDir)
    error('smtj_hr_analyze:NoRun', 'Run directory not found: %s', runDir);
end
pf = fullfile(runDir, 'smtj_plan.mat');
if ~isfile(pf)
    error('smtj_hr_analyze:NoPlan', 'smtj_plan.mat is missing in %s.', runDir);
end
S = load(pf, 'plan');
plan = S.plan;
online = struct([]);
if isfile(fullfile(runDir, 'smtj_online.mat'))
    S = load(fullfile(runDir, 'smtj_online.mat'), 'online');
    online = S.online;
end
[~, runId] = fileparts(runDir);
T = local_read(fullfile(runDir, 'measurement_data.csv'), {'seg_label', 'seg_kind', 'seg_role', 'phase', 'status'});
D = local_read(fullfile(runDir, 'smtj_decisions.csv'), {'seg_label', 'kind'});
[st, why] = local_status(fullfile(runDir, 'run_summary.txt'));

ana = struct('run_dir', runDir, 'run_id', runId, 'plan_name', plan.name, 'status', st, 'reason', why, ...
    'offset', [], 'check', [], 'holds', [], 'telegraph', [], 'prep', [], 'native', [], 'pbit', [], ...
    'b1', [], 'multi', [], 'ising', [], 'mlw', [], 'lines', {{}}, 'errors', {{}}, 'files', {{}});
nSeg = 0;
if ~isempty(T); nSeg = numel(unique(T.seg_index(isfinite(T.seg_index)))); end
L = {sprintf('run %s: plan %s, status %s%s; %d of %d segments reached, %d readings, %d decisions', ...
    runId, plan.name, st, local_paren(why), nSeg, numel(plan.segs), height(T), height(D))};
for j = 1:numel(online)
    if ~isempty(online(j).stop)
        L{end + 1} = sprintf('stop in segment %d %s: %s', online(j).index, online(j).label, online(j).stop); %#ok<AGROW>
    end
end
secs = {'offset', 'check', 'holds', 'prep', 'native', 'pbit', 'b1', 'multi', 'ising', 'mlw'};
for k = 1:numel(secs)
    try
        switch secs{k}
            case 'offset'
                [ana.offset, L] = local_offset(T, L);
            case 'check'
                [ana.check, L] = local_check(T, plan, ana.offset, L);
            case 'holds'
                [ana.holds, ana.telegraph, L] = local_holds(T, plan, ana.offset, L);
            case 'prep'
                [ana.prep, L] = local_prep(ana.holds, L);
            case 'native'
                [ana.native, L] = local_native(ana.holds, L);
            case 'pbit'
                [ana.pbit, L, ana.errors, ana.files] = local_pbit(runDir, plan, o, L, ana.errors, ana.files);
            case 'b1'
                [ana.b1, L] = local_b1(ana.pbit, L);
            case 'multi'
                [ana.multi, L] = local_multi(D, plan, L);
            case 'ising'
                [ana.ising, L] = local_ising(ana.pbit, plan, o.n_boot, L);
            otherwise
                [ana.mlw, L] = local_mlw(ana.holds, L);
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
        [fl, er] = local_plots(ana, T, o.out_dir);
        ana.files = [ana.files, fl];
        for j = 1:numel(er)
            ana.errors{end + 1} = er{j};
            ana.lines{end + 1} = sprintf('plot FAILED: %s', er{j});
        end
    end
    local_write_lines(fullfile(o.out_dir, 'smtj_hr_analysis.txt'), ana.lines);
    save(fullfile(o.out_dir, 'smtj_hr_analysis.mat'), 'ana');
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

% ======================================================================== offset
function [O, L] = local_offset(T, L)
O = struct('n', 0, 'med_A', NaN, 'mad_A', NaN, 'seg', zeros(0, 1), 'seg_n', zeros(0, 1), ...
    'seg_med_A', zeros(0, 1));
if isempty(T); return; end
r = strcmp(T.phase, 'rest') & isfinite(T.I_A);
O.n = nnz(r);
if O.n == 0
    L{end + 1} = 'offset: no 0 V rest readings (offset taken as 0)';
    return;
end
x = T.I_A(r);
O.med_A = median(x);
O.mad_A = median(abs(x - O.med_A));
ks = unique(T.seg_index(r));
O.seg = ks(:);
O.seg_n = zeros(numel(ks), 1);
O.seg_med_A = NaN(numel(ks), 1);
for j = 1:numel(ks)
    q = r & T.seg_index == ks(j);
    O.seg_n(j) = nnz(q);
    O.seg_med_A(j) = median(T.I_A(q));
end
L{end + 1} = sprintf('offset (0 V rests): %d readings, median %s, MAD %s; segment medians %s to %s (%d segments)', ...
    O.n, local_amp(O.med_A), local_amp(O.mad_A), local_amp(min(O.seg_med_A)), local_amp(max(O.seg_med_A)), ...
    numel(ks));
end

function off = local_seg_off(O, k)
% 0 V offset of segment k: its own rest median (>= 3 rests), else overall, else 0.
off = 0;
if ~isstruct(O) || isempty(O); return; end
j = find(O.seg == k, 1);
if ~isempty(j) && O.seg_n(j) >= 3
    off = O.seg_med_A(j);
elseif isfinite(O.med_A)
    off = O.med_A;
end
end

% ======================================================================== check
function [C, L] = local_check(T, plan, O, L)
C = struct('present', false, 'full', false, 'contact_V', NaN, 'contact_I_A', NaN, 'contact_R_ohm', NaN, ...
    'contact_status', '', 'off_A', 0, 'ladder', [], 'sym', [], 'nonlin', NaN, 'identity', 'n/a', ...
    'identity_why', '');
k = find(strcmp({plan.segs.kind}, 'check'), 1);
if isempty(k) || isempty(T); return; end
s = plan.segs(k);
C.present = true;
C.full = any(s.params.biases_V > 0);
rc = find(T.seg_index == k & strcmp(T.phase, 'contact'), 1);
if ~isempty(rc)
    C.contact_V = T.V_set_V(rc);
    C.contact_I_A = T.I_A(rc);
    C.contact_R_ohm = T.R_ohm(rc);
    C.contact_status = T.status{rc};
end
C.off_A = local_seg_off(O, k);
rs = T.seg_index == k & strcmp(T.phase, 'step');
lad = struct('V', {}, 'n', {}, 'I_med_A', {}, 'R_raw_ohm', {}, 'R_cor_ohm', {}, 'cv', {}, 'hits', {});
for v = s.params.biases_V
    q = rs & abs(T.V_set_V - v) < 1e-9 & isfinite(T.I_A);
    if ~any(q); continue; end
    I = T.I_A(q);
    Im = median(I);
    lad(end + 1) = struct('V', v, 'n', numel(I), 'I_med_A', Im, 'R_raw_ohm', median(v ./ I), ...
        'R_cor_ohm', v / (Im - C.off_A), 'cv', local_std(I) / abs(mean(I)), ...
        'hits', nnz(T.compliance_hit(q) > 0)); %#ok<AGROW>
end
C.ladder = lad;
L{end + 1} = sprintf('check (%s ladder): contact %+.3f V, I %s, R %s (%s); offset %s', ...
    local_yes(C.full, 'full', 'lite'), C.contact_V, local_amp(C.contact_I_A), local_ohm(C.contact_R_ohm), ...
    C.contact_status, local_amp(C.off_A));
for j = 1:numel(lad)
    L{end + 1} = sprintf('  ladder %+.3f V: n %d, I_med %s, R_raw %s, R_cor %s, CV %.2f %%, hits %d', lad(j).V, ...
        lad(j).n, local_amp(lad(j).I_med_A), local_ohm(lad(j).R_raw_ohm), local_ohm(lad(j).R_cor_ohm), ...
        100 * lad(j).cv, lad(j).hits); %#ok<AGROW>
end
Vs = [lad.V];
sym = struct('absV', {}, 'raw', {}, 'cor', {});
for v = Vs(Vs > 0)
    i = find(abs(Vs - v) < 1e-9, 1);
    j = find(abs(Vs + v) < 1e-9, 1);
    if isempty(j); continue; end
    sym(end + 1) = struct('absV', v, 'raw', lad(i).R_raw_ohm / lad(j).R_raw_ohm, ...
        'cor', lad(i).R_cor_ohm / lad(j).R_cor_ohm); %#ok<AGROW>
end
C.sym = sym;
if ~isempty(sym)
    L{end + 1} = ['  symmetry R(+V)/R(-V) raw / corrected: ' strjoin(arrayfun(@(q) sprintf('%.2f V %.3f / %.3f', ...
        q.absV, q.raw, q.cor), sym, 'UniformOutput', false), ', ')];
end
i1 = find(abs(Vs + 1) < 1e-9, 1);
i0 = find(abs(Vs + 0.05) < 1e-9, 1);
if ~isempty(i1) && ~isempty(i0)
    C.nonlin = lad(i0).R_cor_ohm / lad(i1).R_cor_ohm;
    L{end + 1} = sprintf('  nonlinearity G(-1 V) / G(-0.05 V) = %.2f (offset-corrected)', C.nonlin);
end
ok = true;
why = {};
[ok, why] = local_gate(lad, -0.1, 5e4, 2e6, ok, why);
[ok, why] = local_gate(lad, -1.0, 7.15e4, 2.145e5, ok, why);
if C.full
    [ok, why] = local_gate(lad, 1.0, 5e4, 1e6, ok, why);
end
C.identity = local_yes(ok, 'PASS', 'FAIL');
C.identity_why = strjoin(why, '; ');
L{end + 1} = sprintf('SMTJ VERDICT identity %s (%s ladder): %s', C.identity, local_yes(C.full, 'full', 'lite'), ...
    C.identity_why);
end

function [ok, why] = local_gate(lad, v, lo, hi, ok, why)
j = [];
if ~isempty(lad); j = find(abs([lad.V] - v) < 1e-9, 1); end
if isempty(j)
    ok = false;
    why{end + 1} = sprintf('R(%+.1f V) missing', v);
    return;
end
R = lad(j).R_raw_ohm;
in = R >= lo && R <= hi;
ok = ok && in;
why{end + 1} = sprintf('R(%+.1f V) %s %s [%s, %s]', v, local_ohm(R), local_yes(in, 'in', 'OUTSIDE'), ...
    local_ohm(lo), local_ohm(hi));
end


% ======================================================================== holds
function [H, TG, L] = local_holds(T, plan, O, L)
H = struct([]);
TG = struct('verdict', 'n/a', 'n_noise', 0, 'V', [], 'amp_rel', [], 'ask_user', false);
if isempty(T); return; end
for k = find(strcmp({plan.segs.kind}, 'hold'))
    r = find(T.seg_index == k & strcmp(T.phase, 'hold') & isfinite(T.I_A) & isfinite(T.t_s));
    if numel(r) < 3; continue; end
    [~, oo] = sort(T.t_s(r));
    r = r(oo);
    h = local_hold_stats(plan.segs(k), k, T.t_s(r) - T.t_s(r(1)), T.I_A(r), T.R_ohm(r), local_seg_off(O, k));
    if isempty(H); H = h; else; H(end + 1) = h; end %#ok<AGROW>
end
if isempty(H)
    L{end + 1} = 'holds: no hold with >= 3 readings';
    return;
end
L{end + 1} = sprintf(['holds: %d (|I| linearly detrended; sigma = SD of the residual; se of the mean with the ' ...
    'lag-1 factor)'], numel(H));
for j = 1:numel(H)
    L{end + 1} = local_hold_line(H(j)); %#ok<AGROW>
end
% repeated noise holds at the same bias: first against last
Hn = H(strcmp({H.role}, 'noise'));
tags = unique({Hn.tag}, 'stable');
for i = 1:numel(tags)
    q = Hn(strcmp({Hn.tag}, tags{i}));
    if numel(q) < 2; continue; end
    a = q(1);
    b = q(end);
    L{end + 1} = sprintf(['  noise repeat %+.2f V (%s -> %s): mean|I| %s -> %s (%+.2f %%, z %+.1f), sigma/|I| ' ...
        '%.2f -> %.2f %%, telegraph %s -> %s'], a.V, a.label, b.label, local_amp(a.mean_abs_A), ...
        local_amp(b.mean_abs_A), 100 * (b.mean_abs_A / a.mean_abs_A - 1), ...
        (b.mean_abs_A - a.mean_abs_A) / hypot(a.se_mean_A, b.se_mean_A), 100 * a.sigma_rel, 100 * b.sigma_rel, ...
        local_yes(a.telegraph, 'yes', 'no'), local_yes(b.telegraph, 'yes', 'no')); %#ok<AGROW>
end
% R change of the prep / reset / write holds (rule-7 margin)
for rl = {'prep', 'reset', 'write'}
    q = H(strcmp({H.role}, rl{1}) & isfinite([H.r_change]));
    if isempty(q); continue; end
    L{end + 1} = sprintf(['  %s holds (%d): R change, last 5 vs first 5 readings, median %+.1f %% (range %+.1f ' ...
        'to %+.1f %%); lowest |R| / first-5 median %.2f (rule 7 stops below 0.70 on 3 readings in a row)'], ...
        rl{1}, numel(q), 100 * median([q.r_change]), 100 * min([q.r_change]), 100 * max([q.r_change]), ...
        min([q.r_margin])); %#ok<AGROW>
end
% telegraph verdict (noise holds only)
TG.n_noise = numel(Hn);
if TG.n_noise == 0; return; end
tq = Hn([Hn.telegraph]);
TG.V = [tq.V];
TG.amp_rel = [tq.amp_rel];
if isempty(tq)
    TG.verdict = 'no';
    L{end + 1} = sprintf(['SMTJ VERDICT telegraph no: no two-level switching in %d noise hold(s) (dBIC >= 10, ' ...
        'separation >= 3 sigma, minor weight >= 5 %%, >= 10 transitions per 60 s)'], TG.n_noise);
else
    TG.verdict = 'yes';
    TG.ask_user = any(TG.amp_rel >= 0.2);
    L{end + 1} = sprintf('SMTJ VERDICT telegraph yes: %d of %d noise hold(s), at %s V, amplitude %s %% of mean |I|', ...
        numel(tq), TG.n_noise, mat2str(TG.V, 3), mat2str(100 * TG.amp_rel, 3));
    if TG.ask_user
        L{end + 1} = 'telegraph amplitude >= 20 % of mean |I|: ask the user before H2 (rule 7 could trip on the switching)';
    end
end
end

function h = local_hold_stats(s, k, t, I, R, off)
n = numel(I);
a = abs(I);
h = struct('seg_index', k, 'label', s.label, 'role', s.role, 'tag', s.tag, 'cycle', s.cycle, 'V', s.V, ...
    'info', s.info, 'n', n, 'T_s', t(end) - t(1), 'mean_I_A', mean(I), 'mean_abs_A', mean(a), ...
    'mean_cor_A', mean(abs(I - off)), 'off_A', off, 'R_med_ohm', median(R(isfinite(R))), 'sigma_A', NaN, ...
    'sigma_rel', NaN, 'se_mean_A', NaN, 'lag1', NaN, 'drift_A_per_s', 0, 'drift_pct_min', 0, 'gmm', [], ...
    'telegraph', false, 'amp_rel', NaN, 'p_high', NaN, 'n_trans', 0, 'dwell_lo_s', NaN, 'dwell_hi_s', NaN, ...
    'psd_f', [], 'psd_S', [], 'slope_lo', NaN, 'slope_hi', NaN, 'slope_all', NaN, 'psd_class', 'n/a', ...
    'r_change', NaN, 'r_margin', NaN, 't_s', t, 'I_A', I);
[res, pc] = local_detrend(t, a);
h.drift_A_per_s = pc(1);
h.drift_pct_min = 6000 * pc(1) / h.mean_abs_A;
h.sigma_A = local_std(res);
h.sigma_rel = h.sigma_A / h.mean_abs_A;
h.lag1 = local_corr1(res(2:end), res(1:end - 1));
q = 0;
if isfinite(h.lag1); q = min(max(h.lag1, -0.9), 0.9); end
h.se_mean_A = h.sigma_A / sqrt(n) * sqrt((1 + q) / (1 - q));
x = res + h.mean_abs_A;
g = local_gmm2(x);
h.gmm = g;
if g.ok
    hw = 0.25 * diff(g.mu);
    [h.n_trans, h.dwell_lo_s, h.dwell_hi_s] = local_hyst(t, x, mean(g.mu) - hw, mean(g.mu) + hw);
    h.amp_rel = diff(g.mu) / h.mean_abs_A;
    if g.dbic >= 10 && g.sep >= 3
        h.p_high = g.w(2);
        h.telegraph = min(g.w) >= 0.05 && h.n_trans >= 10 * h.T_s / 60;
    end
end
[h.psd_f, h.psd_S] = local_welch(t, res);
[h.slope_lo, h.slope_hi, h.slope_all, h.psd_class] = local_slopes(h.psd_f, h.psd_S);
if any(strcmp(s.role, {'prep', 'reset', 'write'})) && n >= 10
    Ra = abs(R);
    R0 = median(Ra(1:5), 'omitnan');
    h.r_change = median(Ra(end - 4:end), 'omitnan') / R0 - 1;
    h.r_margin = min(Ra(isfinite(Ra))) / R0;
end
end

function s = local_hold_line(h)
s = sprintf(['  %s (%s, %+.3f V): n %d, %.1f s, mean|I| %s (offset-corrected %s), R_med %s, sigma %s ' ...
    '(%.2f %%), lag-1 %+.2f, drift %+.2f %%/min'], h.label, h.role, h.V, h.n, h.T_s, local_amp(h.mean_abs_A), ...
    local_amp(h.mean_cor_A), local_ohm(h.R_med_ohm), local_amp(h.sigma_A), 100 * h.sigma_rel, h.lag1, ...
    h.drift_pct_min);
g = h.gmm;
if isstruct(g) && g.ok
    s = [s sprintf('; 2-Gaussian dBIC %.1f, sep %.1f, minor weight %.2f, %d transitions', g.dbic, g.sep, ...
        min(g.w), h.n_trans)];
    if h.telegraph
        s = [s sprintf(' -> TELEGRAPH: amplitude %.1f %%, P(high) %.2f, dwell low / high %.3g / %.3g s', ...
            100 * h.amp_rel, h.p_high, h.dwell_lo_s, h.dwell_hi_s)];
    end
end
if isfinite(h.slope_all)
    s = [s sprintf('; PSD slope %.2f (low %.2f, high %.2f): %s', h.slope_all, h.slope_lo, h.slope_hi, h.psd_class)];
end
if isfinite(h.r_change)
    s = [s sprintf('; R change %+.1f %%, lowest |R| / first-5 median %.2f', 100 * h.r_change, h.r_margin)];
end
end

function [res, pc] = local_detrend(t, a)
% residual of a linear fit of a on t (t centred; pc(1) is the slope)
tc = t - mean(t);
if numel(a) >= 3 && any(tc ~= 0)
    pc = polyfit(tc, a, 1);
    res = a - polyval(pc, tc);
else
    pc = [0 mean(a)];
    res = a - mean(a);
end
end

function g = local_gmm2(x)
% Two-Gaussian mixture by EM (4 quantile starts, best likelihood), means sorted;
% dbic = BIC(1 Gaussian) - BIC(2 Gaussians), sep = (mu2 - mu1) / max(sd).
g = struct('ok', false, 'mu', [NaN NaN], 'sd', [NaN NaN], 'w', [NaN NaN], 'll1', NaN, 'll2', NaN, ...
    'dbic', NaN, 'sep', NaN);
x = x(isfinite(x));
x = x(:);
n = numel(x);
if n < 20; return; end
s1 = std(x, 1);
if ~(s1 > 0); return; end
g.ll1 = sum(local_lnorm(x, mean(x), s1));
sdMin = 1e-3 * s1;
starts = [0.1 0.9; 0.25 0.75; 0.5 0.95; 0.05 0.5];
best = -Inf;
for i = 1:size(starts, 1)
    mu = local_quantile(x, starts(i, :));
    if ~(mu(2) > mu(1)); continue; end
    sd = [s1 s1] / 2;
    w = [0.5 0.5];
    llOld = -Inf;
    for it = 1:300
        [Rk, ll] = local_estep(x, mu, sd, w);
        if ll - llOld < 1e-10 * abs(ll); break; end
        llOld = ll;
        nk = sum(Rk, 1);
        if any(nk < 1e-6 * n); break; end
        w = nk / n;
        mu = (x' * Rk) ./ nk;
        sd = max(sqrt(sum(Rk .* (x - mu) .^ 2, 1) ./ nk), sdMin);
    end
    [~, ll] = local_estep(x, mu, sd, w);
    if ll > best
        best = ll;
        [g.mu, o] = sort(mu);
        g.sd = sd(o);
        g.w = w(o);
    end
end
if ~isfinite(best); return; end
g.ok = true;
g.ll2 = best;
g.dbic = (-2 * g.ll1 + 2 * log(n)) - (-2 * g.ll2 + 5 * log(n));
g.sep = diff(g.mu) / max(g.sd);
end

function [Rk, ll] = local_estep(x, mu, sd, w)
% responsibilities (n x 2) and log-likelihood of a two-Gaussian mixture
a = [log(w(1)) + local_lnorm(x, mu(1), sd(1)), log(w(2)) + local_lnorm(x, mu(2), sd(2))];
m = max(a, [], 2);
lse = m + log(exp(a(:, 1) - m) + exp(a(:, 2) - m));
Rk = exp(a - lse);
ll = sum(lse);
end

function v = local_lnorm(x, mu, sd)
v = -0.5 * ((x - mu) / sd) .^ 2 - log(sd) - 0.5 * log(2 * pi);
end

function [nTr, dLo, dHi] = local_hyst(t, x, lo, hi)
% Two-state sequence with hysteresis (high at x >= hi, low at x <= lo, else
% unchanged): transitions and mean dwell times from complete intervals only.
nTr = 0;
dLo = NaN;
dHi = NaN;
st = NaN(numel(x), 1);
cur = NaN;
for i = 1:numel(x)
    if x(i) >= hi
        cur = 1;
    elseif x(i) <= lo
        cur = 0;
    end
    st(i) = cur;
end
k = find(isfinite(st), 1);
if isempty(k); return; end
ch = find(diff(st(k:end)) ~= 0) + k;
nTr = numel(ch);
if nTr < 2; return; end
dur = diff(t(ch));
sv = st(ch(1:end - 1));
if any(sv == 0); dLo = mean(dur(sv == 0)); end
if any(sv == 1); dHi = mean(dur(sv == 1)); end
end

function [f, S] = local_welch(t, x)
% One-sided Welch PSD (periodic Hann, 50 % overlap) of x resampled to a
% uniform grid of the median reading interval; [] for fewer than 64 readings.
f = [];
S = [];
ok = isfinite(t) & isfinite(x);
[t, iu] = unique(t(ok));
x = x(ok);
x = x(iu);
if numel(x) < 64; return; end
dt = median(diff(t));
if ~(dt > 0); return; end
y = interp1(t, x, (t(1):dt:t(end))', 'linear');
N = numel(y);
Lw = 2 ^ floor(log2(N / 4));
if Lw < 16; return; end
w = 0.5 - 0.5 * cos(2 * pi * (0:Lw - 1)' / Lw);
U = sum(w .^ 2);
step = Lw / 2;
nSeg = floor((N - Lw) / step) + 1;
P = zeros(Lw, 1);
for i = 1:nSeg
    s = y((i - 1) * step + (1:Lw));
    P = P + abs(fft((s - mean(s)) .* w)) .^ 2;
end
nf = Lw / 2 + 1;
S = P(1:nf) / nSeg * dt / U;
S(2:end - 1) = 2 * S(2:end - 1);
f = (0:nf - 1)' / (Lw * dt);
end

function [lo, hi, sa, cls] = local_slopes(f, S)
% log-log PSD slopes of the first decade, the last decade and all bins (DC
% and Nyquist dropped) and a coarse class (white, Lorentzian-like, 1/f-like, mixed).
lo = NaN;
hi = NaN;
sa = NaN;
cls = 'n/a';
if numel(f) < 6; return; end
f = f(2:end - 1);
S = S(2:end - 1);
q = S > 0;
f = f(q);
S = S(q);
if numel(f) < 4; return; end
sa = local_slope(f, S);
q = f <= 10 * f(1);
lo = local_slope(f(q), S(q));
q = f >= f(end) / 10;
hi = local_slope(f(q), S(q));
if abs(sa) < 0.25 && abs(lo) < 0.5 && abs(hi) < 0.5
    cls = 'white';
elseif lo > -0.6 && hi < -1.3
    cls = 'Lorentzian-like';
elseif sa >= -1.4 && sa <= -0.6 && abs(lo - hi) < 0.6
    cls = '1/f-like';
else
    cls = 'mixed';
end
end

function b = local_slope(f, S)
b = NaN;
if numel(f) < 3; return; end
p = polyfit(log10(f), log10(S), 1);
b = p(1);
end

% ======================================================================== prep
function [P, L] = local_prep(H, L)
P = struct('verdict', 'n/a', 'a_star_V', NaN, 'prog', false, 'prog_cor', false, 'sd_pool_A', NaN, ...
    'sd_pool_cor_A', NaN, 'dof', 0, 'amps', [], 'rounds', [], 'delta_A', [], 'delta_cor_A', [], 'z', [], ...
    'amp_ok', [], 'amp_ok_cor', [], 'reads', struct('label', {}, 'prep_V', {}, 'round', {}, 'mean_A', {}, ...
    'mean_cor_A', {}, 'se_A', {}));
if isempty(H); return; end
R = H(strcmp({H.role}, 'read') & arrayfun(@(h) isstruct(h.info) && isfield(h.info, 'prep_V'), H));
if isempty(R); return; end
pv = arrayfun(@(h) h.info.prep_V, R);
rd = arrayfun(@(h) h.info.round, R);
m = [R.mean_abs_A];
mc = [R.mean_cor_A];
se = [R.se_mean_A];
for j = 1:numel(R)
    P.reads(end + 1) = struct('label', R(j).label, 'prep_V', pv(j), 'round', rd(j), 'mean_A', m(j), ...
        'mean_cor_A', mc(j), 'se_A', se(j));
end
L{end + 1} = ['prep reads (-0.2 V, mean |I|): ' strjoin(arrayfun(@(r) sprintf('%s %s', r.label, ...
    local_amp(r.mean_A)), P.reads, 'UniformOutput', false), ', ')];
% pooled SD of the repeated read means after the same prep (same signed amplitude)
g = pv;
g(pv == 0) = NaN;
[P.sd_pool_A, P.dof] = local_pool(g, m);
P.sd_pool_cor_A = local_pool(g, mc);
P.amps = unique(abs(pv(pv ~= 0)));
P.rounds = unique(rd(pv ~= 0));
na = numel(P.amps);
nr = numel(P.rounds);
P.delta_A = NaN(na, nr);
P.delta_cor_A = NaN(na, nr);
P.z = NaN(na, nr);
P.amp_ok = false(1, na);
P.amp_ok_cor = false(1, na);
for i = 1:na
    for j = 1:nr
        ip = find(abs(pv - P.amps(i)) < 1e-9 & rd == P.rounds(j), 1);
        in = find(abs(pv + P.amps(i)) < 1e-9 & rd == P.rounds(j), 1);
        if isempty(ip) || isempty(in); continue; end
        P.delta_A(i, j) = m(ip) - m(in);
        P.delta_cor_A(i, j) = mc(ip) - mc(in);
        P.z(i, j) = P.delta_A(i, j) / hypot(se(ip), se(in));
    end
    P.amp_ok(i) = local_prog_ok(P.delta_A(i, :), P.sd_pool_A);
    P.amp_ok_cor(i) = local_prog_ok(P.delta_cor_A(i, :), P.sd_pool_cor_A);
    L{end + 1} = sprintf(['  prep +-%.2f V: Delta = mean|I| after + minus after - per round %s nA (offset-' ...
        'corrected %s nA), indicative z %s; criterion %s'], P.amps(i), mat2str(1e9 * P.delta_A(i, :), 3), ...
        mat2str(1e9 * P.delta_cor_A(i, :), 3), mat2str(P.z(i, :), 2), ...
        local_yes(P.amp_ok(i), 'MET', 'not met')); %#ok<AGROW>
end
L{end + 1} = sprintf('  pooled SD of repeated read means %s (%d dof; offset-corrected %s); 3 x SD = %s', ...
    local_amp(P.sd_pool_A), P.dof, local_amp(P.sd_pool_cor_A), local_amp(3 * P.sd_pool_A));
nRounds = max(sum(isfinite(P.delta_A), 2), [], 'includenan');
if isempty(nRounds) || nRounds < 2
    P.verdict = 'n/a';
    L{end + 1} = sprintf(['SMTJ VERDICT programmable n/a (%d round(s) of preps: the criterion needs 2 rounds; ' ...
        'Delta %s nA)'], max([0; nRounds]), mat2str(1e9 * P.delta_A(:)', 3));
    return;
end
P.prog = any(P.amp_ok);
P.prog_cor = any(P.amp_ok_cor);
if P.prog
    P.a_star_V = max(P.amps(P.amp_ok));
    P.verdict = 'yes';
    L{end + 1} = sprintf(['SMTJ VERDICT programmable yes (a* = %.2f V, the largest amplitude meeting the ' ...
        'criterion; met at %s V; offset-corrected %s)'], P.a_star_V, mat2str(P.amps(P.amp_ok), 3), ...
        local_yes(P.prog_cor, 'yes', 'no'));
else
    P.verdict = 'no';
    L{end + 1} = sprintf(['SMTJ VERDICT programmable no (no amplitude with the same sign in every round and ' ...
        'min |Delta| >= 3 x pooled SD = %s; offset-corrected %s)'], local_amp(3 * P.sd_pool_A), ...
        local_yes(P.prog_cor, 'yes', 'no'));
end
end

function tf = local_prog_ok(d, sd)
% >= 2 rounds, all Delta of one sign, min |Delta| >= 3 x pooled SD
d = d(isfinite(d));
tf = numel(d) >= 2 && isfinite(sd) && (all(d > 0) || all(d < 0)) && min(abs(d)) >= 3 * sd;
end

% ======================================================================== native
function [N, L] = local_native(H, L)
N = struct('present', false, 'V', [], 'pass', [], 'p_high', [], 'dwell_lo_s', [], 'dwell_hi_s', [], ...
    'fits', struct('pass', {}, 'ok', {}, 'Vs', {}, 'V0', {}, 'n', {}), 'dP', [], 'dP_V', [], ...
    'verdict', 'n/a');
if isempty(H); return; end
Q = H(strcmp({H.role}, 'native'));
if isempty(Q); return; end
N.present = true;
N.V = [Q.V];
N.pass = [Q.cycle];
N.p_high = [Q.p_high];
N.dwell_lo_s = [Q.dwell_lo_s];
N.dwell_hi_s = [Q.dwell_hi_s];
for ps = unique(N.pass)
    q = N.pass == ps;
    [v, o] = sort(N.V(q));
    p = N.p_high(q);
    p = p(o);
    f = struct('pass', ps, 'ok', false, 'Vs', NaN, 'V0', NaN, 'n', 0);
    u = isfinite(p) & p > 0.02 & p < 0.98;
    f.n = nnz(u);
    if numel(unique(v(u))) >= 2
        c = polyfit(v(u), log(p(u) ./ (1 - p(u))), 1);
        if c(1) ~= 0
            f.ok = true;
            f.Vs = 1 / c(1);
            f.V0 = -c(2) / c(1);
        end
    end
    N.fits(end + 1) = f;
    L{end + 1} = sprintf('native pass %d: P(high) %s at V %s; logistic fit %s', ps, mat2str(p, 2), ...
        mat2str(v, 3), local_yes(f.ok, sprintf('V0 %+.3f V, Vs %.3g V (%d points)', f.V0, f.Vs, f.n), ...
        sprintf('n/a (%d points in 0.02-0.98)', f.n))); %#ok<AGROW>
end
for j = 1:numel(Q)
    L{end + 1} = sprintf('  %s: dwell low / high %.3g / %.3g s, %d transitions', Q(j).label, Q(j).dwell_lo_s, ...
        Q(j).dwell_hi_s, Q(j).n_trans); %#ok<AGROW>
end
% pass-to-pass reproducibility at the biases with a two-level P in both passes
for v = unique(N.V)
    p1 = N.p_high(N.V == v & N.pass == 1);
    p2 = N.p_high(N.V == v & N.pass == 2);
    if isempty(p1) || isempty(p2) || ~isfinite(p1(1)) || ~isfinite(p2(1)); continue; end
    N.dP(end + 1) = abs(p2(1) - p1(1));
    N.dP_V(end + 1) = v;
end
nTwo = nnz(isfinite(N.p_high));
if nTwo == 0
    N.verdict = 'no two-level holds';
    L{end + 1} = sprintf('SMTJ VERDICT native: no two-level (telegraph) P(high) in %d native hold(s)', numel(Q));
    return;
end
N.verdict = sprintf('P(high) at %d of %d holds', nTwo, numel(Q));
dTxt = 'n/a (no bias with P in both passes)';
if ~isempty(N.dP)
    dTxt = sprintf('max %.2f, median %.2f over %d bias(es)', max(N.dP), median(N.dP), numel(N.dP));
end
L{end + 1} = sprintf('SMTJ VERDICT native: %s; pass-to-pass |dP| %s; logistic fits %d of %d passes', N.verdict, ...
    dTxt, nnz([N.fits.ok]), numel(N.fits));
end

% ======================================================================== p-bit (delegated)
function [A, L, errs, files] = local_pbit(runDir, plan, o, L, errs, files)
% p-curves and Gibbs segments through SMTJ_ANALYZE (sections pcurves, gibbs)
A = struct('pcurves', struct([]), 'gibbs', struct([]));
kinds = {plan.segs.kind};
if ~any(strcmp(kinds, 'pcurve')) && ~any(strcmp(kinds, 'gibbs')); return; end
a = smtj_analyze(runDir, struct('out_dir', o.out_dir, 'plots', o.plots, 'n_boot', o.n_boot, ...
    'sections', {{'pcurves', 'gibbs'}}, 'overview', false));
A.pcurves = a.pcurves;
A.gibbs = a.gibbs;
for j = 2:numel(a.lines)
    if strncmp(a.lines{j}, 'stop in segment', 15); continue; end
    L{end + 1} = a.lines{j}; %#ok<AGROW>
end
for j = 1:numel(a.errors)
    errs{end + 1} = ['pbit/' a.errors{j}]; %#ok<AGROW>
end
files = [files, a.files];
end

% ======================================================================== B1
function [B, L] = local_b1(A, L)
B = struct('pairs', struct('key', {}, 'c1', {}, 'c2', {}, 'w1', {}, 'w2', {}, 'd01', {}, 'd02', {}, ...
    'dw_rel', {}, 'dd0', {}, 'lim_d0', {}, 'status', {}), 'sets', struct('cycle', {}, 'tag', {}, ...
    'V_ref', {}, 'w', {}, 'se_w', {}, 'monotonic', {}, 'steps_ok', {}, 'prog', {}), 'n_repro', 0, ...
    'n_pairs', 0, 'n_na', 0, 'n_prog', 0, 'n_sets', 0, 'verdict', 'n/a');
if ~isstruct(A) || isempty(A.pcurves); return; end
P = A.pcurves(strcmp({A.pcurves.kind}, 'pcurve'));
if isempty(P); return; end
keys = arrayfun(@(p) sprintf('%s@%+.2f', p.tag, p.V_ref), P, 'UniformOutput', false);
uk = unique(keys, 'stable');
for i = 1:numel(uk)
    Q = P(strcmp(keys, uk{i}));
    [~, oo] = sort([Q.cycle]);
    Q = Q(oo);
    for j = 2:numel(Q)
        a = Q(1).fit;
        b = Q(j).fit;
        pr = struct('key', uk{i}, 'c1', Q(1).cycle, 'c2', Q(j).cycle, 'w1', a.w, 'w2', b.w, 'd01', a.d0, ...
            'd02', b.d0, 'dw_rel', NaN, 'dd0', NaN, 'lim_d0', NaN, 'status', 'n/a');
        if a.ok && b.ok && ~a.separable && ~b.separable
            pr.dw_rel = abs(b.w - a.w) / mean([a.w b.w]);
            pr.dd0 = abs(b.d0 - a.d0);
            pr.lim_d0 = max(3, 2 * hypot(a.se_d0, b.se_d0));
            pr.status = local_yes(pr.dw_rel <= 0.25 && pr.dd0 <= pr.lim_d0, 'reproducible', 'NOT reproducible');
        end
        B.pairs(end + 1) = pr;
        L{end + 1} = sprintf(['B1 repeat %s, cycle %d vs %d: w %.3g -> %.3g mV (|dw|/w %.0f %%, limit 25 %%), ' ...
            'd0 %+.3g -> %+.3g mV (|dd0| %.2g, limit %.2g mV): %s'], uk{i}, pr.c1, pr.c2, pr.w1, pr.w2, ...
            100 * pr.dw_rel, pr.d01, pr.d02, pr.dd0, pr.lim_d0, pr.status); %#ok<AGROW>
    end
end
% bias sets: w against |V_ref| within one cycle and tag
cyc = [P.cycle];
tags = {P.tag};
for c = unique(cyc)
    for t = unique(tags(cyc == c))
        Q = P(cyc == c & strcmp(tags, t{1}));
        Q = Q(arrayfun(@(p) p.fit.ok && ~p.fit.separable, Q));
        if numel(unique(abs([Q.V_ref]))) < 2; continue; end
        [~, oo] = sort(abs([Q.V_ref]));
        Q = Q(oo);
        w = arrayfun(@(p) p.fit.w, Q);
        se = arrayfun(@(p) p.fit.se_w, Q);
        dw = diff(w);
        st = struct('cycle', c, 'tag', t{1}, 'V_ref', [Q.V_ref], 'w', w, 'se_w', se, ...
            'monotonic', all(dw > 0) || all(dw < 0), 'steps_ok', all(abs(dw) > 2 * hypot(se(1:end - 1), ...
            se(2:end))), 'prog', false);
        st.prog = st.monotonic && st.steps_ok;
        B.sets(end + 1) = st;
        L{end + 1} = sprintf(['B1 bias set cycle %d %s: V_ref %s V -> w %s mV (se %s): monotonic %s, steps > ' ...
            '2 se %s -> %s'], c, t{1}, mat2str(st.V_ref, 3), mat2str(w, 3), mat2str(se, 2), ...
            local_yes(st.monotonic, 'yes', 'no'), local_yes(st.steps_ok, 'yes', 'no'), ...
            local_yes(st.prog, 'bias-programmable', 'not programmable')); %#ok<AGROW>
    end
end
B.n_pairs = numel(B.pairs);
B.n_na = nnz(strcmp({B.pairs.status}, 'n/a'));
B.n_repro = nnz(strcmp({B.pairs.status}, 'reproducible'));
B.n_sets = numel(B.sets);
B.n_prog = nnz([B.sets.prog]);
if B.n_pairs == 0 && B.n_sets == 0
    L{end + 1} = sprintf('SMTJ VERDICT B1: n/a (%d curve(s), no repeated curve and no bias set)', numel(P));
    return;
end
B.verdict = sprintf('reproducible %d of %d (%d n/a); bias-programmable %d of %d', B.n_repro, ...
    B.n_pairs - B.n_na, B.n_na, B.n_prog, B.n_sets);
L{end + 1} = ['SMTJ VERDICT B1: ' B.verdict];
end

% ======================================================================== multi-valued read
function [M, L] = local_multi(D, plan, L)
M = struct('curves', struct('seg_index', {}, 'label', {}, 'tag', {}, 'cycle', {}, 'V_ref', {}, 'base', {}, ...
    'deltas', {}, 'thr3', {}, 'thr4', {}, 'P3', {}, 'P4', {}, 'mean3', {}, 'mean4', {}), ...
    'repeats', struct('key', {}, 'K', {}, 'n_delta', {}, 'tvd', {}, 'null_p95', {}, 'n_above', {}, ...
    'tvd_own', {}, 'repro', {}), 'verdict', 'n/a');
if isempty(D) || ~ismember('kind', D.Properties.VariableNames); return; end
dat = {};
for k = find(strcmp({plan.segs.kind}, 'pcurve'))
    r = find(strcmp(D.kind, 'cal') & D.seg_index == k & isfinite(D.xdec_A) & isfinite(D.baseline_A) & ...
        isfinite(D.delta_mV));
    if numel(r) < 8; continue; end
    s = plan.segs(k);
    d = D.delta_mV(r);
    G = D.xdec_A(r) - D.baseline_A(r);
    [thr3, base] = local_thr(d, G, [1/3 2/3]);
    thr4 = local_thr(d, G, [0.25 0.5 0.75]);
    dl = unique(d)';
    [P3, m3] = local_hist(d, local_levels(G, thr3), dl, 3);
    [P4, m4] = local_hist(d, local_levels(G, thr4), dl, 4);
    M.curves(end + 1) = struct('seg_index', k, 'label', s.label, 'tag', s.tag, 'cycle', s.cycle, 'V_ref', s.V, ...
        'base', base, 'deltas', dl, 'thr3', thr3, 'thr4', thr4, 'P3', P3, 'P4', P4, 'mean3', m3, 'mean4', m4);
    dat{end + 1} = struct('d', d, 'G', G); %#ok<AGROW>
    L{end + 1} = sprintf(['multi %s (V_ref %+.2f V, thresholds from %s): K=3 thresholds %s nA, mean level %s; ' ...
        'K=4 thresholds %s nA, mean level %s; delta %s mV'], s.label, s.V, base, mat2str(1e9 * thr3, 3), ...
        mat2str(m3, 3), mat2str(1e9 * thr4, 3), mat2str(m4, 3), mat2str(dl)); %#ok<AGROW>
end
if isempty(M.curves); return; end
% repeats (same tag and V_ref, first against last cycle): TVD per delta with
% the first round's thresholds against a permutation null
keys = arrayfun(@(c) sprintf('%s@%+.2f', c.tag, c.V_ref), M.curves, 'UniformOutput', false);
rs = RandStream('mt19937ar', 'Seed', 11);
for u = unique(keys, 'stable')
    iq = find(strcmp(keys, u{1}));
    if numel(iq) < 2; continue; end
    [~, oo] = sort([M.curves(iq).cycle]);
    ia = iq(oo(1));
    ib = iq(oo(end));
    ca = M.curves(ia);
    cb = M.curves(ib);
    dc = intersect(ca.deltas, cb.deltas);
    for K = [3 4]
        thrA = ca.(sprintf('thr%d', K));
        thrB = cb.(sprintf('thr%d', K));
        la = local_levels(dat{ia}.G, thrA);
        lb = local_levels(dat{ib}.G, thrA);
        lbo = local_levels(dat{ib}.G, thrB);
        tv = NaN(1, numel(dc));
        p95 = NaN(1, numel(dc));
        own = NaN(1, numel(dc));
        for i = 1:numel(dc)
            xa = la(dat{ia}.d == dc(i));
            xb = lb(dat{ib}.d == dc(i));
            [tv(i), p95(i)] = local_perm_tvd(xa, xb, K, rs, 200);
            own(i) = local_tvd_levels(xa, lbo(dat{ib}.d == dc(i)), K);
        end
        nAbove = nnz(tv > p95);
        rp = struct('key', u{1}, 'K', K, 'n_delta', numel(dc), 'tvd', tv, 'null_p95', p95, 'n_above', nAbove, ...
            'tvd_own', own, 'repro', nAbove <= max(1, round(0.1 * numel(dc))));
        M.repeats(end + 1) = rp;
        L{end + 1} = sprintf(['multi repeat %s K=%d (cycle %d vs %d, round-1 thresholds): TVD per delta %s, null ' ...
            'p95 %s; above null at %d of %d deltas -> %s; TVD with own thresholds %s'], u{1}, K, ca.cycle, ...
            cb.cycle, mat2str(tv, 2), mat2str(p95, 2), nAbove, numel(dc), ...
            local_yes(rp.repro, 'reproducible', 'NOT reproducible'), mat2str(own, 2)); %#ok<AGROW>
    end
end
if isempty(M.repeats)
    M.verdict = 'n/a';
    L{end + 1} = sprintf('SMTJ VERDICT multi-valued: n/a (%d curve(s) read, no repeated curve)', numel(M.curves));
    return;
end
K = [M.repeats.K];
ok = [M.repeats.repro];
M.verdict = sprintf('K=3 reproducible %d of %d; K=4 reproducible %d of %d', nnz(ok & K == 3), nnz(K == 3), ...
    nnz(ok & K == 4), nnz(K == 4));
L{end + 1} = ['SMTJ VERDICT multi-valued ' M.verdict ' (TVD above the 200-permutation p95 at <= max(1, 10 %) ' ...
    'of the deltas)'];
end

function [thr, base] = local_thr(d, G, q)
% level thresholds: quantiles q of G at delta = 0 (all deltas if fewer than 8)
G0 = G(d == 0 & isfinite(G));
base = 'delta 0';
if numel(G0) < 8
    G0 = G(isfinite(G));
    base = 'all deltas';
end
thr = local_quantile(G0, q);
end

function lv = local_levels(G, thr)
lv = ones(size(G));
for i = 1:numel(thr)
    lv = lv + (G > thr(i));
end
end

function [P, m] = local_hist(d, lv, deltas, K)
% P(level | delta) (rows: deltas) and the mean level per delta
P = NaN(numel(deltas), K);
m = NaN(1, numel(deltas));
for i = 1:numel(deltas)
    q = d == deltas(i) & isfinite(lv);
    if ~any(q); continue; end
    P(i, :) = accumarray(lv(q), 1, [K 1])' / nnz(q);
    m(i) = mean(lv(q));
end
end

function [tv, p95] = local_perm_tvd(a, b, K, rs, nPerm)
% TVD of two level samples and the 95th percentile of its permutation null
tv = NaN;
p95 = NaN;
if isempty(a) || isempty(b); return; end
tv = local_tvd_levels(a, b, K);
x = [a(:); b(:)];
na = numel(a);
t = zeros(nPerm, 1);
for i = 1:nPerm
    p = x(randperm(rs, numel(x)));
    t(i) = local_tvd_levels(p(1:na), p(na + 1:end), K);
end
p95 = local_quantile(t, 0.95);
end

function v = local_tvd_levels(a, b, K)
v = NaN;
if isempty(a) || isempty(b); return; end
v = 0.5 * sum(abs(accumarray(a(:), 1, [K 1]) / numel(a) - accumarray(b(:), 1, [K 1]) / numel(b)));
end

% ======================================================================== Ising
function [I, L] = local_ising(A, plan, nBoot, L)
% A test is weak when ideal chains of the same length already reach TVD 0.5
% in more than 5 % of runs (slow mixing, e.g. an AND gate stuck in one valid
% state): a TVD inside that spread then says little. The AND repeat is
% inconclusive when ideal chain pairs reach a TVD p95 of 0.9 or more.
I = struct('segs', struct('label', {}, 'problem', {}, 'beta', {}, 'n_sweeps', {}, 'tvd', {}, 'p95', {}, ...
    'beta_eff', {}, 'se_beta_eff', {}, 'ratio', {}, 'weak', {}), 'repeat', struct('a', '', 'b', '', 'tvd', NaN, ...
    'p95', NaN, 'status', 'n/a'));
if ~isstruct(A) || isempty(A.gibbs); return; end
G = A.gibbs;
for j = 1:numel(G)
    g = G(j);
    weak = g.tvd_ideal_p95 >= 0.5;
    I.segs(end + 1) = struct('label', g.label, 'problem', g.problem, 'beta', g.beta, 'n_sweeps', g.n_sweeps, ...
        'tvd', g.tvd, 'p95', g.tvd_ideal_p95, 'beta_eff', g.beta_eff, 'se_beta_eff', g.se_beta_eff, ...
        'ratio', g.beta_eff / g.beta, 'weak', weak);
    L{end + 1} = sprintf(['ising %s (%s, beta %.2g): %d sweeps, TVD %.3f (ideal p95 %.3f), beta_eff %.2f +- %.2f ' ...
        '(beta_eff / beta %.2f; expected precision about 25 %%)%s'], g.label, g.problem, g.beta, g.n_sweeps, ...
        g.tvd, g.tvd_ideal_p95, g.beta_eff, g.se_beta_eff, g.beta_eff / g.beta, ...
        local_yes(weak, '; WEAK TEST: ideal chains of this length reach TVD 0.5 in over 5 % of runs', '')); %#ok<AGROW>
end
q = find(strcmp({G.problem}, 'and3'));
if isempty(q); return; end
q = q([G(q).n_sweeps] > 0);
if numel(q) < 2
    L{end + 1} = sprintf('SMTJ VERDICT ising repeat and3: n/a (%d AND run(s) with sweeps)', numel(q));
    return;
end
a = G(q(1));
b = G(q(end));
p = plan.segs(a.seg_index).params;
tv = 0.5 * sum(abs(a.emp(:) - b.emp(:)));
rs = RandStream('mt19937ar', 'Seed', 7);
tp = local_pair_tvd(rs, p.J, p.h(:)', a.beta, a.n_sweeps, a.burn, b.n_sweeps, b.burn, nBoot);
I.repeat = struct('a', a.label, 'b', b.label, 'tvd', tv, 'p95', local_quantile(tp, 0.95), 'status', 'n/a');
note = '';
if ~isfinite(tv) || ~isfinite(I.repeat.p95)
    I.repeat.status = 'n/a';
elseif I.repeat.p95 >= 0.9
    I.repeat.status = 'inconclusive';
    note = ' (ideal chain pairs reach p95 >= 0.9: too few sweeps for this test to tell)';
else
    I.repeat.status = local_yes(I.repeat.tvd <= I.repeat.p95, 'reproducible', 'NOT reproducible');
    if I.repeat.p95 >= 0.5; note = ' (weak test: ideal chain pairs p95 >= 0.5)'; end
end
L{end + 1} = sprintf(['SMTJ VERDICT ising repeat and3: %s vs %s TVD %.3f vs ideal chain pairs p95 %.3f ' ...
    '(%d pairs) -> %s%s'], a.label, b.label, tv, I.repeat.p95, nBoot, I.repeat.status, note);
end

function tv = local_pair_tvd(rs, J, h, beta, n1, b1, n2, b2, nPairs)
% TVD between the state laws of two independent ideal chains (sequential scan)
tv = NaN(nPairs, 1);
for c = 1:nPairs
    tv(c) = 0.5 * sum(abs(local_chain(rs, J, h, beta, n1, b1) - local_chain(rs, J, h, beta, n2, b2)));
end
end

function e = local_chain(rs, J, h, beta, nSweeps, burn)
% state law of one ideal sequential-scan Gibbs chain, P(m_i = +1) = 1 / (1 + exp(-2 beta I_i))
n = numel(h);
w2 = 2 .^ (0:n - 1);
m = 2 * double(rand(rs, 1, n) > 0.5) - 1;
cnt = zeros(2^n, 1);
for sw = 1:nSweeps
    for i = 1:n
        m(i) = 2 * double(rand(rs) < 1 / (1 + exp(-2 * beta * (h(i) + J(i, :) * m')))) - 1;
    end
    if sw > burn
        code = sum((m + 1) / 2 .* w2);
        cnt(code + 1) = cnt(code + 1) + 1;
    end
end
e = cnt / max(sum(cnt), 1);
end

% ======================================================================== multi-level write
function [W, L] = local_mlw(H, L)
W = struct('present', false, 'levels', struct('write_V', {}, 'n', {}, 'mean_A', {}, 'sd_A', {}, ...
    'mean_cor_A', {}), 'reset', struct('sign', {}, 'n', {}, 'mean_A', {}, 'sd_A', {}), 's_pool_A', NaN, ...
    's_source', '', 'dprime', [], 'n_dist', 0, 'n_levels', 0, 'monotonic', false, 'reads_V', [], ...
    'reads_A', [], 'verdict', 'n/a');
if isempty(H); return; end
Q = H(strcmp({H.role}, 'read_write'));
if isempty(Q); return; end
W.present = true;
wv = arrayfun(@(h) local_info(h, 'write_V'), Q);
m = [Q.mean_abs_A];
mc = [Q.mean_cor_A];
W.reads_V = wv;
W.reads_A = m;
uw = unique(wv(isfinite(wv)));
for x = uw(:)'
    q = abs(wv - x) < 1e-9;
    W.levels(end + 1) = struct('write_V', x, 'n', nnz(q), 'mean_A', mean(m(q)), 'sd_A', local_std(m(q)), ...
        'mean_cor_A', mean(mc(q)));
end
W.n_levels = numel(W.levels);
Rr = H(strcmp({H.role}, 'read_reset'));
rv = arrayfun(@(h) local_info(h, 'reset_V'), Rr);
mr = [Rr.mean_abs_A];
for sg = [-1 1]
    q = sign(rv) == sg;
    if ~any(q); continue; end
    W.reset(end + 1) = struct('sign', sg, 'n', nnz(q), 'mean_A', mean(mr(q)), 'sd_A', local_std(mr(q)));
end
% between-read spread: repeats of a write, else reset reads, else within-read sigma
[sp, dof] = local_pool(wv, m);
if dof >= 1
    W.s_source = sprintf('repeated writes, %d dof', dof);
else
    [sp, dof] = local_pool(sign(rv), mr);
    if dof >= 1
        W.s_source = sprintf('reset reads, %d dof', dof);
    else
        sp = median([Q.sigma_A], 'omitnan');
        W.s_source = 'median within-read sigma (no repeats)';
    end
end
W.s_pool_A = sp;
[~, o] = sort([W.levels.write_V]);
mu = [W.levels(o).mean_A];
W.dprime = abs(diff(mu)) / sp;
dm = diff(mu);
W.monotonic = numel(mu) >= 2 && (all(dm > 0) || all(dm < 0));
ms = sort(mu);
nd = min(1, numel(ms));
last = 1;
for i = 2:numel(ms)
    if (ms(i) - ms(last)) / sp >= 2
        nd = nd + 1;
        last = i;
    end
end
W.n_dist = nd;
L{end + 1} = sprintf('mlw levels (-0.2 V read after each write): %s', strjoin(arrayfun(@(v) sprintf('%+.2f V %s (n %d)', ...
    v.write_V, local_amp(v.mean_A), v.n), W.levels(o), 'UniformOutput', false), ', '));
if ~isempty(W.reset)
    L{end + 1} = sprintf('  reset reads: %s', strjoin(arrayfun(@(v) sprintf('after %s reset %s (sd %s, n %d)', ...
        local_yes(v.sign > 0, '+', '-'), local_amp(v.mean_A), local_amp(v.sd_A), v.n), W.reset, ...
        'UniformOutput', false), ', '));
end
L{end + 1} = sprintf('  spread %s (%s); adjacent d'' (by write V) %s', local_amp(sp), W.s_source, ...
    mat2str(W.dprime, 2));
W.verdict = sprintf('%d distinguishable level(s) of %d write setting(s)', W.n_dist, W.n_levels);
L{end + 1} = sprintf('SMTJ VERDICT mlw: %s (greedy, d'' >= 2 against %s); monotonic in write V %s', W.verdict, ...
    W.s_source, local_yes(W.monotonic, 'yes', 'no'));
end

% ======================================================================== plots
function [files, errs] = local_plots(ana, T, outDir)
files = {};
errs = {};
if isempty(T); return; end
fns = {@local_plot_overview, @local_plot_ladder, @local_plot_holds, @local_plot_hist, @local_plot_psd, ...
    @local_plot_prep, @local_plot_native, @local_plot_mv, @local_plot_mlw};
for i = 1:numel(fns)
    try
        f = fns{i}(ana, T, outDir);
        if ~isempty(f); files{end + 1} = f; end %#ok<AGROW>
    catch ex
        errs{end + 1} = local_err(['plot ' func2str(fns{i})], ex); %#ok<AGROW>
    end
end
end

function f = local_plot_overview(ana, T, outDir)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 700]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
title(tl, sprintf('%s (%s)', ana.run_id, ana.plan_name), 'Interpreter', 'none');
ax = nexttile(tl);
r = strcmp(T.phase, 'rest') & abs(T.I_A) > 0;
semilogy(ax, T.t_s(r), abs(T.I_A(r)), '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 3, 'DisplayName', '0 V rests');
hold(ax, 'on');
kinds = {'check', 'hold', 'pcurve', 'gibbs'};
cols = local_colors();
for i = 1:numel(kinds)
    q = strcmp(T.seg_kind, kinds{i}) & ~strcmp(T.phase, 'rest') & abs(T.I_A) > 0;
    if ~any(q); continue; end
    semilogy(ax, T.t_s(q), abs(T.I_A(q)), '.', 'Color', cols(i, :), 'MarkerSize', 3, 'DisplayName', kinds{i});
end
ylabel(ax, '|I| (A)');
legend(ax, 'Location', 'best');
grid(ax, 'on');
ax2 = nexttile(tl);
stairs(ax2, T.t_s, T.V_set_V, '-', 'Color', [0.2 0.2 0.2]);
xlabel(ax2, 't (s)');
ylabel(ax2, 'V_{set} (V)');
grid(ax2, 'on');
linkaxes([ax ax2], 'x');
f = fullfile(outDir, 'hr_overview.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_ladder(ana, ~, outDir)
f = '';
C = ana.check;
if ~isstruct(C) || isempty(C) || isempty(C.ladder); return; end
[V, o] = sort([C.ladder.V]);
lad = C.ladder(o);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 450]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
title(tl, sprintf('%s ladder: identity %s', ana.run_id, C.identity), 'Interpreter', 'none');
ax = nexttile(tl);
plot(ax, V, 1e6 * [lad.I_med_A], 'o-', 'LineWidth', 1);
xlabel(ax, 'V (V)');
ylabel(ax, 'median I (\muA)');
grid(ax, 'on');
ax2 = nexttile(tl);
plot(ax2, V, 1e-3 * [lad.R_raw_ohm], 'o-', V, 1e-3 * [lad.R_cor_ohm], 's--', 'LineWidth', 1);
legend(ax2, {'raw V / I', 'offset-corrected'}, 'Location', 'best');
xlabel(ax2, 'V (V)');
ylabel(ax2, 'R (k\Omega)');
grid(ax2, 'on');
f = fullfile(outDir, 'hr_ladder.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_holds(ana, ~, outDir)
f = '';
H = ana.holds;
if isempty(H); return; end
idx = unique(round(linspace(1, numel(H), min(numel(H), 12))));
nc = min(4, numel(idx));
nr = ceil(numel(idx) / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1400 260 * nr + 80]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact');
title(tl, sprintf('%s holds (%d of %d shown)', ana.run_id, numel(idx), numel(H)), 'Interpreter', 'none');
for j = idx
    h = H(j);
    ax = nexttile(tl);
    [sc, un] = local_iscale(h.I_A);
    plot(ax, h.t_s, sc * abs(h.I_A), '-', 'Color', [0 0.447 0.741]);
    if h.telegraph
        hold(ax, 'on');
        yline(ax, sc * h.gmm.mu(1), 'r--');
        yline(ax, sc * h.gmm.mu(2), 'r--');
    end
    xlabel(ax, 't (s)');
    ylabel(ax, sprintf('|I| (%s)', un));
    title(ax, sprintf('%s %+.2f V: \\sigma/|I| %.2f %%', local_tex(h.label), h.V, 100 * h.sigma_rel), ...
        'FontSize', 8);
    grid(ax, 'on');
end
f = fullfile(outDir, 'hr_holds.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_hist(ana, ~, outDir)
f = '';
H = ana.holds;
if isempty(H); return; end
H = H([H.n] >= 20 & arrayfun(@(h) isstruct(h.gmm) && h.gmm.ok, H));
if isempty(H); return; end
pr = find(ismember({H.role}, {'noise', 'native'}));
idx = [pr, setdiff(1:numel(H), pr)];
idx = idx(1:min(8, numel(idx)));
nc = min(4, numel(idx));
nr = ceil(numel(idx) / nc);
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1400 280 * nr + 80]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact');
title(tl, sprintf('%s: detrended |I| and the 2-Gaussian fit', ana.run_id), 'Interpreter', 'none');
for j = idx
    h = H(j);
    g = h.gmm;
    ax = nexttile(tl);
    y = 1e9 * local_detrend(h.t_s, abs(h.I_A));
    histogram(ax, y, max(10, round(sqrt(numel(y)))), 'Normalization', 'pdf', 'FaceColor', [0.6 0.7 0.9], ...
        'EdgeColor', 'none');
    hold(ax, 'on');
    u = linspace(min(y), max(y), 200);
    p = zeros(size(u));
    for i = 1:2
        mu = 1e9 * (g.mu(i) - h.mean_abs_A);
        sd = 1e9 * g.sd(i);
        p = p + g.w(i) * exp(-0.5 * ((u - mu) / sd) .^ 2) / (sd * sqrt(2 * pi));
    end
    plot(ax, u, p, 'r-', 'LineWidth', 1);
    xlabel(ax, 'detrended |I| - mean (nA)');
    title(ax, sprintf('%s: dBIC %.1f, sep %.1f%s', local_tex(h.label), g.dbic, g.sep, ...
        local_yes(h.telegraph, ', telegraph', '')), 'FontSize', 8);
    grid(ax, 'on');
end
f = fullfile(outDir, 'hr_hist.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_psd(ana, ~, outDir)
f = '';
H = ana.holds;
if isempty(H); return; end
H = H(arrayfun(@(h) numel(h.psd_f) > 2, H));
if isempty(H); return; end
idx = unique(round(linspace(1, numel(H), min(numel(H), 8))));
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 950 600]);
c = onCleanup(@() close(fig));
ax = axes(fig);
cols = local_colors();
for k = 1:numel(idx)
    h = H(idx(k));
    loglog(ax, h.psd_f(2:end - 1), h.psd_S(2:end - 1) / h.mean_abs_A ^ 2, '-', 'Color', cols(k, :), ...
        'DisplayName', sprintf('%s (%+.2f V, slope %.2f)', h.label, h.V, h.slope_all));
    hold(ax, 'on');
end
xlabel(ax, 'f (Hz)');
ylabel(ax, 'S_I / mean|I|^2 (1/Hz)');
legend(ax, 'Location', 'southwest', 'Interpreter', 'none');
title(ax, sprintf('%s: Welch PSD of the detrended |I|', ana.run_id), 'Interpreter', 'none');
grid(ax, 'on');
f = fullfile(outDir, 'hr_psd.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_prep(ana, ~, outDir)
f = '';
P = ana.prep;
if ~isstruct(P) || isempty(P) || isempty(P.reads); return; end
R = P.reads;
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1100 500]);
c = onCleanup(@() close(fig));
ax = axes(fig);
hold(ax, 'on');
x = 1:numel(R);
pv = [R.prep_V];
[sc, un] = local_iscale([R.mean_A]);
grp = {pv > 0, pv < 0, pv == 0};
nm = {'after +a', 'after -a', 'reference'};
cl = [0.85 0.2 0.1; 0.1 0.3 0.85; 0 0 0];
for i = 1:3
    q = grp{i};
    if ~any(q); continue; end
    errorbar(ax, x(q), sc * [R(q).mean_A], sc * [R(q).se_A], 'o', 'Color', cl(i, :), ...
        'MarkerFaceColor', cl(i, :), 'DisplayName', nm{i});
end
for j = 1:numel(R)
    text(ax, x(j), sc * R(j).mean_A, sprintf('  %+.2f V', R(j).prep_V), 'FontSize', 7, 'Rotation', 90);
end
xlabel(ax, 'read (time order)');
ylabel(ax, sprintf('mean |I| at -0.2 V (%s)', un));
legend(ax, 'Location', 'best');
title(ax, sprintf('%s: prep test, programmable %s', ana.run_id, P.verdict), 'Interpreter', 'none');
grid(ax, 'on');
f = fullfile(outDir, 'hr_prep.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_native(ana, ~, outDir)
f = '';
N = ana.native;
if ~isstruct(N) || isempty(N) || ~N.present; return; end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 450]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
title(tl, sprintf('%s native p-bit: %s', ana.run_id, N.verdict), 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
cols = local_colors();
for k = 1:numel(N.fits)
    ft = N.fits(k);
    q = N.pass == ft.pass;
    plot(ax, N.V(q), N.p_high(q), 'o', 'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), ...
        'DisplayName', sprintf('pass %d', ft.pass));
    if ft.ok
        v = linspace(min(N.V), max(N.V), 100);
        plot(ax, v, 1 ./ (1 + exp(-(v - ft.V0) / ft.Vs)), '-', 'Color', cols(k, :), ...
            'DisplayName', sprintf('logistic fit, pass %d', ft.pass));
    end
end
xlabel(ax, 'V (V)');
ylabel(ax, 'P(high level)');
ylim(ax, [0 1]);
legend(ax, 'Location', 'best');
grid(ax, 'on');
ax2 = nexttile(tl);
semilogy(ax2, N.V, N.dwell_lo_s, 'v', N.V, N.dwell_hi_s, '^');
legend(ax2, {'low level', 'high level'}, 'Location', 'best');
xlabel(ax2, 'V (V)');
ylabel(ax2, 'mean dwell (s)');
grid(ax2, 'on');
f = fullfile(outDir, 'hr_native.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_mv(ana, ~, outDir)
f = '';
M = ana.multi;
if ~isstruct(M) || isempty(M) || isempty(M.curves); return; end
C = M.curves(1:min(2, numel(M.curves)));
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 450]);
c = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, numel(C), 'TileSpacing', 'compact');
title(tl, sprintf('%s: multi-valued read, K = 4 (quartile thresholds)', ana.run_id), 'Interpreter', 'none');
cols = local_colors();
for j = 1:numel(C)
    ax = nexttile(tl);
    hold(ax, 'on');
    for k = 1:4
        plot(ax, C(j).deltas, C(j).P4(:, k), 'o-', 'Color', cols(k, :), 'DisplayName', sprintf('level %d', k));
    end
    xlabel(ax, '\delta (mV)');
    ylabel(ax, 'P(level | \delta)');
    ylim(ax, [0 1]);
    title(ax, sprintf('%s (V_{ref} %+.2f V)', local_tex(C(j).label), C(j).V_ref), 'FontSize', 9);
    legend(ax, 'Location', 'best');
    grid(ax, 'on');
end
f = fullfile(outDir, 'hr_mv.png');
exportgraphics(fig, f, 'Resolution', 110);
end

function f = local_plot_mlw(ana, ~, outDir)
f = '';
W = ana.mlw;
if ~isstruct(W) || isempty(W) || ~W.present || isempty(W.levels); return; end
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 950 550]);
c = onCleanup(@() close(fig));
ax = axes(fig);
hold(ax, 'on');
[sc, un] = local_iscale(W.reads_A);
plot(ax, W.reads_V, sc * W.reads_A, 'o', 'Color', [0.6 0.6 0.6], 'DisplayName', 'reads');
lv = W.levels;
errorbar(ax, [lv.write_V], sc * [lv.mean_A], sc * W.s_pool_A * ones(1, numel(lv)), 's-', 'LineWidth', 1.2, ...
    'DisplayName', 'level mean +- spread');
for k = 1:numel(W.reset)
    yline(ax, sc * W.reset(k).mean_A, '--', sprintf('after %s reset', local_yes(W.reset(k).sign > 0, '+', '-')), ...
        'HandleVisibility', 'off');
end
xlabel(ax, 'write V (V)');
ylabel(ax, sprintf('mean |I| at -0.2 V (%s)', un));
legend(ax, 'Location', 'best');
title(ax, sprintf('%s: mlw %s', ana.run_id, W.verdict), 'Interpreter', 'none');
grid(ax, 'on');
f = fullfile(outDir, 'hr_mlw.png');
exportgraphics(fig, f, 'Resolution', 110);
end

% ======================================================================== helpers
function [sd, dof] = local_pool(g, x)
% pooled SD of x within the groups g (NaN groups ignored; single members add nothing)
sd = NaN;
dof = 0;
ss = 0;
g = g(:)';
x = x(:)';
for u = unique(g(isfinite(g)))
    v = x(g == u & isfinite(x));
    if numel(v) < 2; continue; end
    ss = ss + sum((v - mean(v)) .^ 2);
    dof = dof + numel(v) - 1;
end
if dof > 0; sd = sqrt(ss / dof); end
end

function v = local_info(h, f)
v = NaN;
if isstruct(h.info) && isfield(h.info, f); v = h.info.(f); end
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

function s = local_amp(x)
% current with an adaptive unit (mA, uA, nA)
if isempty(x) || ~isfinite(x(1))
    s = 'n/a';
    return;
end
x = x(1);
if abs(x) >= 1e-3
    s = sprintf('%.4g mA', 1e3 * x);
elseif abs(x) >= 1e-6
    s = sprintf('%.4g uA', 1e6 * x);
else
    s = sprintf('%.4g nA', 1e9 * x);
end
end

function s = local_ohm(x)
% resistance with an adaptive unit (Ohm, kOhm, MOhm)
if isempty(x) || ~isfinite(x(1))
    s = 'n/a';
    return;
end
x = x(1);
if abs(x) >= 1e6
    s = sprintf('%.4g MOhm', 1e-6 * x);
elseif abs(x) >= 1e3
    s = sprintf('%.4g kOhm', 1e-3 * x);
else
    s = sprintf('%.4g Ohm', x);
end
end

function s = local_std(x)
s = NaN;
x = x(isfinite(x));
if numel(x) >= 2; s = std(x); end
end

function s = local_yes(tf, a, b)
if tf; s = a; else; s = b; end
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
