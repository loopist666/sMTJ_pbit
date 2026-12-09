function ok = pbit_selftest(opt)
%PBIT_SELFTEST  Self-test of the p-bit framework: detector, fit and simulated runs.
%
%   ok = PBIT_SELFTEST()     runs every check
%   ok = PBIT_SELFTEST(opt)  with options (struct; an unknown field is an error):
%       cfgFcn     device configuration function (default @device_052s_R2C2_pbit)
%       real_root  folder of recorded it_sequence_test datasets for the detector
%                  checks on real data (default: the 2026-11-28 I-t screen of
%                  052s_R2C2 in users/zhengliang_lin/analysis; skipped if missing)
%       raw_root   folder of the recorded p-bit runs S and T of 2026-11-28
%                  (default users/zhengliang_lin/data/raw; skipped if missing)
%       scenarios  simulator scenarios (default all): full, open, short,
%                  compliance, jumped, prepare, prepare_comp, not_found,
%                  extend, budget, refusal, map_drift, hold_range, errors
%       detector   run the detector checks (default true)
%
%   Checks:
%     detector   a synthetic telegraph (P_hiR, raw and corrected rates); drift,
%                noise, a single step and a ramp must not count as switching;
%                three levels 61 / 75 / 82 Ohm (P_hiR and the number of
%                low <-> high changes, the intermediate level counted for the
%                state before it); a 4 % sub-level flicker must not switch;
%                the recorded +0.67 V telegraph (052s_R2C2 run H) must switch;
%                the recorded holds of runs J and K (no telegraph) must not,
%                neither whole nor in 20 s windows; the map holds of p-bit run
%                S: h1-h4 switch, h5, h6 and h10-h15 do not; no 20 s window of
%                run T switches (with reference levels and without)
%     fit        PBIT_SIGMOID_FIT on noisy logistic data (rising and falling)
%                and its all_high / all_low / too_few sides
%     scenarios  RUN_PBIT_PLAN in 'sim' mode on PBITSIMDEVICE: a full
%                check -> find -> map -> track run, the open / short /
%                compliance stops, a level jump, prepare, a prepare hold
%                ended by its first compliance hit, no switching, a find step
%                kept on while R drifts (and not without drift), the time
%                budget, a refused plan, a map round during which V50 drifts
%                (marked 'drift'; with drift_dP NaN a plain round), a hold
%                bias outside [v_min, v_max] and the argument errors
%   Prints SELFTEST PASS|FAIL <check>: <details> for every check, the temporary
%   folders of the simulator runs (SELFTEST sim dirs) and the total. Never uses
%   the instrument: every run is 'sim'.
%
%   See also RUN_PBIT_PLAN, RUN_PBIT_TEST, PBIT_LEVELS, PBIT_SIGMOID_FIT,
%   PBIT_REPORT, PBITSIMDEVICE.

narginchk(0, 1);
if nargin < 1 || isempty(opt); opt = struct(); end
o = local_options(opt);
t0 = tic;
fprintf('SELFTEST started %s\n', char(datetime('now')));
C = struct('name', {}, 'pass', {}, 'details', {});
if o.detector
    C = local_guard(C, 'detector synthetic', @local_synthetic);
    C = local_guard(C, 'detector real data', @(c) local_real(c, o.real_root));
    C = local_guard(C, 'detector real p-bit runs', @(c) local_real_pbit(c, o.raw_root));
end
C = local_guard(C, 'sigmoid fit', @local_fit);
dirs = {};
for k = 1:numel(o.scenarios)
    nm = char(o.scenarios{k});
    fprintf('SELFTEST scenario %s ---------------------------------------------\n', nm);
    try
        [C, d] = local_scenario(C, nm, o.cfgFcn);
        dirs = [dirs, d]; %#ok<AGROW>
    catch ex
        C = local_check(C, ['scenario ' nm], false, ['error: ' getReport(ex, 'extended', 'hyperlinks', 'off')]);
    end
end
dirs = dirs(~cellfun(@isempty, dirs));
fprintf('SELFTEST sim dirs:\n');
for k = 1:numel(dirs); fprintf('  %s\n', dirs{k}); end
nP = sum([C.pass]);
nF = numel(C) - nP;
fprintf('SELFTEST TOTAL: %d pass, %d fail, %.0f s\n', nP, nF, toc(t0));
if nF > 0
    fprintf('SELFTEST FAILED: %s\n', strjoin({C(~[C.pass]).name}, ', '));
end
ok = nF == 0;
end

% ========================================================================
function o = local_options(opt)
o.cfgFcn = @device_052s_R2C2_pbit;
o.real_root = fullfile(fileparts(which('setup_paths')), 'users', 'zhengliang_lin', 'analysis', ...
                       '2026-11-28_052s_R2C2_pbit_it_screen');
o.raw_root = fullfile(fileparts(which('setup_paths')), 'users', 'zhengliang_lin', 'data', 'raw');
o.scenarios = {'full', 'open', 'short', 'compliance', 'jumped', 'prepare', 'prepare_comp', ...
               'not_found', 'extend', 'budget', 'refusal', 'map_drift', 'hold_range', 'errors'};
o.detector = true;
f = fieldnames(opt);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('pbit_selftest:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opt.(f{k});
end
if ischar(o.cfgFcn) || isstring(o.cfgFcn); o.cfgFcn = str2func(char(o.cfgFcn)); end
if ischar(o.scenarios) || isstring(o.scenarios); o.scenarios = cellstr(o.scenarios); end
end

function C = local_check(C, name, pass, details)
pass = ~isempty(pass) && all(logical(pass(:)));
C(end + 1) = struct('name', name, 'pass', pass, 'details', details);
if pass; tag = 'PASS'; else; tag = 'FAIL'; end
fprintf('SELFTEST %s %s: %s\n', tag, name, details);
end

function C = local_guard(C, name, f)
try
    C = f(C);
catch ex
    C = local_check(C, name, false, ['error: ' getReport(ex, 'extended', 'hyperlinks', 'off')]);
end
end

function s = local_ltxt(L)
s = sprintf(['switching %d, K %d, n %d, %d transitions (%d gradual, %d stepwise), rel step %.3f, ' ...
             'sep %.1f sigma, P_hiR %.3f, levels %.4g / %.4g Ohm (%s), %d modes, out %.2f, ' ...
             'between %.2f, note: %s'], L.switching, L.K, L.n, L.n_trans, L.n_gradual, ...
            L.n_stepwise, L.rel_step, L.sep_sigma, L.p_hiR, L.R_low_Ohm, L.R_high_Ohm, ...
            L.levels_source, L.n_modes, L.frac_out, L.frac_between, L.note);
end

% ========================================================================
function C = local_synthetic(C)
rs = RandStream('mt19937ar', 'Seed', 11);
% (a) telegraph 50 / 80 Ohm, r_LH 1.5 Hz, r_HL 1.0 Hz, one sample every 78 ms
[t, R] = local_telegraph(1.5, 1.0, 0.078, 1200, 50, 80, 0.003, rs);
L = pbit_levels(R, t);
pass = L.switching && abs(L.p_hiR - 0.6) < 0.05 && ...
       abs(L.rate_LH_hz / 1.5 - 1) < 0.15 && abs(L.rate_HL_hz / 1.0 - 1) < 0.15 && ...
       abs(L.rate_LH_raw_hz / 1.5 - 1) < 0.25 && abs(L.rate_HL_raw_hz / 1.0 - 1) < 0.25;
C = local_check(C, 'detector telegraph', pass, sprintf( ...
    ['P_hiR %.3f (true 0.600), rates %.3g / %.3g Hz (true 1.5 / 1.0), raw %.3g / %.3g Hz, ' ...
     'mean dwells %.3g / %.3g s (%d / %d); %s'], L.p_hiR, L.rate_LH_hz, L.rate_HL_hz, ...
    L.rate_LH_raw_hz, L.rate_HL_raw_hz, L.dwell_low_mean_s, L.dwell_high_mean_s, ...
    L.n_dwell_low, L.n_dwell_high, local_ltxt(L)));
% the first 20 s with reference levels (as in a find or track window)
in = t < 20;
L = pbit_levels(R(in), t(in), struct(), [50 80]);
C = local_check(C, 'detector telegraph 20 s window with reference', L.switching, local_ltxt(L));

% (b) - (e) no telegraph: none may count as switching
t = (0:0.078:120).';
n = numel(t);
nz = @() 1 + 0.003 * randn(rs, n, 1);
cases = {'drift 88->90 Ohm + 0.3 Ohm sine', (88 + 2 * t / 120 + 0.3 * sin(2 * pi * t / 15)) .* nz(); ...
         'noise only at 85 Ohm',            85 * nz(); ...
         'step 80->50 Ohm at 60 s',         (80 - 30 * (t >= 60)) .* nz(); ...
         'ramp 85->125 Ohm',                (85 + 40 * t / 120) .* nz()};
for k = 1:size(cases, 1)
    L = pbit_levels(cases{k, 2}, t);
    C = local_check(C, ['detector ' cases{k, 1}], ~L.switching, local_ltxt(L));
end

% (f) three levels 61 / 75 / 82 Ohm, the middle one an intermediate: P_hiR and
% the number of low <-> high changes, the intermediate counted for the state
% before it (as PBIT_LEVELS does)
Qs = {[0 0.8 0; 1.2 0 1.2; 0 0.6 0], [0 0.3 0; 1.5 0 1.5; 0 0.25 0], [0 2 0; 4 0 4; 0 1.5 0]};
for k = 1:numel(Qs)
    rs3 = RandStream('mt19937ar', 'Seed', 20 + k);
    [t3, R3, s3] = local_ctmc(Qs{k}, [61 75 82], 0.078, 600, 0.003, rs3);
    [Ptrue, nTrue] = local_hyst_true(t3, s3);
    L = pbit_levels(R3, t3);
    C = local_check(C, sprintf('detector 3 levels %d', k), L.switching && ...
                    abs(L.p_hiR - Ptrue) < 0.03 && abs(L.n_trans / nTrue - 1) < 0.1, ...
                    sprintf('true P_hiR %.3f, %d low <-> high changes; %s', Ptrue, nTrue, local_ltxt(L)));
end

% (g) a 4 % flicker 81.6 / 85.0 Ohm (sub-levels inside one state, as in the high
% state of 052s_R2C2): below min_rel_step, so one level and no switching
[t, R] = local_telegraph(1, 1, 0.078, 120, 81.6, 85.0, 0.003, rs);
L = pbit_levels(R, t);
C = local_check(C, 'detector sub-level flicker 81.6 / 85.0 Ohm', ~L.switching, local_ltxt(L));
end

function [t, R] = local_telegraph(rLH, rHL, dt, T, Rlo, Rhi, noise, rs)
% Two-state Markov telegraph with exact flip times, sampled every dt.
t = (0:dt:T).';
n = numel(t);
st = zeros(n, 1);
s = double(rand(rs) < rLH / (rLH + rHL));       % stationary start
tc = 0;
k = 1;
while k <= n
    if s == 0; r = rLH; else; r = rHL; end
    tNext = tc - log(rand(rs)) / r;
    while k <= n && t(k) < tNext
        st(k) = s;
        k = k + 1;
    end
    tc = tNext;
    s = 1 - s;
end
R = (Rlo + (Rhi - Rlo) * st) .* (1 + noise * randn(rs, n, 1));
end

function [t, R, st] = local_ctmc(Q, lev, dt, T, noise, rs)
% Continuous-time Markov chain over the levels lev (rates Q, start in state 1),
% sampled every dt; st is the state of every sample.
t = (0:dt:T).';
n = numel(t);
st = zeros(n, 1);
s = 1;
tc = 0;
k = 1;
while k <= n
    r = Q(s, :);
    tNext = tc - log(rand(rs)) / sum(r);
    while k <= n && t(k) < tNext
        st(k) = s;
        k = k + 1;
    end
    tc = tNext;
    s = find(rand(rs) * sum(r) < cumsum(r), 1);
end
R = lev(st).' .* (1 + noise * randn(rs, n, 1));
end

function [P, nCh] = local_hyst_true(t, st)
% True high fraction and number of low <-> high changes, every intermediate
% state counted for the state before it.
h = NaN(size(st));
cur = NaN;
nCh = 0;
for i = 1:numel(st)
    if st(i) == 1 || st(i) == max(st)
        b = double(st(i) == max(st));
        if ~isnan(cur) && b ~= cur; nCh = nCh + 1; end
        cur = b;
    end
    h(i) = cur;
end
w = [diff(t); median(diff(t))];
ok = ~isnan(h);
P = sum(w(ok & h == 1)) / sum(w(ok));
end

% ========================================================================
function C = local_real(C, root)
if isempty(root) || ~isfolder(root)
    fprintf('SELFTEST SKIP detector real data: no folder %s\n', root);
    return;
end
% run H: the +0.67 V hold (segment 4), 72-120 s, a clean 50 / 80 Ohm telegraph
T = local_read_it(fullfile(root, '02_IT_0.8V', 'raw'));
if isempty(T)
    C = local_check(C, 'detector real H telegraph', false, 'no measurement_data.csv under 02_IT_0.8V\raw');
else
    sel = T.segment_index == 4 & T.phase == "hold" & T.t_segment_s >= 72 & T.t_segment_s <= 120;
    L = pbit_levels(T.R(sel), T.t_segment_s(sel));
    C = local_check(C, 'detector real H telegraph', L.switching && L.n_trans >= 4, ...
                    sprintf('%+.3f V, 72-120 s: %s', median(T.bias_V(sel)), local_ltxt(L)));
    isHold = T.phase == "hold";
    for s = unique(T.segment_index(isHold)).'
        q = isHold & T.segment_index == s;
        L = pbit_levels(T.R(q), T.t_segment_s(q));
        fprintf('SELFTEST INFO H segment %d (%+.3f V, whole hold): %s\n', s, median(T.bias_V(q)), local_ltxt(L));
    end
end
% runs K and J: no telegraph anywhere
runs = {'K', '08_IT_0.7V'; 'J', '06_IT_0.72V'};
for r = 1:size(runs, 1)
    T = local_read_it(fullfile(root, runs{r, 2}, 'raw'));
    if isempty(T)
        C = local_check(C, ['detector real ' runs{r, 1} ' no switching'], false, ...
                        ['no measurement_data.csv under ' runs{r, 2} '\raw']);
        continue;
    end
    [nSeg, nWin, flagged] = local_scan(T, 20);
    txt = 'none';
    if ~isempty(flagged); txt = strjoin(flagged, ' | '); end
    C = local_check(C, ['detector real ' runs{r, 1} ' no switching'], isempty(flagged), ...
                    sprintf('%d hold segments, %d windows of 20 s; flagged: %s', nSeg, nWin, txt));
end
end

function C = local_real_pbit(C, root)
% p-bit runs of 2026-11-28 on 052s_R2C2: S (map holds 0.630-0.660 V; V50 drifted
% away after about 8 min) and T (track and hold 0.571-0.660 V, no telegraph).
rS = fullfile(root, '2026-11-28_211445_device_052s_R2C2_pbit_pbit_test');
rT = fullfile(root, '2026-11-28_221040_device_052s_R2C2_pbit_pbit_test');
if ~isfolder(rS) || ~isfolder(rT)
    fprintf('SELFTEST SKIP detector real p-bit runs: no run folders under %s\n', root);
    return;
end
S = local_table(rS, 'measurement_data.csv');
m0 = S.sample_kind == "bias" & S.t_hold_s >= 0.5 & S.phase_type == "map";
yes = 1:4;
no = [5 6 10:15];
got = {};
bad = {};
for h = [yes, no]
    m = m0 & S.hold_index == h;
    if ~any(m)
        bad{end + 1} = sprintf('h%d missing', h); %#ok<AGROW>
        continue;
    end
    L = pbit_levels(S.resistance_Ohm(m), S.t_hold_s(m));
    got{end + 1} = sprintf('h%d %d', h, L.switching); %#ok<AGROW>
    if L.switching ~= ismember(h, yes)
        bad{end + 1} = sprintf('h%d (%+.3f V): %s', h, S.bias_V(find(m, 1)), local_ltxt(L)); %#ok<AGROW>
    end
end
C = local_check(C, 'detector real S map holds', isempty(bad), sprintf( ...
    'switching expected in h1-h4, not in h5, h6, h10-h15; got %s; wrong: %s', strjoin(got, ', '), ...
    local_list(bad)));
T = local_table(rT, 'measurement_data.csv');
m0 = T.sample_kind == "bias" & T.t_hold_s >= 0.5;
key = unique([T.phase_index(m0), T.hold_index(m0)], 'rows');
nW = 0;
bad = {};
for r = 1:size(key, 1)
    m = m0 & T.phase_index == key(r, 1) & T.hold_index == key(r, 2);
    R = T.resistance_Ohm(m);
    t = T.t_hold_s(m);
    e = [-Inf, Inf];
    if max(t) - 0.5 > 20; e = 0.5:20:(max(t) + 1e-9); end
    for k = 1:numel(e) - 1
        q = t >= e(k) & t < e(k + 1);
        if sum(q) < 10; continue; end
        nW = nW + 1;
        L1 = pbit_levels(R(q), t(q), struct(), [63 88]);
        L2 = pbit_levels(R(q), t(q));
        if L1.switching || L2.switching
            bad{end + 1} = sprintf('%s hold %d %.0f-%.0f s: ref %s | no ref %s', ...
                                   T.phase_type(find(m, 1)), key(r, 2), e(k), e(k + 1), ...
                                   local_ltxt(L1), local_ltxt(L2)); %#ok<AGROW>
        end
    end
end
C = local_check(C, 'detector real T no switching', nW > 0 && isempty(bad), sprintf( ...
    '%d windows of 20 s (track and hold), with reference levels [63 88] Ohm and without; flagged: %s', ...
    nW, local_list(bad)));
end

function T = local_read_it(d)
% measurement_data.csv of an it_sequence_test run folder, with R = |V/I| filled in.
T = table();
L = dir(fullfile(d, '**', 'measurement_data.csv'));
if isempty(L); return; end
T = readtable(fullfile(L(1).folder, L(1).name), 'VariableNamingRule', 'preserve', 'TextType', 'string');
R = T.resistance_Ohm;
bad = ~isfinite(R) | R <= 0;
R(bad) = abs(T.applied_voltage_V(bad) ./ T.measured_current_A(bad));
T.R = R;
end

function [nSeg, nWin, flagged] = local_scan(T, win)
% Every hold segment, whole and in windows of win s; list the ones that switch.
flagged = {};
isHold = T.phase == "hold";
segs = unique(T.segment_index(isHold)).';
nSeg = numel(segs);
nWin = 0;
for s = segs
    q = isHold & T.segment_index == s;
    tt = T.t_segment_s(q);
    RR = T.R(q);
    V = median(T.bias_V(q));
    L = pbit_levels(RR, tt);
    if L.switching
        flagged{end + 1} = sprintf('segment %d (%+.3f V) whole: %s', s, V, local_ltxt(L)); %#ok<AGROW>
    end
    if isempty(tt); continue; end
    for w0 = min(tt):win:(max(tt) - win)
        in = tt >= w0 & tt < w0 + win;
        nWin = nWin + 1;
        Lw = pbit_levels(RR(in), tt(in));
        if Lw.switching
            flagged{end + 1} = sprintf('segment %d (%+.3f V) %.0f-%.0f s: %s', s, V, w0, ...
                                       w0 + win, local_ltxt(Lw)); %#ok<AGROW>
        end
    end
end
end

% ========================================================================
function C = local_fit(C)
rs = RandStream('mt19937ar', 'Seed', 5);
V = (0.62:0.005:0.69).';
P = 1 ./ (1 + exp(-(V - 0.655) / 0.008)) + 0.02 * (2 * rand(rs, numel(V), 1) - 1);
P = min(max(P, 0), 1);
F = pbit_sigmoid_fit(V, P);
C = local_check(C, 'fit rising', F.ok && abs(F.V50_V - 0.655) < 1e-3 && abs(F.w_V / 0.008 - 1) < 0.3, ...
    sprintf('side %s, V50 %.4f V (true 0.655), w %.4g V (true 0.008), rmse %.3g', F.side, F.V50_V, F.w_V, F.rmse));
F = pbit_sigmoid_fit(V, 1 - P);
C = local_check(C, 'fit falling', F.ok && abs(F.V50_V - 0.655) < 1e-3 && abs(F.w_V / -0.008 - 1) < 0.3, ...
    sprintf('side %s, V50 %.4f V (true 0.655), w %.4g V (true -0.008), rmse %.3g', F.side, F.V50_V, F.w_V, F.rmse));
F1 = pbit_sigmoid_fit([0.60 0.61 0.62], [0.7 0.8 0.9]);
F2 = pbit_sigmoid_fit([0.60 0.61 0.62], [0.1 0.2 0.3]);
F3 = pbit_sigmoid_fit([], []);
F4 = pbit_sigmoid_fit([0.6 0.6], [0.2 0.8]);
pass = strcmp(F1.side, 'all_high') && strcmp(F2.side, 'all_low') && strcmp(F3.side, 'too_few') && ...
       strcmp(F4.side, 'too_few') && ~any([F1.ok, F2.ok, F3.ok, F4.ok]);
C = local_check(C, 'fit sides', pass, sprintf('all high -> %s, all low -> %s, empty -> %s, one bias -> %s', ...
                F1.side, F2.side, F3.side, F4.side));
end

% ========================================================================
function [C, dirs] = local_scenario(C, nm, cfgFcn)
% One simulator scenario through RUN_PBIT_PLAN ('sim' only, never 'real').
dirs = {}; %#ok<NASGU> (every case sets it)
base = struct('ceiling_V', 0.75, 'label', 'selftest', 'seed', 7);
chk = struct('type', 'check');
plan = base;
switch nm
    case 'full'
        plan.phases = {chk, ...
            struct('type', 'find', 'v_start', 0.630, 'v_step', 0.005, 'v_stop', 0.690), ...
            struct('type', 'map', 'n_rounds', 3), ...
            struct('type', 'track', 'duration_s', 300)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('walk_V_per_rts', 2e-5, 'jump_hz', 0, 'seed', 3));
        dirs = {out.sim_dir};
        s = out.summary;
        oc = local_outcomes(out);
        C = local_check(C, 'scenario full outcomes', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'found', 'done', 'done'}), ...
                        sprintf('status %s, phases %s, reason: %s', out.status, strjoin(oc, ' '), out.reason));
        vEnd = local_num(s, 'sim_V50_end_V');
        C = local_check(C, 'scenario full V50', abs(local_num(s, 'V50_V') - vEnd) < 0.003, sprintf( ...
            'found %.4f V, V50 %.4f V, w %.3g V, sim V50 at the end %.4f V (start 0.655), %g holds, %.0f s', ...
            local_num(s, 'V_found_V'), local_num(s, 'V50_V'), local_num(s, 'w_V'), vEnd, ...
            local_num(s, 'n_holds'), local_num(s, 'duration_s')));
        C = local_check(C, 'scenario full track', abs(local_num(s, 'V_track_end_V') - vEnd) < 0.005, ...
            sprintf('track end %.4f V, sim V50 at the end %.4f V', local_num(s, 'V_track_end_V'), vEnd));
        miss = local_missing(out.dataset_dir, {'pbit_overview.png', 'pbit_PV.png', 'pbit_track.png', ...
            'pbit_dwell.png', 'pbit_rates.png', 'pbit_summary.txt', 'pbit_report_holds.csv', ...
            'pbit_report_rounds.csv'});
        C = local_check(C, 'scenario full report files', isempty(miss), ...
            sprintf('dataset %s; missing: %s', out.dataset_dir, local_list(miss)));
        miss = local_missing(out.run_dir, {'measurement_data.csv', 'pbit_decisions.csv', ...
            'pbit_holds.csv', 'pbit_run.png'});
        C = local_check(C, 'scenario full run files', isempty(miss), ...
            sprintf('run %s; missing: %s', out.run_dir, local_list(miss)));
    case {'open', 'short', 'compliance'}
        V = 0.3;
        after = 20;
        key = 'open';
        if strcmp(nm, 'short'); after = 10; key = 'short'; end
        if strcmp(nm, 'compliance'); V = 0.6; after = 10; key = 'compliance hits'; end
        plan.phases = {chk, struct('type', 'hold', 'V_V', V, 'duration_s', 60)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('fault', nm, 'fault_after_s', after, 'walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        s = out.summary;
        kind = local_str(s, 'stop_kind');
        why = local_str(s, 'stop_reason');
        dur = local_num(s, 'duration_s');
        pass = strcmp(out.status, 'aborted') && strcmp(kind, 'safety') && contains(why, key) && ...
               dur >= after && dur < after + 8 && startsWith(out.reason, 'stop criterion') && ...
               endsWith(out.dataset_dir, {sprintf('_PBIT_%.2fV', V), sprintf('_PBIT_%gV', round(V, 2))});
        C = local_check(C, ['scenario ' nm ' stop'], pass, sprintf( ...
            'status %s, stop %s after %.1f s (fault at %g s): %s; reason: %s; dataset %s', out.status, ...
            kind, dur, after, why, out.reason, out.dataset_dir));
    case 'jumped'
        plan.phases = {chk, struct('type', 'find', 'v_start', 0.640, 'v_step', 0.005, 'v_stop', 0.690)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('r0_hz', 1e-3, 'jump_hz', 1, 'jump_R_factor', 3, 'walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        nJ = local_num(out.summary, 'sim_jumps');
        C = local_check(C, 'scenario jumped', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'jumped'}) && nJ >= 1, sprintf( ...
                        'status %s, phases %s, %g jump(s): %s', out.status, strjoin(oc, ' '), nJ, local_note(out)));
    case 'prepare'
        plan.phases = {chk, struct('type', 'prepare', 'biases_V', -0.50:-0.05:-0.75, ...
                                   'r_lo_Ohm', 30, 'r_hi_Ohm', 45, 'hold_s', 60)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('R_low_Ohm', 80, 'state0', 0, 'walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        H = local_holds(out.run_dir);
        vLast = NaN;
        rLast = NaN;
        if ~isempty(H) && any(H.phase_type == "prepare")
            q = find(H.phase_type == "prepare", 1, 'last');
            vLast = H.bias_V(q);
            rLast = H.read_R_Ohm(q);
        end
        C = local_check(C, 'scenario prepare', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'ready'}) && abs(vLast + 0.60) < 1e-6 && rLast >= 30 && ...
                        rLast <= 45, sprintf('status %s, phases %s, last prepare hold %+.3f V, read %.4g Ohm: %s', ...
                        out.status, strjoin(oc, ' '), vLast, rLast, local_note(out)));
    case 'prepare_comp'
        % R is brought down at -1.20 V, where 24 mA is reached at 50 Ohm (above
        % hold_stop_ohm 44): the hold must end at its first compliance hit, with
        % no 5-hit stop; the read (about 49 Ohm) is above the band, so the
        % -0.75 V hold follows, ends early at hold_stop_ohm, and the read is in
        % [28, 45] Ohm (ready)
        plan.ceiling_V = 1.25;
        plan.phases = {chk, struct('type', 'prepare', 'biases_V', [-1.20 -0.75], ...
                                   'r_lo_Ohm', 28, 'r_hi_Ohm', 45, 'hold_s', 30, 'hold_stop_ohm', 44)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('R_low_Ohm', 150, 'state0', 0, 'walk_V_per_rts', 0, 'set_rate', 1));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        H = local_holds(out.run_dir);
        D = local_table(out.run_dir, 'pbit_decisions.csv');
        M = local_table(out.run_dir, 'measurement_data.csv');
        dur = NaN(1, 2);
        rd = NaN(1, 2);
        if ~isempty(H) && sum(H.phase_type == "prepare") == 2
            q = find(H.phase_type == "prepare");
            dur = H.duration_s(q).';
            rd = H.read_R_Ohm(q).';
        end
        nNote = NaN;
        if ~isempty(D) && ismember('note', D.Properties.VariableNames)
            nNote = sum(contains(D.note, 'compliance hit'));
        end
        nHit = NaN;
        if ~isempty(M) && ismember('compliance_hit', M.Properties.VariableNames)
            nHit = sum(M.compliance_hit > 0);
        end
        kind = local_str(out.summary, 'stop_kind');
        C = local_check(C, 'scenario prepare_comp', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'ready'}) && isempty(kind) && nNote == 1 && ...
                        nHit >= 1 && nHit < 5 && all(dur < 5) && rd(1) > 45 && rd(2) >= 28 && ...
                        rd(2) <= 45, sprintf(['status %s, phases %s, stop "%s", %g compliance-hit ' ...
                        'note(s), %g hit sample(s), prepare holds %.1f / %.1f s, reads %.4g / %.4g Ohm: %s'], ...
                        out.status, strjoin(oc, ' '), kind, nNote, nHit, dur(1), dur(2), rd(1), rd(2), ...
                        local_note(out)));
    case 'not_found'
        plan.phases = {chk, struct('type', 'find', 'v_start', 0.60, 'v_step', 0.005, 'v_stop', 0.66, ...
                                   'probe_s', 10, 'eval_s', 5)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, struct('V50_V', 0.80, 'walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        C = local_check(C, 'scenario not_found', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'not_found'}), sprintf('status %s, phases %s: %s', ...
                        out.status, strjoin(oc, ' '), local_note(out)));
    case 'extend'
        % R drifts 4 % per 10 s at +0.60 V: the step stays on to probe_max_s (6 x
        % 'extend'); without the drift it ends at probe_s
        plan.phases = {chk, struct('type', 'find', 'v_start', 0.60, 'v_step', 0.005, 'v_stop', 0.60, ...
                                   'probe_s', 30, 'eval_s', 10, 'probe_max_s', 90, 'drift_frac', 0.02)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, ...
                            struct('V50_V', 0.80, 'walk_V_per_rts', 0, 'drift_rate', 0.08));
        out2 = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, struct('V50_V', 0.80, 'walk_V_per_rts', 0));
        dirs = {out.sim_dir, out2.sim_dir};
        oc = local_outcomes(out);
        [nX, dur] = local_extends(out.run_dir);
        C = local_check(C, 'scenario extend', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'not_found'}) && nX >= 5 && dur >= 85 && dur < 95, sprintf( ...
                        'status %s, phases %s, %g extend decisions (expected 6), find hold %.1f s: %s', ...
                        out.status, strjoin(oc, ' '), nX, dur, local_note(out)));
        [nX, dur] = local_extends(out2.run_dir);
        C = local_check(C, 'scenario extend no drift', strcmp(out2.status, 'completed') && ...
                        nX == 0 && dur < 35, sprintf('status %s, %g extend decisions, find hold %.1f s', ...
                        out2.status, nX, dur));
    case 'budget'
        plan.budget_s = 60;
        plan.phases = {chk, struct('type', 'hold', 'V_V', 0.5, 'duration_s', 600)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, struct('walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        dur = local_num(out.summary, 'duration_s');
        C = local_check(C, 'scenario budget', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'budget'}) && strcmp(local_str(out.summary, 'stop_kind'), 'budget') ...
                        && dur >= 60 && dur < 65, sprintf('status %s, phases %s, %.1f s, reason: %s', ...
                        out.status, strjoin(oc, ' '), dur, out.reason));
    case 'refusal'
        plan.phases = {chk, struct('type', 'hold', 'V_V', 0.5, 'duration_s', 20000)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024);
        dirs = {out.sim_dir};
        C = local_check(C, 'scenario refusal', strcmp(out.status, 'refused') && isempty(out.run_dir) && ...
                        isempty(out.dataset_dir) && contains(out.reason, 'TooLong'), ...
                        sprintf('status %s, run dir "%s", reason: %s', out.status, out.run_dir, out.reason));
    case 'map_drift'
        % V50 rises 6 mV per min (V50_drift_V_per_s 1e-4) during one map round at
        % 0.661 V (P_hiR about 0.88 at the start): the two center holds differ by
        % far more than drift_dP 0.3, so the round is marked 'drift' and the map
        % ends 'drift'; with drift_dP NaN the same round is a plain 5-hold round.
        % Both runs must write the report (a one-row pbit_decisions.csv broke it)
        sim = struct('V50_drift_V_per_s', 1e-4, 'walk_V_per_rts', 0, 'jump_hz', 0);
        plan.phases = {chk, struct('type', 'map', 'center_V', 0.661, 'n_rounds', 1, 'hold_s', 30)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, sim);
        plan.phases{2}.drift_dP = NaN;
        out2 = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, sim);
        dirs = {out.sim_dir, out2.sim_dir};
        oc = local_outcomes(out);
        [nDr, nM, vEnds, dP] = local_map_round(out.run_dir);
        miss = local_missing(out.dataset_dir, {'pbit_summary.txt', 'pbit_report_rounds.csv'});
        C = local_check(C, 'scenario map_drift', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'drift'}) && nDr == 1 && nM == 6 && ...
                        all(abs(vEnds - 0.661) < 1e-9) && dP < -0.3 && isempty(miss), sprintf( ...
                        ['status %s, phases %s, %g drift decision(s), %d map holds, first / last ' ...
                         '%+.4f / %+.4f V, center P_hiR change %+.3f, report files missing: %s: %s'], out.status, ...
                        strjoin(oc, ' '), nDr, nM, vEnds(1), vEnds(2), dP, local_list(miss), local_note(out)));
        oc = local_outcomes(out2);
        [nDr, nM] = local_map_round(out2.run_dir);
        miss = local_missing(out2.dataset_dir, {'pbit_summary.txt', 'pbit_report_rounds.csv'});
        C = local_check(C, 'scenario map_drift off', strcmp(out2.status, 'completed') && ...
                        isequal(oc, {'ok', 'done'}) && nDr == 0 && nM == 5 && isempty(miss), sprintf( ...
                        'drift_dP NaN: status %s, phases %s, %g drift decision(s), %d map holds, report files missing: %s: %s', ...
                        out2.status, strjoin(oc, ' '), nDr, nM, local_list(miss), local_note(out2)));
    case 'hold_range'
        % the hold bias 0.50 V is below v_min 0.55 V: not applied, outcome bad_bias
        plan.phases = {chk, struct('type', 'hold', 'V_V', 0.5, 'duration_s', 30, 'v_min', 0.55)};
        out = run_pbit_plan(cfgFcn, 'sim', plan, 0.024, struct('walk_V_per_rts', 0));
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        H = local_holds(out.run_dir);
        nHold = 0;
        if ~isempty(H); nHold = sum(H.phase_type == "hold"); end
        C = local_check(C, 'scenario hold_range', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'bad_bias'}) && nHold == 0, sprintf( ...
                        'status %s, phases %s, %d hold row(s): %s', out.status, strjoin(oc, ' '), ...
                        nHold, local_note(out)));
    case 'errors'
        [C, dirs] = local_errors(C, cfgFcn, base, chk);
    otherwise
        error('pbit_selftest:UnknownScenario', 'Unknown scenario "%s".', nm);
end
end

function [C, dirs] = local_errors(C, cfgFcn, base, chk)
% Argument errors (raised before any run) and the refused / failed paths.
dirs = {};
p = base;
p.phases = {chk};
p.bogus = 1;
id = local_err(@() run_pbit_plan(cfgFcn, 'sim', p, 0.024));
C = local_check(C, 'errors unknown plan field', strcmp(id, 'run_pbit_plan:UnknownField'), id);
p = base;
p.phases = {chk, struct('type', 'find', 'v_start', 0.70, 'v_stop', 0.80)};
id = local_err(@() run_pbit_plan(cfgFcn, 'sim', p, 0.024));
C = local_check(C, 'errors bias above the plan ceiling', strcmp(id, 'run_pbit_plan:AboveCeiling'), id);
p = base;
p.ceiling_V = 5.5;
p.phases = {chk};
id = local_err(@() run_pbit_plan(cfgFcn, 'sim', p, 0.024));
C = local_check(C, 'errors plan ceiling above the device ceiling', ...
                strcmp(id, 'run_pbit_plan:AboveDeviceCeiling'), id);
p = base;
p.phases = {chk};
id = local_err(@() run_pbit_plan(cfgFcn, 'sim', p, 0.025));
C = local_check(C, 'errors compliance above 0.8 x abort', strcmp(id, 'run_pbit_plan:BigCompliance'), id);
p = base;
p.phases = {chk, struct('type', 'hold', 'V_V', 0.3, 'duration_s', 10, 'bogus', 1)};
out = run_pbit_plan(cfgFcn, 'sim', p, 0.024);
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors unknown phase field -> refused', strcmp(out.status, 'refused') && ...
                isempty(out.run_dir) && contains(out.reason, 'UnknownField'), ...
                sprintf('status %s, reason: %s', out.status, out.reason));
p = base;
p.phases = {chk, struct('type', 'hold', 'V_V', 0.3, 'duration_s', 10)};
out = run_pbit_plan(cfgFcn, 'sim', p, 0.024, struct('no_such_parameter', 1));
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors run error -> failed + STOP dataset', strcmp(out.status, 'failed') && ...
                contains(out.reason, 'UnknownParameter') && ~isempty(out.run_dir) && ...
                ~isempty(out.dataset_dir), sprintf('status %s, run %s, dataset %s, reason: %s', ...
                out.status, out.run_dir, out.dataset_dir, out.reason));
p = base;
p.phases = {chk, struct('type', 'hold', 'V_V', 0.3, 'duration_s', 10, 'v_min', 0.4, 'v_max', 0.2)};
out = run_pbit_plan(cfgFcn, 'sim', p, 0.024);
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors hold v_min > v_max -> refused', strcmp(out.status, 'refused') && ...
                isempty(out.run_dir) && contains(out.reason, 'BadParameter'), ...
                sprintf('status %s, reason: %s', out.status, out.reason));
p = base;
p.phases = {chk, struct('type', 'map', 'center_V', 0.65, 'drift_dP', 1.5)};
out = run_pbit_plan(cfgFcn, 'sim', p, 0.024);
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors map drift_dP 1.5 -> refused', strcmp(out.status, 'refused') && ...
                isempty(out.run_dir) && contains(out.reason, 'BadParameter'), ...
                sprintf('status %s, reason: %s', out.status, out.reason));
end

% ------------------------------------------------------------------------
function oc = local_outcomes(out)
oc = {};
if isstruct(out.phases) && ~isempty(out.phases); oc = {out.phases.outcome}; end
end

function s = local_note(out)
s = '';
if isstruct(out.phases) && ~isempty(out.phases); s = out.phases(end).note; end
end

function v = local_num(s, f)
v = NaN;
if isstruct(s) && isfield(s, f) && isnumeric(s.(f)) && isscalar(s.(f)); v = double(s.(f)); end
end

function v = local_str(s, f)
v = '';
if isstruct(s) && isfield(s, f); v = char(string(s.(f))); end
end

function miss = local_missing(d, names)
miss = {};
for k = 1:numel(names)
    if isempty(d) || ~isfile(fullfile(d, names{k})); miss{end + 1} = names{k}; end %#ok<AGROW>
end
end

function s = local_list(c)
s = 'none';
if ~isempty(c); s = strjoin(c, ', '); end
end

function H = local_holds(runDir)
H = local_table(runDir, 'pbit_holds.csv');
end

function T = local_table(runDir, name)
% One CSV of a run folder as a table (empty when missing).
T = table();
if isempty(runDir); return; end
f = fullfile(runDir, name);
if ~isfile(f); return; end
T = readtable(f, 'VariableNamingRule', 'preserve', 'TextType', 'string');
end

function [nDr, nM, vEnds, dP] = local_map_round(runDir)
% Drift decisions, number of map holds, biases of the first and the last map
% hold and the change of P_hiR between them (last - first) of a run.
nDr = NaN;
nM = 0;
vEnds = [NaN NaN];
dP = NaN;
D = local_table(runDir, 'pbit_decisions.csv');
if ~isempty(D) && ismember('action', D.Properties.VariableNames)
    nDr = sum(D.action == "drift");
end
H = local_holds(runDir);
if ~isempty(H) && any(H.phase_type == "map")
    q = find(H.phase_type == "map");
    nM = numel(q);
    vEnds = H.bias_V(q([1 end])).';
    dP = H.p_hiR(q(end)) - H.p_hiR(q(1));
end
end

function [nX, dur] = local_extends(runDir)
% Number of 'extend' decisions and the duration of the first find hold of a run.
nX = NaN;
dur = NaN;
D = local_table(runDir, 'pbit_decisions.csv');
if ~isempty(D) && ismember('action', D.Properties.VariableNames)
    nX = sum(D.action == "extend");
end
H = local_holds(runDir);
if ~isempty(H) && any(H.phase_type == "find")
    dur = H.duration_s(find(H.phase_type == "find", 1));
end
end

function id = local_err(f)
try
    f();
    id = '(no error)';
catch ex
    id = ex.identifier;
end
end
