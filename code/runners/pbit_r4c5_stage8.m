% pbit_r4c5_stage8.m -- Stage 8 of the R4C5 campaign (spec table
% smtj_r4c5_stage8_spec_table.md): SET switching-voltage distribution from
% repeated identical ramps, no kit change (check / hold phases only). A
% sequence of runs (default 8a, 8a2: the same plan twice), each after a
% calibration run as in stage 7 (check, then c8Cal.n x [hold +c8Cal.V for
% c8Cal.s, check]; R_cal = median of the reads after the last three holds; it
% must lie in kmin..kmax x ref; the plan itself has no bands). Per cycle
% (c8Cfg.n_cyc cycles per run):
%   rst     rst.n x [hold -rst.V for rst.s, check]          (the same RESET every cycle)
%   rhold0  read hold -0.01 V for rhold0_s, check           (R0 = the read before the ramp)
%   ramp    for V in ramp.V: [hold +V for ramp.s, check]    (stepped SET ramp, read after every step)
%   rhold1  read hold -0.01 V for rhold1_s, check           (the state after the ramp)
% Offline (S8_ANALYZE): V_rd = bias of the first ramp step whose read is at or
% below f_rd x R0; abrupt drops of R at bias (as s7_setsw); logistic fits
% (interval censored, bootstrap); S8_COMPARE across the runs.
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early. A kit
% stop, an error or an R_cal out of range ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c8Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%              'real': the 4200A, only after the spec table
%   c8Runs     cell of distinct run tags in order, '8' + 1 to 4 of a-z / 0-9
%              (default {'8a', '8a2'}); every run uses the same plan
%   c8Cfg      run settings (default local_cfg())
%   c8Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%              on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c8SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c8SimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%              the stand-in (default 1.05 V, 0.3 Hz: stochastic thresholds)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's8'));
if ~exist('c8Mode', 'var'); c8Mode = 'sim'; end
if ~exist('c8Runs', 'var'); c8Runs = {'8a', '8a2'}; end
if ~exist('c8Cfg', 'var'); c8Cfg = local_cfg(); end
if ~exist('c8Cal', 'var'); c8Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c8SimRlow', 'var'); c8SimRlow = 36; end
if ~exist('c8SimSet', 'var'); c8SimSet = struct('V', 1.05, 'hz', 0.3); end
assert(any(strcmp(c8Mode, {'sim', 'real'})), 'pbit_r4c5_stage8:Mode', 'c8Mode must be ''sim'' or ''real''.');
assert(iscellstr(c8Runs) && ~isempty(c8Runs) && all(~cellfun(@isempty, regexp(c8Runs, '^8[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c8Runs)) == numel(c8Runs), 'pbit_r4c5_stage8:Runs', ...
       'c8Runs is a cell of distinct tags ''8'' + 1 to 4 of a-z / 0-9.');
assert(isstruct(c8SimSet) && all(isfield(c8SimSet, {'V', 'hz'})) && c8SimSet.V >= 0.5 && c8SimSet.V <= 1.3 && ...
       c8SimSet.hz > 0, 'pbit_r4c5_stage8:SimSet', 'c8SimSet: V 0.5 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c8Runs);
calPlan = local_cal_plan(c8Cal);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    local_plan(c8Runs{r}, c8Cfg);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE8 mode %s, runs %s, start %s\n', c8Mode, strjoin(c8Runs, ' '), char(datetime('now')));
if c8Cal.on
    fprintf(['STAGE8 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c8Cal.n, c8Cal.V, c8Cal.s, ...
            c8Cal.kmin * c8Cal.ref, c8Cal.kmax * c8Cal.ref, local_kit_est(calPlan.phases));
end
q8 = c8Cfg;
fprintf(['STAGE8 per cycle: %d x [hold %+.2f V %g s, check]; read hold -0.01 V %g s, check; ramp %s V with %g s ' ...
         'per step and a check after every step; read hold -0.01 V %g s, check; %d cycles per run; V_rd at a read ' ...
         '<= %.2f x R0\n'], q8.rst.n, -q8.rst.V, q8.rst.s, q8.rhold0_s, mat2str(q8.ramp.V), q8.ramp.s, q8.rhold1_s, ...
        q8.n_cyc, q8.f_rd);
for r = 1:nRun
    [pl, Mr] = local_plan(c8Runs{r}, c8Cfg);
    fprintf('STAGE8 plan %s (%s): %d phases, %d holds, ceiling %.2f V, budget %d s, kit estimate %.0f s\n', ...
            c8Runs{r}, Mr.kind, numel(pl.phases), sum(strcmp(cellfun(@(p) p.type, pl.phases, 'UniformOutput', false), ...
            'hold')), pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
end
fprintf('STAGE8 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE8 analysis: %s | %s\n', which('s8_analyze'), which('s8_compare'));
outBase = fullfile(S, 'hw', 's8_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
for r = 1:nRun
    tag = c8Runs{r};
    % Simulator stand-in (sim only): the stage 7 model with a stochastic SET (set_V, set_state_hz).
    bip = struct('polarity', -1, 'R_low_Ohm', c8SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c8SimSet.V, 'set_rate', 0.1, 'set_state_hz', c8SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 100 + r);
    k8 = NaN;
    if c8Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c8Cal, c8Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE8 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c8Cal.kmin * c8Cal.ref && calR(r) <= c8Cal.kmax * c8Cal.ref)
            fprintf('STAGE8 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c8Cal.kmin * c8Cal.ref, c8Cal.kmax * c8Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k8 = calR(r) / c8Cal.ref;
    end
    [plan, M] = local_plan(tag, c8Cfg);
    M.k = k8;
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k8); %#ok<SAGROW>
    fprintf('\nSTAGE8 run %s (%s) start %s: R_cal %.4g Ohm, %d phases, kit estimate %.0f s\n', tag, M.kind, ...
            char(datetime('now')), calR(r), numel(plan.phases), local_kit_est(plan.phases));
    if strcmp(c8Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage8:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    else
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    if ~isempty(out.phases)
        lastRole = M.roles{min(out.phases(end).index, numel(M.roles))};
        fprintf('RESULT %s last phase %d of %d (%s, role %s, cycle %d): %s\n', tag, out.phases(end).index, ...
                numel(plan.phases), out.phases(end).type, lastRole, M.cyc(min(out.phases(end).index, numel(M.cyc))), ...
                out.phases(end).outcome);
    end
    M.mode = c8Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c8Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c8Mode, tag, stamp));
        try
            A = s8_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A8 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                copyfile(A.png, out.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A8 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE8 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
end
if numel(As) >= 2
    cDir = fullfile(outBase, sprintf('%s_compare_%s', c8Mode, stamp));
    try
        Cc = s8_compare(As, cDir);
        for j = 1:numel(Cc.lines)
            fprintf('%s\n', Cc.lines{j});
        end
        summ = [summ, Cc.lines];
        fprintf('RESULT compare report=%s\n', Cc.png);
    catch ex
        fprintf('C8 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE8 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function c = local_cfg()
% Default settings (spec table section 3).
c.rst = struct('V', 1.30, 'n', 3, 's', 2);
c.rhold0_s = 10;
c.ramp = struct('V', round([0.90 + 0.02 * (0:15), 1.25, 1.30], 3), 's', 2);
c.rhold1_s = 5;
c.n_cyc = 18;
c.f_rd = 0.65;
c.budget_s = 3000;
end

function local_cfgchk(c)
% Shape of c8Cfg (the bias limits are checked on the plan by local_chk8).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isstruct(c) && all(isfield(c, {'rst', 'rhold0_s', 'ramp', 'rhold1_s', 'n_cyc', 'f_rd', 'budget_s'})), ...
       'pbit_r4c5_stage8:BadCfg', 'c8Cfg needs rst / rhold0_s / ramp / rhold1_s / n_cyc / f_rd / budget_s.');
assert(num(c.rst.V) && c.rst.V > 0 && num(c.rst.n) && c.rst.n == round(c.rst.n) && c.rst.n >= 1 && ...
       c.rst.n <= 6 && num(c.rst.s), 'pbit_r4c5_stage8:BadCfg', 'c8Cfg.rst: V > 0 (applied as -V), n 1 to 6, s.');
v = c.ramp.V;
assert(isnumeric(v) && isvector(v) && numel(v) >= 3 && all(isfinite(v)) && all(diff(v) > 0) && all(v > 0) && ...
       num(c.ramp.s), 'pbit_r4c5_stage8:BadCfg', 'c8Cfg.ramp.V: at least 3 increasing positive biases.');
assert(num(c.n_cyc) && c.n_cyc == round(c.n_cyc) && c.n_cyc >= 1 && c.n_cyc <= 60, 'pbit_r4c5_stage8:BadCfg', ...
       'c8Cfg.n_cyc: 1 to 60.');
assert(num(c.f_rd) && c.f_rd >= 0.3 && c.f_rd <= 0.95, 'pbit_r4c5_stage8:BadCfg', 'c8Cfg.f_rd: 0.30 to 0.95.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage8:BadCfg', ...
       'c8Cfg.budget_s: 60 to 3240 s.');
assert(num(c.rhold0_s) && num(c.rhold1_s), 'pbit_r4c5_stage8:BadCfg', 'c8Cfg.rhold0_s / rhold1_s: numbers.');
end

function [plan, M] = local_plan(tag, c)
% The phases of one run and M: kind, role / block / cycle / x1 / x2 per phase.
% x1: bias of the hold (NaN for checks); x2: index of the hold within its role
% and cycle (NaN for checks).
local_cfgchk(c);
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'C', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for cy = 1:c.n_cyc
    for j = 1:c.rst.n
        L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rst', 0, cy, round(-c.rst.V, 3), j);
        L = local_add(L, chk, 'check', 0, cy, NaN, NaN);
    end
    L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', 0, cy, -0.01, 1);
    L = local_add(L, chk, 'check', 0, cy, NaN, NaN);
    for j = 1:numel(c.ramp.V)
        L = local_add(L, local_hold(c.ramp.V(j), c.ramp.s), 'ramp', 0, cy, round(c.ramp.V(j), 3), j);
        L = local_add(L, chk, 'check', 0, cy, NaN, NaN);
    end
    L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', 0, cy, -0.01, 1);
    L = local_add(L, chk, 'check', 0, cy, NaN, NaN);
end
vols = [];
for i = 1:numel(L.P)
    p = L.P{i};
    if isfield(p, 'V_V'); vols = [vols, p.V_V]; end %#ok<AGROW>
end
plan = struct('ceiling_V', round(max(abs(vols)), 3), 'label', 'write', 'stop_after_hits', 50, 'short_ohm', 8, ...
              'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = L.P;
plan.budget_s = c.budget_s;
M = struct('tag', tag, 'kind', 'ramp', 'k', NaN);
M.roles = L.R;
M.blk = L.B;
M.cyc = L.C;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk8(plan, M);
end

function L = local_add(L, ph, role, b, cy, x1, x2)
% Appends one phase with its role, block, cycle and values.
L.P{end + 1} = ph;
L.R{end + 1} = role;
L.B(end + 1) = b;
L.C(end + 1) = cy;
L.X1(end + 1) = x1;
L.X2(end + 1) = x2;
end

function h = local_hold(V, d)
h = struct('type', 'hold', 'V_V', round(V, 3), 'duration_s', d);
end

function local_chk8(plan, M)
% Limits of the stage 8 table: check and hold phases only; |V| <= 1.30 V; a hold
% is a read hold (-0.01 V, 2 to 60 s) or a bias hold (0.50 <= |V| <= 1.30 V,
% 2 to 20 s); kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage8:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 60, 'pbit_r4c5_stage8:Hold', [w 'read hold 2 to 60 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage8:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'check'
        otherwise
            error('pbit_r4c5_stage8:Type', '%sphase type %s is not used in stage 8.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage8:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stage 7).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage8:BadCal', 'c8Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage8:BadCal', 'c8Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage8:BadCal', 'c8Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage8:BadCal', ...
       'c8Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage8:BadCal', 'c8Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage8:BadCal', 'c8Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage8:BadCal', 'c8Cal: 0.5 <= kmin < 1 < kmax <= 3.');
chk = struct('type', 'check');
ph = {chk};
for k = 1:cal.n
    ph = [ph, {struct('type', 'hold', 'V_V', round(cal.V, 3), 'duration_s', cal.s), chk}]; %#ok<AGROW>
end
plan = struct('ceiling_V', round(cal.V, 3), 'label', 'write', 'stop_after_hits', 50, 'short_ohm', 8, ...
              'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = ph;
plan.budget_s = 300;
end

function [Rc, out] = local_cal_run(plan, cal, mode, lockFile, bip, tag)
% One calibration run. Rc = median of the reads after the last three holds
% (NaN with fewer than three); prints the reads and R at bias of every hold.
fprintf('\nSTAGE8 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage8:Locked', 'instrument lock present: %s', lockFile);
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
else
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
end
fprintf('CAL %s status=%s reason=%s\n', tag, out.status, out.reason);
fprintf('CAL %s run_dir=%s dataset_dir=%s\n', tag, out.run_dir, out.dataset_dir);
Rc = NaN;
if isempty(out.run_dir) || exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') ~= 2
    fprintf('CAL %s: no data\n', tag);
    return;
end
try
    W = pbit_write_report(out.run_dir, '', struct('kind', 'holds'));
    H = W.holds;
    k = find(H.bias_V > 0);
    rd = H.R_post_Ohm(k);
    rd = rd(isfinite(rd));
    if numel(rd) >= 3; Rc = median(rd(end - 2:end)); end
    pre = NaN;
    if ~isempty(k); pre = H.R_pre_Ohm(k(1)); end
    fprintf(['CAL %s: read before %.4g Ohm; reads after the %+.2f V holds %s Ohm; R at bias (end of hold) %s Ohm; ' ...
             'R_cal %.4g Ohm (scale %.3f)\n'], tag, pre, cal.V, mat2str(round(H.R_post_Ohm(k).', 2)), ...
            mat2str(round(H.R_end_Ohm(k).', 2)), Rc, Rc / cal.ref);
catch ex
    fprintf('CAL %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
end
end

function est = local_kit_est(ph)
% The rule of RUN_PBIT_TEST: check 5 s, prepare numel(biases) x (hold_s + 2),
% hold duration_s, final read 2 s.
est = 2;
for k = 1:numel(ph)
    p = ph{k};
    switch p.type
        case 'check';   est = est + 5;
        case 'prepare'; est = est + numel(p.biases_V) * (p.hold_s + 2);
        case 'hold';    est = est + p.duration_s;
    end
end
end
