% pbit_r4c5_stage9.m -- Stage 9 of the R4C5 campaign (spec table
% smtj_r4c5_stage9_spec_table.md): when is the SET abrupt? A 2 x 2 design of
% the RESET (stage 7a staircase or stage 8 fast RESET) and the SET (stage 7a
% staircase or stage 8 ramp); the four cycle types are interleaved in a
% seeded random order; no kit change (check / hold phases only). A sequence
% of runs (default 9a, 9a2), each after a calibration run as in stages 7 / 8.
% Per run: one warm-up cycle of type D (block 0, kept out of the counts), then
% c9Cfg.n_blk blocks of the four types in random order:
%   type  RESET              SET
%   A     staircase (7a)     staircase (7a)
%   B     fast (stage 8)     staircase (7a)
%   C     staircase (7a)     ramp (stage 8)
%   D     fast (stage 8)     ramp (stage 8)
% Segments of a cycle (every bias hold is followed by a check = contact check
% and a read at -10 mV):
%   rst     staircase: for V in rst_stair.V: rst_stair.n x [hold -V for s], then
%   rfb       for V in rst_stair.fb_V: rst_stair.n x [hold -V for s] (fallback);
%           fast: rst_fast.n x [hold -rst_fast.V for s]
%   rhold0  read hold -0.01 V for rhold0_s, check (R0)
%   set     staircase: for V in set_stair.V: set_stair.n x [hold +V for s];
%           ramp: for V in set_ramp.V: [hold +V for s]
%   rhold1  read hold -0.01 V for rhold1_s, check
% Offline (S9_ANALYZE per run, S9_POOL over the runs): abrupt drops of R at bias
% in the SET holds (as s7_setsw / s8_analyze), dip / rebound / V_rd per cycle,
% counts per type and per factor (Fisher exact test).
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early. A kit
% stop, an error or an R_cal out of range ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c9Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%              'real': the 4200A, only after the spec table
%   c9Runs     cell of distinct run tags in order, '9' + 1 to 4 of a-z / 0-9
%              (default {'9a', '9a2'}); the order of the types comes from the tag
%   c9Cfg      run settings (default local_cfg())
%   c9Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%              on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c9SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c9SimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%              the stand-in (default 1.05 V, 0.3 Hz: stochastic thresholds)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's9'));
if ~exist('c9Mode', 'var'); c9Mode = 'sim'; end
if ~exist('c9Runs', 'var'); c9Runs = {'9a', '9a2'}; end
if ~exist('c9Cfg', 'var'); c9Cfg = local_cfg(); end
if ~exist('c9Cal', 'var'); c9Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c9SimRlow', 'var'); c9SimRlow = 36; end
if ~exist('c9SimSet', 'var'); c9SimSet = struct('V', 1.05, 'hz', 0.3); end
assert(any(strcmp(c9Mode, {'sim', 'real'})), 'pbit_r4c5_stage9:Mode', 'c9Mode must be ''sim'' or ''real''.');
assert(iscellstr(c9Runs) && ~isempty(c9Runs) && all(~cellfun(@isempty, regexp(c9Runs, '^9[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c9Runs)) == numel(c9Runs), 'pbit_r4c5_stage9:Runs', ...
       'c9Runs is a cell of distinct tags ''9'' + 1 to 4 of a-z / 0-9.');
assert(isstruct(c9SimSet) && all(isfield(c9SimSet, {'V', 'hz'})) && c9SimSet.V >= 0.5 && c9SimSet.V <= 1.3 && ...
       c9SimSet.hz > 0, 'pbit_r4c5_stage9:SimSet', 'c9SimSet: V 0.5 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c9Runs);
calPlan = local_cal_plan(c9Cal);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    local_plan(c9Runs{r}, c9Cfg);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE9 mode %s, runs %s, start %s\n', c9Mode, strjoin(c9Runs, ' '), char(datetime('now')));
if c9Cal.on
    fprintf(['STAGE9 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c9Cal.n, c9Cal.V, c9Cal.s, ...
            c9Cal.kmin * c9Cal.ref, c9Cal.kmax * c9Cal.ref, local_kit_est(calPlan.phases));
end
q9 = c9Cfg;
fprintf(['STAGE9 types: A = staircase RESET + staircase SET (7a), B = fast RESET + staircase SET, ' ...
         'C = staircase RESET + ramp SET, D = fast RESET + ramp SET (stage 8)\n']);
fprintf(['STAGE9 staircase RESET: %s V, %d x %g s each, then fallback %s V, %d x each; fast RESET: %d x %+.2f V ' ...
         '%g s; read hold -0.01 V %g s, check (R0)\n'], mat2str(-q9.rst_stair.V), q9.rst_stair.n, q9.rst_stair.s, ...
        mat2str(-q9.rst_stair.fb_V), q9.rst_stair.n, q9.rst_fast.n, -q9.rst_fast.V, q9.rst_fast.s, q9.rhold0_s);
fprintf(['STAGE9 staircase SET: %s V, %d x %g s each; ramp SET: %s V, %g s each; read hold -0.01 V %g s, check; ' ...
         'a check after every bias hold; V_rd at a read <= %.2f x R0\n'], mat2str(q9.set_stair.V), q9.set_stair.n, ...
        q9.set_stair.s, mat2str(q9.set_ramp.V), q9.set_ramp.s, q9.rhold1_s, q9.f_rd);
for r = 1:nRun
    [pl, Mr] = local_plan(c9Runs{r}, c9Cfg);
    fprintf(['STAGE9 plan %s: order %s (block 0 = warm-up %d), seed %d, %d phases, %d holds, ceiling %.2f V, ' ...
             'budget %d s, kit estimate %.0f s\n'], c9Runs{r}, Mr.types, double(c9Cfg.warmup), Mr.seed, ...
            numel(pl.phases), sum(strcmp(cellfun(@(p) p.type, pl.phases, 'UniformOutput', false), 'hold')), ...
            pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
end
fprintf('STAGE9 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE9 analysis: %s | %s\n', which('s9_analyze'), which('s9_pool'));
outBase = fullfile(S, 'hw', 's9_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
for r = 1:nRun
    tag = c9Runs{r};
    % Simulator stand-in (sim only): the stage 7 / 8 model with a stochastic SET (set_V, set_state_hz).
    bip = struct('polarity', -1, 'R_low_Ohm', c9SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c9SimSet.V, 'set_rate', 0.1, 'set_state_hz', c9SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 200 + r);
    k9 = NaN;
    if c9Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c9Cal, c9Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE9 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c9Cal.kmin * c9Cal.ref && calR(r) <= c9Cal.kmax * c9Cal.ref)
            fprintf('STAGE9 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c9Cal.kmin * c9Cal.ref, c9Cal.kmax * c9Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k9 = calR(r) / c9Cal.ref;
    end
    [plan, M] = local_plan(tag, c9Cfg);
    M.k = k9;
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k9); %#ok<SAGROW>
    fprintf('\nSTAGE9 run %s (%s) start %s: R_cal %.4g Ohm, order %s, %d phases, kit estimate %.0f s\n', tag, ...
            M.kind, char(datetime('now')), calR(r), M.types, numel(plan.phases), local_kit_est(plan.phases));
    if strcmp(c9Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage9:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    else
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    if ~isempty(out.phases)
        ip = min(out.phases(end).index, numel(M.roles));
        fprintf('RESULT %s last phase %d of %d (%s, role %s, cycle %d): %s\n', tag, out.phases(end).index, ...
                numel(plan.phases), out.phases(end).type, M.roles{ip}, M.cyc(ip), out.phases(end).outcome);
    end
    M.mode = c9Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c9Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c9Mode, tag, stamp));
        try
            A = s9_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A9 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                copyfile(A.png, out.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A9 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE9 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c9Mode, stamp));
    try
        P = s9_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P9 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE9 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function c = local_cfg()
% Default settings (spec table section 3).
c.rst_stair = struct('V', [0.90 0.98 1.06 1.10 1.14 1.18 1.22 1.26 1.30], 'fb_V', [1.10 0.98], 'n', 4, 's', 2);
c.rst_fast = struct('V', 1.30, 'n', 3, 's', 2);
c.set_stair = struct('V', round(0.90 + 0.05 * (0:8), 3), 'n', 4, 's', 2);
c.set_ramp = struct('V', round([0.90 + 0.02 * (0:15), 1.25, 1.30], 3), 's', 2);
c.rhold0_s = 10;
c.rhold1_s = 5;
c.n_blk = 2;
c.warmup = true;
c.f_rd = 0.65;
c.budget_s = 3000;
end

function local_cfgchk(c)
% Shape of c9Cfg (the bias limits are checked on the plan by local_chk9).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
vec = @(v) isnumeric(v) && isreal(v) && isvector(v) && size(v, 1) == 1 && all(isfinite(v)) && all(v > 0);
assert(isstruct(c) && all(isfield(c, {'rst_stair', 'rst_fast', 'set_stair', 'set_ramp', 'rhold0_s', 'rhold1_s', ...
       'n_blk', 'warmup', 'f_rd', 'budget_s'})), 'pbit_r4c5_stage9:BadCfg', ...
       'c9Cfg needs rst_stair / rst_fast / set_stair / set_ramp / rhold0_s / rhold1_s / n_blk / warmup / f_rd / budget_s.');
a = c.rst_stair;
assert(isstruct(a) && all(isfield(a, {'V', 'fb_V', 'n', 's'})) && vec(a.V) && numel(a.V) >= 2 && ...
       all(diff(a.V) > 0) && vec(a.fb_V) && num(a.n) && a.n == round(a.n) && a.n >= 1 && a.n <= 6 && num(a.s), ...
       'pbit_r4c5_stage9:BadCfg', 'c9Cfg.rst_stair: V increasing row (applied as -V), fb_V row, n 1 to 6, s.');
a = c.rst_fast;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && num(a.n) && a.n == round(a.n) && ...
       a.n >= 1 && a.n <= 6 && num(a.s), 'pbit_r4c5_stage9:BadCfg', 'c9Cfg.rst_fast: V > 0 (applied as -V), n 1 to 6, s.');
a = c.set_stair;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && vec(a.V) && numel(a.V) >= 3 && all(diff(a.V) > 0) && ...
       num(a.n) && a.n == round(a.n) && a.n >= 1 && a.n <= 6 && num(a.s), 'pbit_r4c5_stage9:BadCfg', ...
       'c9Cfg.set_stair: V increasing row of at least 3, n 1 to 6, s.');
a = c.set_ramp;
assert(isstruct(a) && all(isfield(a, {'V', 's'})) && vec(a.V) && numel(a.V) >= 3 && all(diff(a.V) > 0) && ...
       num(a.s), 'pbit_r4c5_stage9:BadCfg', 'c9Cfg.set_ramp: V increasing row of at least 3, s.');
assert(num(c.n_blk) && c.n_blk == round(c.n_blk) && c.n_blk >= 1 && c.n_blk <= 6, 'pbit_r4c5_stage9:BadCfg', ...
       'c9Cfg.n_blk: 1 to 6.');
assert(isscalar(c.warmup) && (islogical(c.warmup) || (num(c.warmup) && any(c.warmup == [0 1]))), ...
       'pbit_r4c5_stage9:BadCfg', 'c9Cfg.warmup is true or false.');
assert(num(c.f_rd) && c.f_rd >= 0.3 && c.f_rd <= 0.95, 'pbit_r4c5_stage9:BadCfg', 'c9Cfg.f_rd: 0.30 to 0.95.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage9:BadCfg', ...
       'c9Cfg.budget_s: 60 to 3240 s.');
assert(num(c.rhold0_s) && num(c.rhold1_s), 'pbit_r4c5_stage9:BadCfg', 'c9Cfg.rhold0_s / rhold1_s: numbers.');
end

function [types, blk, seed] = local_order(tag, c)
% Cycle types in run order: the warm-up D (block 0) when c.warmup, then n_blk
% blocks of A..D, each in a random order from a seed derived from the tag.
seed = 900 + sum(double(tag));
s = RandStream('mt19937ar', 'Seed', seed);
base = 'ABCD';
types = '';
blk = zeros(1, 0);
if c.warmup
    types = 'D';
    blk = 0;
end
for b = 1:c.n_blk
    types = [types, base(randperm(s, 4))]; %#ok<AGROW>
    blk = [blk, b * ones(1, 4)]; %#ok<AGROW>
end
end

function [plan, M] = local_plan(tag, c)
% The phases of one run and M: kind, types, seed, role / block / cycle / x1 /
% x2 per phase. x1: bias of the hold (NaN for checks); x2: index of the hold
% within its role and cycle (NaN for checks).
local_cfgchk(c);
[types, blkC, seed] = local_order(tag, c);
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'C', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for cy = 1:numel(types)
    t = types(cy);
    b = blkC(cy);
    if any(t == 'AC')                       % staircase RESET (7a) with its fallback
        j = 0;
        for V = c.rst_stair.V
            for r = 1:c.rst_stair.n
                j = j + 1;
                L = local_add(L, local_hold(-V, c.rst_stair.s), 'rst', b, cy, round(-V, 3), j);
                L = local_add(L, chk, 'check', b, cy, NaN, NaN);
            end
        end
        j = 0;
        for V = c.rst_stair.fb_V
            for r = 1:c.rst_stair.n
                j = j + 1;
                L = local_add(L, local_hold(-V, c.rst_stair.s), 'rfb', b, cy, round(-V, 3), j);
                L = local_add(L, chk, 'check', b, cy, NaN, NaN);
            end
        end
    else                                    % fast RESET (stage 8)
        for j = 1:c.rst_fast.n
            L = local_add(L, local_hold(-c.rst_fast.V, c.rst_fast.s), 'rst', b, cy, round(-c.rst_fast.V, 3), j);
            L = local_add(L, chk, 'check', b, cy, NaN, NaN);
        end
    end
    L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', b, cy, -0.01, 1);
    L = local_add(L, chk, 'check', b, cy, NaN, NaN);
    if any(t == 'AB')                       % staircase SET (7a)
        j = 0;
        for V = c.set_stair.V
            for r = 1:c.set_stair.n
                j = j + 1;
                L = local_add(L, local_hold(V, c.set_stair.s), 'set', b, cy, round(V, 3), j);
                L = local_add(L, chk, 'check', b, cy, NaN, NaN);
            end
        end
    else                                    % ramp SET (stage 8)
        for j = 1:numel(c.set_ramp.V)
            L = local_add(L, local_hold(c.set_ramp.V(j), c.set_ramp.s), 'set', b, cy, round(c.set_ramp.V(j), 3), j);
            L = local_add(L, chk, 'check', b, cy, NaN, NaN);
        end
    end
    L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', b, cy, -0.01, 1);
    L = local_add(L, chk, 'check', b, cy, NaN, NaN);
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
M = struct('tag', tag, 'kind', 'factorial', 'k', NaN, 'types', types, 'seed', seed);
M.roles = L.R;
M.blk = L.B;
M.cyc = L.C;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk9(plan, M);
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

function local_chk9(plan, M)
% Limits of the stage 9 table: check and hold phases only; |V| <= 1.30 V; a hold
% is a read hold (-0.01 V, 2 to 60 s) or a bias hold (0.50 <= |V| <= 1.30 V,
% 2 to 20 s); kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage9:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 60, 'pbit_r4c5_stage9:Hold', [w 'read hold 2 to 60 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage9:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'check'
        otherwise
            error('pbit_r4c5_stage9:Type', '%sphase type %s is not used in stage 9.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage9:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 / 8).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage9:BadCal', 'c9Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage9:BadCal', 'c9Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage9:BadCal', 'c9Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage9:BadCal', ...
       'c9Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage9:BadCal', 'c9Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage9:BadCal', 'c9Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage9:BadCal', 'c9Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE9 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage9:Locked', 'instrument lock present: %s', lockFile);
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
