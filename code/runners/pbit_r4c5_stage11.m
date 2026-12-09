% pbit_r4c5_stage11.m -- Stage 11 of the R4C5 campaign (spec table
% smtj_r4c5_stage11_spec_table.md): single-pulse SET transfer curve / P curve.
% Every cycle restores a reference state (standard SET, then a fast RESET),
% reads R0, applies ONE test SET hold at +V_k and reads r1 = the response;
% the test biases are interleaved in blocks (every block holds every bias of
% the grid once, in a seeded random order from the run tag); no kit change
% (check / hold phases only). A sequence of runs (default 11a, 11a2), each
% after a calibration run as in stages 7 to 9.
% Segments of a cycle (every bias hold is followed by a check = contact check
% and a read at -10 mV):
%   std     std.n x [hold +std.V for std.s]          (standard SET, R_std)
%   rst     rst.n x [hold -rst.V for rst.s]          (fast RESET of stage 8)
%   rhold0  read hold -0.01 V for rhold0_s, check    (R0)
%   test    hold +V_k for test.s, check              (r1, q = r1 / R0)
%   rhold1  read hold -0.01 V for rhold1_s, check    (R_fin, retention)
% Offline (S11_ANALYZE per run, S11_POOL over the runs): per cycle q = r1 / R0,
% switched when q <= thr; P(switch | V) with Wilson intervals and a logistic
% maximum-likelihood fit; the spread of q per bias (graded or two-level);
% R(t) at bias in the test hold (abrupt drops, as s9_analyze); branch tracking
% from R_std; retention over the final read hold.
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early. A kit
% stop, an error or an R_cal out of range ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c11Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%               'real': the 4200A, only after the spec table
%   c11Runs     cell of distinct run tags in order, '11' + 1 to 4 of a-z / 0-9
%               (default {'11a', '11a2'}); the bias order comes from the tag
%   c11Cfg      run settings (default local_cfg())
%   c11Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%               on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c11SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c11SimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%               the stand-in (default 0.90 V, 0.4 Hz)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's11'));
if ~exist('c11Mode', 'var'); c11Mode = 'sim'; end
if ~exist('c11Runs', 'var'); c11Runs = {'11a', '11a2'}; end
if ~exist('c11Cfg', 'var'); c11Cfg = local_cfg(); end
if ~exist('c11Cal', 'var'); c11Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c11SimRlow', 'var'); c11SimRlow = 36; end
if ~exist('c11SimSet', 'var'); c11SimSet = struct('V', 0.90, 'hz', 0.4); end
assert(any(strcmp(c11Mode, {'sim', 'real'})), 'pbit_r4c5_stage11:Mode', 'c11Mode must be ''sim'' or ''real''.');
assert(iscellstr(c11Runs) && ~isempty(c11Runs) && all(~cellfun(@isempty, regexp(c11Runs, '^11[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c11Runs)) == numel(c11Runs), 'pbit_r4c5_stage11:Runs', ...
       'c11Runs is a cell of distinct tags ''11'' + 1 to 4 of a-z / 0-9.');
assert(isstruct(c11SimSet) && all(isfield(c11SimSet, {'V', 'hz'})) && c11SimSet.V >= 0.4 && c11SimSet.V <= 1.3 && ...
       c11SimSet.hz > 0, 'pbit_r4c5_stage11:SimSet', 'c11SimSet: V 0.4 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c11Runs);
calPlan = local_cal_plan(c11Cal);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    local_plan(c11Runs{r}, c11Cfg);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE11 mode %s, runs %s, start %s\n', c11Mode, strjoin(c11Runs, ' '), char(datetime('now')));
if c11Cal.on
    fprintf(['STAGE11 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c11Cal.n, c11Cal.V, c11Cal.s, ...
            c11Cal.kmin * c11Cal.ref, c11Cal.kmax * c11Cal.ref, local_kit_est(calPlan.phases));
end
q11 = c11Cfg;
fprintf(['STAGE11 cycle: standard SET %d x [%+.2f V %g s]; fast RESET %d x [%+.2f V %g s]; read hold -0.01 V %g s ' ...
         '(R0); test SET 1 x [+V_k %g s] (r1); read hold -0.01 V %g s; a check after every hold\n'], q11.std.n, ...
        q11.std.V, q11.std.s, q11.rst.n, -q11.rst.V, q11.rst.s, q11.rhold0_s, q11.test.s, q11.rhold1_s);
fprintf('STAGE11 test biases %s V, %d blocks; switched when r1 / R0 <= %.2f; high branch when R_std > %.0f Ohm\n', ...
        mat2str(q11.test.V), q11.test.n_rep, q11.thr, q11.branch_ohm);
for r = 1:nRun
    [pl, Mr] = local_plan(c11Runs{r}, c11Cfg);
    fprintf(['STAGE11 plan %s: seed %d, %d cycles, %d phases, %d holds, ceiling %.2f V, budget %d s, ' ...
             'kit estimate %.0f s\n'], c11Runs{r}, Mr.seed, numel(Mr.Vseq), numel(pl.phases), ...
            sum(strcmp(cellfun(@(p) p.type, pl.phases, 'UniformOutput', false), 'hold')), pl.ceiling_V, ...
            pl.budget_s, local_kit_est(pl.phases));
    fprintf('STAGE11 plan %s bias order: %s\n', c11Runs{r}, sprintf('%.2f ', Mr.Vseq));
end
fprintf('STAGE11 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE11 analysis: %s | %s\n', which('s11_analyze'), which('s11_pool'));
outBase = fullfile(S, 'hw', 's11_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
for r = 1:nRun
    tag = c11Runs{r};
    % Simulator stand-in (sim only): the stage 7 to 9 model with a stochastic SET (set_V, set_state_hz).
    bip = struct('polarity', -1, 'R_low_Ohm', c11SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c11SimSet.V, 'set_rate', 0.1, 'set_state_hz', c11SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 300 + r);
    k11 = NaN;
    if c11Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c11Cal, c11Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE11 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c11Cal.kmin * c11Cal.ref && calR(r) <= c11Cal.kmax * c11Cal.ref)
            fprintf('STAGE11 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c11Cal.kmin * c11Cal.ref, c11Cal.kmax * c11Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k11 = calR(r) / c11Cal.ref;
    end
    [plan, M] = local_plan(tag, c11Cfg);
    M.k = k11;
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k11); %#ok<SAGROW>
    fprintf('\nSTAGE11 run %s (%s) start %s: R_cal %.4g Ohm, %d cycles, %d phases, kit estimate %.0f s\n', tag, ...
            M.kind, char(datetime('now')), calR(r), numel(M.Vseq), numel(plan.phases), local_kit_est(plan.phases));
    if strcmp(c11Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage11:Locked', 'instrument lock present: %s', lockFile);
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
    M.mode = c11Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c11Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c11Mode, tag, stamp));
        try
            A = s11_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A11 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                copyfile(A.png, out.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A11 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE11 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c11Mode, stamp));
    try
        P = s11_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P11 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE11 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function c = local_cfg()
% Default settings (spec table section 3). The grid covers the low state seen
% after the stage 10 switch (ramp V_rd +0.80 .. +1.06 V, LRS ~34 Ohm).
c.std = struct('V', 1.20, 'n', 1, 's', 2);
c.rst = struct('V', 1.30, 'n', 3, 's', 2);
c.test = struct('V', [0.60 0.70 0.80 0.85 0.90 0.95 1.00 1.05 1.10 1.20], 'n_rep', 5, 's', 2);
c.rhold0_s = 10;
c.rhold1_s = 5;
c.thr = 0.75;
c.branch_ohm = 60;
c.budget_s = 3000;
end

function local_cfgchk(c)
% Shape of c11Cfg (the bias limits are checked on the plan by local_chk11).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
vec = @(v) isnumeric(v) && isreal(v) && isvector(v) && size(v, 1) == 1 && all(isfinite(v)) && all(v > 0);
cnt = @(x) num(x) && x == round(x) && x >= 1 && x <= 6;
assert(isstruct(c) && all(isfield(c, {'std', 'rst', 'test', 'rhold0_s', 'rhold1_s', 'thr', 'branch_ohm', ...
       'budget_s'})), 'pbit_r4c5_stage11:BadCfg', ...
       'c11Cfg needs std / rst / test / rhold0_s / rhold1_s / thr / branch_ohm / budget_s.');
a = c.std;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n) && num(a.s), ...
       'pbit_r4c5_stage11:BadCfg', 'c11Cfg.std: V > 0, n 1 to 6, s.');
a = c.rst;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n) && num(a.s), ...
       'pbit_r4c5_stage11:BadCfg', 'c11Cfg.rst: V > 0 (applied as -V), n 1 to 6, s.');
a = c.test;
assert(isstruct(a) && all(isfield(a, {'V', 'n_rep', 's'})) && vec(a.V) && numel(a.V) >= 3 && ...
       numel(unique(round(a.V, 3))) == numel(a.V) && num(a.n_rep) && a.n_rep == round(a.n_rep) && ...
       a.n_rep >= 1 && a.n_rep <= 20 && num(a.s), 'pbit_r4c5_stage11:BadCfg', ...
       'c11Cfg.test: V row of at least 3 distinct biases, n_rep 1 to 20, s.');
assert(num(c.thr) && c.thr >= 0.3 && c.thr <= 0.95, 'pbit_r4c5_stage11:BadCfg', 'c11Cfg.thr: 0.30 to 0.95.');
assert(num(c.branch_ohm) && c.branch_ohm >= 20 && c.branch_ohm <= 200, 'pbit_r4c5_stage11:BadCfg', ...
       'c11Cfg.branch_ohm: 20 to 200 Ohm.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage11:BadCfg', ...
       'c11Cfg.budget_s: 60 to 3240 s.');
assert(num(c.rhold0_s) && num(c.rhold1_s), 'pbit_r4c5_stage11:BadCfg', 'c11Cfg.rhold0_s / rhold1_s: numbers.');
end

function [Vseq, blk, seed] = local_order(tag, c)
% Test biases in run order: n_rep blocks, each with every bias of the grid
% once, in a random order from a seed derived from the tag.
seed = 1000 + sum(double(tag));
s = RandStream('mt19937ar', 'Seed', seed);
V = round(c.test.V, 3);
nV = numel(V);
Vseq = zeros(1, 0);
blk = zeros(1, 0);
for b = 1:c.test.n_rep
    Vseq = [Vseq, V(randperm(s, nV))]; %#ok<AGROW>
    blk = [blk, b * ones(1, nV)]; %#ok<AGROW>
end
end

function [plan, M] = local_plan(tag, c)
% The phases of one run and M: kind, seed, Vseq / vblk (test bias and block
% per cycle), role / block / cycle / x1 / x2 per phase. x1: bias of the hold
% (NaN for checks); x2: index of the hold within its role and cycle (NaN for
% checks).
local_cfgchk(c);
[Vseq, blkC, seed] = local_order(tag, c);
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'C', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for cy = 1:numel(Vseq)
    b = blkC(cy);
    for j = 1:c.std.n                       % standard SET
        L = local_add(L, local_hold(c.std.V, c.std.s), 'std', b, cy, round(c.std.V, 3), j);
        L = local_add(L, chk, 'check', b, cy, NaN, NaN);
    end
    for j = 1:c.rst.n                       % fast RESET (stage 8)
        L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rst', b, cy, round(-c.rst.V, 3), j);
        L = local_add(L, chk, 'check', b, cy, NaN, NaN);
    end
    L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', b, cy, -0.01, 1);
    L = local_add(L, chk, 'check', b, cy, NaN, NaN);
    L = local_add(L, local_hold(Vseq(cy), c.test.s), 'test', b, cy, round(Vseq(cy), 3), 1);
    L = local_add(L, chk, 'check', b, cy, NaN, NaN);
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
M = struct('tag', tag, 'kind', 'pcurve', 'k', NaN, 'seed', seed);
M.Vseq = Vseq;
M.vblk = blkC;
M.roles = L.R;
M.blk = L.B;
M.cyc = L.C;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk11(plan, M);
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

function local_chk11(plan, M)
% Limits of the stage 11 table: check and hold phases only; |V| <= 1.30 V; a
% hold is a read hold (-0.01 V, 2 to 60 s) or a bias hold (0.50 <= |V| <= 1.30
% V, 2 to 20 s); kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage11:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 60, 'pbit_r4c5_stage11:Hold', [w 'read hold 2 to 60 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage11:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'check'
        otherwise
            error('pbit_r4c5_stage11:Type', '%sphase type %s is not used in stage 11.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage11:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 9).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage11:BadCal', 'c11Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage11:BadCal', 'c11Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage11:BadCal', 'c11Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage11:BadCal', ...
       'c11Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage11:BadCal', 'c11Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage11:BadCal', 'c11Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage11:BadCal', 'c11Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE11 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage11:Locked', 'instrument lock present: %s', lockFile);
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
