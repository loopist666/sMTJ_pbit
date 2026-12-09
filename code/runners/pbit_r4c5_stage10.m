% pbit_r4c5_stage10.m -- Stage 10 of the R4C5 campaign (spec table
% smtj_r4c5_stage10_spec_table.md): write test of the slow state variable.
% Stages 8 and 9 showed that the SET threshold under a ramp (V_rd) and the LRS
% read move together with a slow hidden state: gentle ramp cycles push it up
% (low branch: LRS 40-48 Ohm, V_rd +0.90 V; high branch: 65-90 Ohm, V_rd
% +1.16..+1.20 V), abrupt SETs at +1.30 V (8a2) moved it down. Stage 10
% alternates write units with probes (no kit change, check / hold phases only):
%   P  probe       fast RESET rst.n x [-rst.V for rst.s] (no checks), read hold
%                  -0.01 V rhold0_s, check (R0); ramp SET +ramp.V(1) ...
%                  +ramp.V(end), ramp.s each, a check after every hold; read
%                  hold -0.01 V rhold1_s, check (R_fin)
%   D  down-write  dw.n x [dw.rst_n x (-dw.rst_V for dw.s), +dw.V for dw.s,
%                  check] (a direct SET at the top bias from the HRS)
%   U  up-write    the stage 7a / 9 staircase RESET (-uw.V levels, uw.n holds of
%                  uw.s each, then the fallback levels -uw.fb_V) without
%                  checks, then one check
% Every run has a fixed unit sequence (default 10a PPDPPPUPPPDPPPUPPP, 10a2
% PPUPPPDPPPUPPPDPPP), each run after a calibration run as in stages 7 to 9.
% Offline (S10_ANALYZE per run, S10_POOL over the runs): per probe V_rd (first
% ramp read <= f_rd x R0), the onset V_on (<= f_on x R0), R0, R_fin, R(t) at
% bias; per write unit the reads after the D SETs (abrupt drops, t_sw) or after
% the U staircase; the effect of every write on the next probes (dV_rd, dR_fin;
% loose labels down / none / up / mixed) and the spread of the written states.
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early. A kit
% stop, an error or an R_cal out of range ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c10Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%               'real': the 4200A, only after the spec table
%   c10Runs     cell of distinct run tags in order, '10' + 1 to 4 of a-z / 0-9
%               (default {'10a', '10a2'})
%   c10Seq      cell of unit sequences, one per run (letters P / D / U, first P;
%               default {'PPDPPPUPPPDPPPUPPP', 'PPUPPPDPPPUPPPDPPP'})
%   c10Cfg      run settings (default local_cfg())
%   c10Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%               on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c10SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c10SimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%               the stand-in (default 1.00 V, 0.4 Hz)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's10'));
if ~exist('c10Mode', 'var'); c10Mode = 'sim'; end
if ~exist('c10Runs', 'var'); c10Runs = {'10a', '10a2'}; end
if ~exist('c10Seq', 'var'); c10Seq = {'PPDPPPUPPPDPPPUPPP', 'PPUPPPDPPPUPPPDPPP'}; end
if ~exist('c10Cfg', 'var'); c10Cfg = local_cfg(); end
if ~exist('c10Cal', 'var'); c10Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c10SimRlow', 'var'); c10SimRlow = 36; end
if ~exist('c10SimSet', 'var'); c10SimSet = struct('V', 1.00, 'hz', 0.4); end
assert(any(strcmp(c10Mode, {'sim', 'real'})), 'pbit_r4c5_stage10:Mode', 'c10Mode must be ''sim'' or ''real''.');
assert(iscellstr(c10Runs) && ~isempty(c10Runs) && all(~cellfun(@isempty, regexp(c10Runs, '^10[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c10Runs)) == numel(c10Runs), 'pbit_r4c5_stage10:Runs', ...
       'c10Runs is a cell of distinct tags ''10'' + 1 to 4 of a-z / 0-9.');
assert(iscellstr(c10Seq) && numel(c10Seq) == numel(c10Runs), 'pbit_r4c5_stage10:Seq', ...
       'c10Seq is a cell of unit sequences, one per run.');
assert(isstruct(c10SimSet) && all(isfield(c10SimSet, {'V', 'hz'})) && c10SimSet.V >= 0.4 && c10SimSet.V <= 1.3 && ...
       c10SimSet.hz > 0, 'pbit_r4c5_stage10:SimSet', 'c10SimSet: V 0.4 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c10Runs);
calPlan = local_cal_plan(c10Cal);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    local_plan(c10Runs{r}, c10Seq{r}, c10Cfg);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE10 mode %s, runs %s, start %s\n', c10Mode, strjoin(c10Runs, ' '), char(datetime('now')));
if c10Cal.on
    fprintf(['STAGE10 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c10Cal.n, c10Cal.V, c10Cal.s, ...
            c10Cal.kmin * c10Cal.ref, c10Cal.kmax * c10Cal.ref, local_kit_est(calPlan.phases));
end
q10 = c10Cfg;
fprintf(['STAGE10 probe P: fast RESET %d x [%+.2f V %g s] (no checks); read hold -0.01 V %g s, check (R0); ramp SET ' ...
         '%+.2f..%+.2f V (%d holds of %g s, a check after each); read hold -0.01 V %g s, check (R_fin)\n'], q10.rst.n, ...
        -q10.rst.V, q10.rst.s, q10.rhold0_s, q10.ramp.V(1), q10.ramp.V(end), numel(q10.ramp.V), q10.ramp.s, q10.rhold1_s);
fprintf('STAGE10 ramp biases %s V; V_rd at a read <= %.2f x R0, onset V_on at <= %.2f x R0\n', ...
        mat2str(q10.ramp.V), q10.f_rd, q10.f_on);
fprintf(['STAGE10 down-write D: %d x [%d x (%+.2f V %g s), %+.2f V %g s, check]; up-write U: staircase RESET %s V, ' ...
         '%d x %g s each, fallback %s V (%d holds, no checks), check\n'], q10.dw.n, q10.dw.rst_n, -q10.dw.rst_V, ...
        q10.dw.s, q10.dw.V, q10.dw.s, mat2str(-q10.uw.V), q10.uw.n, q10.uw.s, mat2str(-q10.uw.fb_V), ...
        q10.uw.n * (numel(q10.uw.V) + numel(q10.uw.fb_V)));
for r = 1:nRun
    [pl, Mr] = local_plan(c10Runs{r}, c10Seq{r}, c10Cfg);
    fprintf(['STAGE10 plan %s: sequence %s (%d probes, %d D, %d U), %d phases, %d holds, ceiling %.2f V, ' ...
             'budget %d s, kit estimate %.0f s\n'], c10Runs{r}, Mr.seq, sum(Mr.seq == 'P'), sum(Mr.seq == 'D'), ...
            sum(Mr.seq == 'U'), numel(pl.phases), sum(strcmp(cellfun(@(p) p.type, pl.phases, 'UniformOutput', false), ...
            'hold')), pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
end
fprintf('STAGE10 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE10 analysis: %s | %s\n', which('s10_analyze'), which('s10_pool'));
outBase = fullfile(S, 'hw', 's10_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
for r = 1:nRun
    tag = c10Runs{r};
    % Simulator stand-in (sim only): the stage 7 to 9 model with a stochastic SET (set_V, set_state_hz).
    bip = struct('polarity', -1, 'R_low_Ohm', c10SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c10SimSet.V, 'set_rate', 0.1, 'set_state_hz', c10SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 400 + r);
    k10 = NaN;
    if c10Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c10Cal, c10Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE10 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c10Cal.kmin * c10Cal.ref && calR(r) <= c10Cal.kmax * c10Cal.ref)
            fprintf('STAGE10 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c10Cal.kmin * c10Cal.ref, c10Cal.kmax * c10Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k10 = calR(r) / c10Cal.ref;
    end
    [plan, M] = local_plan(tag, c10Seq{r}, c10Cfg);
    M.k = k10;
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k10); %#ok<SAGROW>
    fprintf('\nSTAGE10 run %s (%s) start %s: R_cal %.4g Ohm, sequence %s, %d phases, kit estimate %.0f s\n', tag, ...
            M.kind, char(datetime('now')), calR(r), M.seq, numel(plan.phases), local_kit_est(plan.phases));
    if strcmp(c10Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage10:Locked', 'instrument lock present: %s', lockFile);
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
        fprintf('RESULT %s last phase %d of %d (%s, role %s, unit %d): %s\n', tag, out.phases(end).index, ...
                numel(plan.phases), out.phases(end).type, M.roles{ip}, M.cyc(ip), out.phases(end).outcome);
    end
    M.mode = c10Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c10Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c10Mode, tag, stamp));
        try
            A = s10_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A10 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                copyfile(A.png, out.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A10 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE10 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c10Mode, stamp));
    try
        P = s10_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P10 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE10 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

function c = local_cfg()
% Default settings of stage 10 (spec table section 1).
c = struct();
c.rst = struct('V', 1.30, 'n', 3, 's', 2);
c.ramp = struct('V', round([0.80 + 0.02 * (0:20), 1.25, 1.30], 3), 's', 2);
c.rhold0_s = 10;
c.rhold1_s = 5;
c.dw = struct('n', 10, 'rst_V', 1.30, 'rst_n', 3, 'V', 1.30, 's', 2);
c.uw = struct('V', [0.90 0.98 1.06 1.10 1.14 1.18 1.22 1.26 1.30], 'fb_V', [1.10 0.98], 'n', 4, 's', 2);
c.f_rd = 0.65;
c.f_on = 0.85;
c.budget_s = 3000;
end

function local_cfgchk(c)
% Shape of c10Cfg (the bias limits are checked on the plan by local_chk10).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
vec = @(v) isnumeric(v) && isreal(v) && isvector(v) && size(v, 1) == 1 && all(isfinite(v)) && all(v > 0);
cnt = @(x, hi) num(x) && x == round(x) && x >= 1 && x <= hi;
assert(isstruct(c) && all(isfield(c, {'rst', 'ramp', 'rhold0_s', 'rhold1_s', 'dw', 'uw', 'f_rd', 'f_on', ...
       'budget_s'})), 'pbit_r4c5_stage10:BadCfg', ...
       'c10Cfg needs rst / ramp / rhold0_s / rhold1_s / dw / uw / f_rd / f_on / budget_s.');
a = c.rst;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n, 6) && num(a.s), ...
       'pbit_r4c5_stage10:BadCfg', 'c10Cfg.rst: V > 0 (applied as -V), n 1 to 6, s.');
a = c.ramp;
assert(isstruct(a) && all(isfield(a, {'V', 's'})) && vec(a.V) && numel(a.V) >= 3 && all(diff(a.V) > 0) && ...
       num(a.s), 'pbit_r4c5_stage10:BadCfg', 'c10Cfg.ramp: increasing row of at least 3 biases, s.');
a = c.dw;
assert(isstruct(a) && all(isfield(a, {'n', 'rst_V', 'rst_n', 'V', 's'})) && cnt(a.n, 20) && num(a.rst_V) && ...
       a.rst_V > 0 && cnt(a.rst_n, 6) && num(a.V) && a.V > 0 && num(a.s), 'pbit_r4c5_stage10:BadCfg', ...
       'c10Cfg.dw: n 1 to 20, rst_V > 0, rst_n 1 to 6, V > 0, s.');
a = c.uw;
assert(isstruct(a) && all(isfield(a, {'V', 'fb_V', 'n', 's'})) && vec(a.V) && (isempty(a.fb_V) || vec(a.fb_V)) && ...
       cnt(a.n, 10) && num(a.s), 'pbit_r4c5_stage10:BadCfg', ...
       'c10Cfg.uw: V row > 0, fb_V row > 0 or empty, n 1 to 10, s.');
assert(num(c.f_rd) && num(c.f_on) && c.f_rd >= 0.3 && c.f_rd < c.f_on && c.f_on <= 0.95, ...
       'pbit_r4c5_stage10:BadCfg', 'c10Cfg: 0.30 <= f_rd < f_on <= 0.95.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage10:BadCfg', ...
       'c10Cfg.budget_s: 60 to 3240 s.');
assert(num(c.rhold0_s) && num(c.rhold1_s), 'pbit_r4c5_stage10:BadCfg', 'c10Cfg.rhold0_s / rhold1_s: numbers.');
end

function [plan, M] = local_plan(tag, seq, c)
% The phases of one run and M: the unit sequence; per unit the write block
% (writes so far), the probe position after the last write (write units 0) and
% the kind of the last write ('-' before the first); role / block / unit / x1 /
% x2 per phase. x1: bias of the hold (NaN for checks); x2: index of the hold
% within its role and unit (NaN for checks).
local_cfgchk(c);
assert(ischar(seq) && size(seq, 1) == 1 && ~isempty(seq) && all(ismember(seq, 'PDU')) && seq(1) == 'P', ...
       'pbit_r4c5_stage10:Seq', 'Sequence of %s: a row of P / D / U starting with P.', tag);
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'C', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
nU = numel(seq);
ublk = zeros(1, nU);
upos = zeros(1, nU);
ulast = repmat('-', 1, nU);
w = 0;
pos = 0;
last = '-';
uwV = [reshape(repmat(c.uw.V, c.uw.n, 1), 1, []), reshape(repmat(c.uw.fb_V, c.uw.n, 1), 1, [])];
for u = 1:nU
    switch seq(u)
        case 'P'
            pos = pos + 1;
            for j = 1:c.rst.n                       % fast RESET (no checks)
                L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rst', w, u, round(-c.rst.V, 3), j);
            end
            L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', w, u, -0.01, 1);
            L = local_add(L, chk, 'check', w, u, NaN, NaN);
            for j = 1:numel(c.ramp.V)               % ramp SET, a check after every hold
                L = local_add(L, local_hold(c.ramp.V(j), c.ramp.s), 'set', w, u, round(c.ramp.V(j), 3), j);
                L = local_add(L, chk, 'check', w, u, NaN, NaN);
            end
            L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', w, u, -0.01, 1);
            L = local_add(L, chk, 'check', w, u, NaN, NaN);
        case 'D'
            w = w + 1;
            pos = 0;
            last = 'D';
            for k = 1:c.dw.n                        % RESET to the HRS, direct SET, check
                for j = 1:c.dw.rst_n
                    L = local_add(L, local_hold(-c.dw.rst_V, c.dw.s), 'dwr', w, u, round(-c.dw.rst_V, 3), ...
                                  (k - 1) * c.dw.rst_n + j);
                end
                L = local_add(L, local_hold(c.dw.V, c.dw.s), 'dws', w, u, round(c.dw.V, 3), k);
                L = local_add(L, chk, 'check', w, u, NaN, NaN);
            end
        case 'U'
            w = w + 1;
            pos = 0;
            last = 'U';
            for j = 1:numel(uwV)                    % staircase RESET (no checks), then one check
                L = local_add(L, local_hold(-uwV(j), c.uw.s), 'uw', w, u, round(-uwV(j), 3), j);
            end
            L = local_add(L, chk, 'check', w, u, NaN, NaN);
    end
    ublk(u) = w;
    upos(u) = pos;
    ulast(u) = last;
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
M = struct('tag', tag, 'kind', 'write', 'k', NaN, 'seq', seq);
M.ublk = ublk;
M.upos = upos;
M.ulast = ulast;
M.roles = L.R;
M.blk = L.B;
M.cyc = L.C;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk10(plan, M);
end

function L = local_add(L, ph, role, b, cy, x1, x2)
% Appends one phase with its role, block, unit and values.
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

function local_chk10(plan, M)
% Limits of the stage 10 table: check and hold phases only; |V| <= 1.30 V; a
% hold is a read hold (-0.01 V, 2 to 60 s) or a bias hold (0.50 <= |V| <= 1.30
% V, 2 to 20 s); kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage10:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 60, 'pbit_r4c5_stage10:Hold', [w 'read hold 2 to 60 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage10:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'check'
        otherwise
            error('pbit_r4c5_stage10:Type', '%sphase type %s is not used in stage 10.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage10:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 9).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage10:BadCal', 'c10Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage10:BadCal', 'c10Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage10:BadCal', 'c10Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage10:BadCal', ...
       'c10Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage10:BadCal', 'c10Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage10:BadCal', 'c10Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage10:BadCal', 'c10Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE10 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage10:Locked', 'instrument lock present: %s', lockFile);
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
