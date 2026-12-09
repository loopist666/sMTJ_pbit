% pbit_r4c5_stage12.m -- Stage 12 of the R4C5 campaign (spec table
% smtj_r4c5_stage12_spec_table.md): time-multiplexed Ising network on the one
% cell, gibbs phases of RUN_PBIT_TEST in drop mode (the stochastic switch of
% R4C5 is a SET). Every spin update:
%   pre-SET   hold +pre.V for pre.s, check        (history erase, LRS)
%   RESET     hold -rst.V for rst.s, check (R_pre) (HRS; the gibbs set_V hold)
%   attempt   hold +|V| for att_s, check (R_post)  (the stage 11 test SET)
% with |V| = clip(V50 + 2 beta w I, v_lo, v_hi), I = h_i + sum_j J_ij m_j, and
% m_i = +1 when R_post / R_pre < 1 - theta (theta 0.25 = the stage 11 q <= 0.75);
% an update with R_pre below r_pre_min (the RESET did not take) keeps m_i.
% Blocks of a run (default): C0 (J = 0, 7 spins, h = -1.5 .. +1.5: the P curve
% inside the loop), F1 (ferro pair), AF (antiferro pair), F2 (F1 again). A
% sequence of runs (default 12a, 12a2), each after a calibration run as in
% stages 7 to 11; with c12Adapt a run uses V50 / w of the logistic fit of all
% valid updates of the run before (when that fit is ok and in range).
% Needs the kit with detect 'drop' and r_pre_min_Ohm (dev copy
% scratch/dev/kit_next until installed; sim rehearsals may put it first on
% the path with c12Kit).
% Offline (S12_ANALYZE per run, S12_POOL over the runs): PBIT_GIBBS_REPORT
% (laws, tvd, moments, pairs), the logistic fit of the valid updates, P per
% |V|, R_post / R_pre classes, reads, memory between updates, <m1 m2> of the
% pairs against Boltzmann.
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early. A kit
% stop, an error or an R_cal out of range ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c12Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%               'real': the 4200A, only after the spec table
%   c12P        [required] struct V50 / w / v_lo / v_hi [V]: the P curve of the
%               attempt (the stage 11 fit) and the |V| range
%   c12Ref      struct V50 / w: reference curve for the plots (default c12P)
%   c12Runs     cell of distinct run tags in order, '12' + 1 to 4 of a-z / 0-9
%               (default {'12a', '12a2'}); the plan seed comes from the tag
%   c12Cfg      run settings (default local_cfg())
%   c12Adapt    true (default): refit V50 / w between runs
%   c12Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%               on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c12Kit      '' (default) or (sim only) a folder put first on the path
%   c12SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c12SimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%               the stand-in (default 0.90 V, 0.4 Hz)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('c12Mode', 'var'); c12Mode = 'sim'; end
if ~exist('c12Kit', 'var'); c12Kit = ''; end
assert(any(strcmp(c12Mode, {'sim', 'real'})), 'pbit_r4c5_stage12:Mode', 'c12Mode must be ''sim'' or ''real''.');
assert(ischar(c12Kit) && (isempty(c12Kit) || (strcmp(c12Mode, 'sim') && isfolder(c12Kit))), ...
       'pbit_r4c5_stage12:Kit', 'c12Kit is '''' or (sim only) an existing folder.');
if ~isempty(c12Kit); addpath(c12Kit, '-begin'); end
addpath(fullfile(S, 'ana', 's11'));
addpath(fullfile(S, 'ana', 's12'));
assert(exist('c12P', 'var') == 1, 'pbit_r4c5_stage12:NoP', ...
       'Set c12P (struct V50 / w / v_lo / v_hi from the stage 11 fit) before run().');
local_pchk(c12P);
if ~exist('c12Ref', 'var'); c12Ref = c12P; end
if ~exist('c12Runs', 'var'); c12Runs = {'12a', '12a2'}; end
if ~exist('c12Cfg', 'var'); c12Cfg = local_cfg(); end
if ~exist('c12Adapt', 'var'); c12Adapt = true; end
if ~exist('c12Cal', 'var'); c12Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c12SimRlow', 'var'); c12SimRlow = 36; end
if ~exist('c12SimSet', 'var'); c12SimSet = struct('V', 0.90, 'hz', 0.4); end
assert(iscellstr(c12Runs) && ~isempty(c12Runs) && all(~cellfun(@isempty, regexp(c12Runs, '^12[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c12Runs)) == numel(c12Runs), 'pbit_r4c5_stage12:Runs', ...
       'c12Runs is a cell of distinct tags ''12'' + 1 to 4 of a-z / 0-9.');
assert(isscalar(c12Adapt) && (islogical(c12Adapt) || any(c12Adapt == [0 1])), 'pbit_r4c5_stage12:Adapt', ...
       'c12Adapt is true or false.');
assert(isstruct(c12Ref) && all(isfield(c12Ref, {'V50', 'w'})), 'pbit_r4c5_stage12:Ref', 'c12Ref needs V50 / w.');
assert(isstruct(c12SimSet) && all(isfield(c12SimSet, {'V', 'hz'})) && c12SimSet.V >= 0.4 && c12SimSet.V <= 1.3 && ...
       c12SimSet.hz > 0, 'pbit_r4c5_stage12:SimSet', 'c12SimSet: V 0.4 to 1.3 V, hz > 0.');
kitFile = which('run_pbit_test');
assert(~isempty(kitFile) && contains(fileread(kitFile), 'r_pre_min_Ohm'), 'pbit_r4c5_stage12:KitDrop', ...
       'run_pbit_test (%s) has no drop mode / r_pre_min_Ohm: install the kit change first.', kitFile);
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c12Runs);
calPlan = local_cal_plan(c12Cal);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    local_plan(c12Runs{r}, c12Cfg, c12P);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE12 mode %s, runs %s, adapt %d, start %s\n', c12Mode, strjoin(c12Runs, ' '), c12Adapt, char(datetime('now')));
fprintf('STAGE12 kit: %s | %s\n', kitFile, which('run_pbit_plan'));
fprintf('STAGE12 analysis: %s | %s | %s\n', which('pbit_gibbs_report'), which('s12_analyze'), which('s11_fit'));
if c12Cal.on
    fprintf(['STAGE12 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c12Cal.n, c12Cal.V, c12Cal.s, ...
            c12Cal.kmin * c12Cal.ref, c12Cal.kmax * c12Cal.ref, local_kit_est(calPlan.phases));
end
q12 = c12Cfg;
fprintf(['STAGE12 update: pre-SET %+.2f V %g s, check; RESET %+.2f V %g s, check (R_pre); attempt +|V| %g s, check ' ...
         '(R_post); m = +1 when R_post / R_pre < %.2f; R_pre < %g Ohm keeps m; beta %g, order %s\n'], q12.pre.V, ...
        q12.pre.s, -q12.rst.V, q12.rst.s, q12.att_s, 1 - q12.theta, q12.r_pre_min, q12.beta, q12.order);
fprintf('STAGE12 P curve: V50 %.4f V, w %.4f V, |V| in [%.2f, %.2f] V; reference V50 %.4f V, w %.4f V\n', ...
        c12P.V50, c12P.w, c12P.v_lo, c12P.v_hi, c12Ref.V50, c12Ref.w);
for b = 1:numel(q12.blocks)
    Bk = q12.blocks(b);
    fprintf('STAGE12 block %s: %d spins, %d sweeps, J %s, h %s; |V| at I = h: %s V\n', Bk.name, size(Bk.J, 1), ...
            Bk.n_sweeps, mat2str(Bk.J), mat2str(Bk.h), mat2str(local_va(c12P, q12.beta, Bk.h)));
end
for r = 1:nRun
    [pl, Mr] = local_plan(c12Runs{r}, c12Cfg, c12P);
    fprintf('STAGE12 plan %s: seed %d, %d phases, %d updates, ceiling %.2f V, budget %d s, kit estimate %.0f s\n', ...
            c12Runs{r}, Mr.seed, numel(pl.phases), Mr.n_updates, pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
end
outBase = fullfile(S, 'hw', 's12_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
Pcur = c12P;
for r = 1:nRun
    tag = c12Runs{r};
    % Simulator stand-in (sim only): the stage 7 to 11 model with a stochastic SET (set_V, set_state_hz).
    bip = struct('polarity', -1, 'R_low_Ohm', c12SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c12SimSet.V, 'set_rate', 0.1, 'set_state_hz', c12SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 400 + r);
    k12 = NaN;
    if c12Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c12Cal, c12Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE12 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c12Cal.kmin * c12Cal.ref && calR(r) <= c12Cal.kmax * c12Cal.ref)
            fprintf('STAGE12 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c12Cal.kmin * c12Cal.ref, c12Cal.kmax * c12Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k12 = calR(r) / c12Cal.ref;
    end
    [plan, M] = local_plan(tag, c12Cfg, Pcur);
    M.k = k12;
    M.ref = c12Ref;
    M.adapt = logical(c12Adapt);
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k12); %#ok<SAGROW>
    fprintf(['\nSTAGE12 run %s start %s: R_cal %.4g Ohm, V50 %.4f V, w %.4f V, %d phases, %d updates, ' ...
             'kit estimate %.0f s\n'], tag, char(datetime('now')), calR(r), Pcur.V50, Pcur.w, numel(plan.phases), ...
            M.n_updates, local_kit_est(plan.phases));
    if strcmp(c12Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage12:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    else
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    if ~isempty(out.phases)
        fprintf('RESULT %s last phase %d of %d (%s): %s; %s\n', tag, out.phases(end).index, numel(plan.phases), ...
                out.phases(end).type, out.phases(end).outcome, out.phases(end).note);
    end
    M.mode = c12Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c12Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    A = [];
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'pbit_gibbs.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c12Mode, tag, stamp));
        try
            A = s12_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A12 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            pngs = {A.png, A.report_png};
            for j = 1:numel(pngs)
                if ~isempty(pngs{j}) && isfile(pngs{j}) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                    copyfile(pngs{j}, out.dataset_dir);
                end
            end
            fprintf('RESULT %s report=%s | %s\n', tag, A.png, A.report_png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A12 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
            A = [];
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE12 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
    if c12Adapt && r < nRun
        [Pcur, txt] = local_adapt(Pcur, A);
        fprintf('ADAPT %s -> %s: %s\n', tag, c12Runs{r + 1}, txt);
        summ{end + 1} = sprintf('ADAPT %s -> %s: %s', tag, c12Runs{r + 1}, txt); %#ok<SAGROW>
    end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c12Mode, stamp));
    try
        Q = s12_pool(As, pDir);
        for j = 1:numel(Q.lines)
            fprintf('%s\n', Q.lines{j});
        end
        summ = [summ, Q.lines];
        fprintf('RESULT pool report=%s\n', Q.png);
    catch ex
        fprintf('P12 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE12 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);


% ------------------------------------------------------------------------
function c = local_cfg()
% Default settings (spec table section 3): the update repeats the stage 11
% cycle (std SET +1.30 V 2 s, RESET 3 x -1.30 V 2 s -> one 6 s hold, test SET
% 2 s, q <= 0.75).
F = [0 1; 1 0];
c.pre = struct('V', 1.30, 's', 2);
c.rst = struct('V', 1.30, 's', 6);
c.att_s = 2;
c.theta = 0.25;
c.r_pre_min = 45;
c.beta = 1;
c.order = 'sequential';
c.settle_s = 0.5;
c.blocks = struct('name', {'C0', 'F1', 'AF', 'F2'}, 'J', {zeros(7), F, -F, F}, ...
                  'h', {[-1.5 -1 -0.5 0 0.5 1 1.5], [0 0], [0 0], [0 0]}, 'n_sweeps', {4, 27, 27, 27});
c.budget_s = 3240;
end

function local_cfgchk(c)
% Shape of c12Cfg (the bias limits are checked on the plan by local_chk12).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isstruct(c) && all(isfield(c, {'pre', 'rst', 'att_s', 'theta', 'r_pre_min', 'beta', 'order', 'settle_s', ...
       'blocks', 'budget_s'})), 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg needs pre / rst / att_s / theta / r_pre_min / beta / order / settle_s / blocks / budget_s.');
assert(isstruct(c.pre) && all(isfield(c.pre, {'V', 's'})) && num(c.pre.V) && c.pre.V > 0 && num(c.pre.s), ...
       'pbit_r4c5_stage12:BadCfg', 'c12Cfg.pre: V > 0 (applied as +V), s.');
assert(isstruct(c.rst) && all(isfield(c.rst, {'V', 's'})) && num(c.rst.V) && c.rst.V > 0 && num(c.rst.s), ...
       'pbit_r4c5_stage12:BadCfg', 'c12Cfg.rst: V > 0 (applied as -V), s.');
assert(num(c.att_s) && num(c.theta) && num(c.settle_s) && c.settle_s >= 0, 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg.att_s / theta / settle_s: numbers.');
assert(num(c.beta) && c.beta >= 0 && c.beta <= 3, 'pbit_r4c5_stage12:BadCfg', 'c12Cfg.beta: 0 to 3.');
r = c.r_pre_min;
assert(isnumeric(r) && isscalar(r) && (isnan(r) || (isfinite(r) && r > 0)), 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg.r_pre_min: NaN (off) or > 0 Ohm.');
assert(ischar(c.order) && any(strcmp(c.order, {'sequential', 'random'})), 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg.order: sequential or random.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg.budget_s: 60 to 3240 s.');
B = c.blocks;
assert(isstruct(B) && ~isempty(B) && all(isfield(B, {'name', 'J', 'h', 'n_sweeps'})), 'pbit_r4c5_stage12:BadCfg', ...
       'c12Cfg.blocks: struct array with name / J / h / n_sweeps.');
for b = 1:numel(B)
    J = B(b).J;
    n = size(J, 1);
    assert(ischar(B(b).name) && ~isempty(regexp(B(b).name, '^[A-Za-z0-9_]+$', 'once')), ...
           'pbit_r4c5_stage12:BadCfg', 'block %d: name of letters, digits and underscores.', b);
    assert(isnumeric(J) && isreal(J) && isequal(size(J), [n n]) && n >= 1 && n <= 8 && all(isfinite(J(:))) && ...
           isequal(J, J.') && all(diag(J) == 0), 'pbit_r4c5_stage12:BadCfg', ...
           'block %s: J symmetric n x n (1 <= n <= 8) with a zero diagonal.', B(b).name);
    assert(isnumeric(B(b).h) && numel(B(b).h) == n && all(isfinite(B(b).h)), 'pbit_r4c5_stage12:BadCfg', ...
           'block %s: h of n finite numbers.', B(b).name);
    assert(num(B(b).n_sweeps) && B(b).n_sweeps >= 1 && B(b).n_sweeps == round(B(b).n_sweeps), ...
           'pbit_r4c5_stage12:BadCfg', 'block %s: n_sweeps an integer >= 1.', B(b).name);
end
assert(numel(unique({B.name})) == numel(B), 'pbit_r4c5_stage12:BadCfg', 'c12Cfg.blocks: distinct names.');
end

function local_pchk(P)
% Shape and range of a P curve struct (c12P, or an adapted one).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isstruct(P) && isscalar(P) && all(isfield(P, {'V50', 'w', 'v_lo', 'v_hi'})) && num(P.V50) && num(P.w) && ...
       num(P.v_lo) && num(P.v_hi), 'pbit_r4c5_stage12:BadP', 'c12P: struct with numbers V50 / w / v_lo / v_hi.');
assert(P.v_lo >= 0.50 - 1e-9 && P.v_hi <= 1.30 + 1e-9 && P.v_lo < P.v_hi, 'pbit_r4c5_stage12:BadP', ...
       'c12P: 0.50 <= v_lo < v_hi <= 1.30 V.');
assert(P.V50 >= P.v_lo - 1e-9 && P.V50 <= P.v_hi + 1e-9 && P.w >= 0.005 - 1e-12 && P.w <= 0.5 + 1e-12, ...
       'pbit_r4c5_stage12:BadP', 'c12P: v_lo <= V50 <= v_hi and 0.005 <= w <= 0.5 V.');
end

function Va = local_va(P, beta, I)
% |V| of the attempt for the fields I (the rule of RUN_PBIT_TEST).
Va = round(min(max(P.V50 + 2 * beta * P.w * I, P.v_lo), P.v_hi), 3);
end

function [plan, M] = local_plan(tag, c, P)
% The phases of one run: check, then per block a gibbs phase (drop mode) and a
% check. M: tag, kind, seed, P, cfg, n_updates.
local_cfgchk(c);
local_pchk(P);
chk = struct('type', 'check');
ph = {chk};
nU = 0;
for b = 1:numel(c.blocks)
    Bk = c.blocks(b);
    n = size(Bk.J, 1);
    g = struct('type', 'gibbs', 'name', Bk.name, 'J', double(Bk.J), 'h', double(reshape(Bk.h, 1, n)), ...
               'beta', c.beta, 'V50_V', round(P.V50, 4), 'w_V', P.w, 'set_V', round(-c.rst.V, 3), ...
               'set_s', c.rst.s, 'reset_s', c.att_s, 'reset_sign', 1, 'v_lo', round(P.v_lo, 3), ...
               'v_hi', round(P.v_hi, 3), 'n_sweeps', Bk.n_sweeps, 'order', c.order, 'm0', [], ...
               'theta', c.theta, 'detect', 'drop', 'r_pre_max_Ohm', NaN, 'r_pre_min_Ohm', c.r_pre_min, ...
               'settle_s', c.settle_s, 'pre_V', round(c.pre.V, 3), 'pre_s', c.pre.s);
    ph = [ph, {g, chk}]; %#ok<AGROW>
    nU = nU + n * Bk.n_sweeps;
end
plan = struct('ceiling_V', round(max([c.rst.V, c.pre.V, P.v_hi]), 3), 'label', 'ising', 'stop_after_hits', 50, ...
              'short_ohm', 8, 'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = ph;
plan.budget_s = c.budget_s;
plan.seed = 1200 + sum(double(tag));
M = struct('tag', tag, 'kind', 'ising', 'k', NaN, 'seed', plan.seed, 'P', P, 'cfg', c, 'n_updates', nU);
local_chk12(plan, M);
end

function local_chk12(plan, M)
% Limits of the stage 12 table: check and gibbs phases only (drop mode, attempt
% sign +1); |V| <= 1.30 V; every hold 2 to 20 s and |V| >= 0.50 V; theta 0.10
% to 0.50; kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage12:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'gibbs'
            assert(strcmp(p.detect, 'drop') && p.reset_sign == 1, 'pbit_r4c5_stage12:Gibbs', ...
                   [w 'gibbs phases in drop mode with reset_sign +1 only.']);
            assert(p.set_V <= -0.50 + 1e-9 && p.set_V >= -1.30 - 1e-9 && p.pre_V >= 0.50 - 1e-9 && ...
                   p.pre_V <= 1.30 + 1e-9 && p.v_lo >= 0.50 - 1e-9 && p.v_hi <= 1.30 + 1e-9, ...
                   'pbit_r4c5_stage12:Gibbs', [w 'RESET -0.50 to -1.30 V, pre-SET and attempt +0.50 to +1.30 V.']);
            d = [p.set_s, p.pre_s, p.reset_s];
            assert(all(d >= 2 - 1e-9) && all(d <= 20 + 1e-9), 'pbit_r4c5_stage12:Gibbs', [w 'holds 2 to 20 s.']);
            assert(p.theta >= 0.10 - 1e-9 && p.theta <= 0.50 + 1e-9, 'pbit_r4c5_stage12:Gibbs', ...
                   [w 'theta 0.10 to 0.50.']);
        case 'check'
        otherwise
            error('pbit_r4c5_stage12:Type', '%sphase type %s is not used in stage 12.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage12:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function [P, txt] = local_adapt(P, A)
% V50 / w of the next run: the logistic fit of all valid updates of this run
% when its label is ok, w is 0.005 to 0.5 V and V50 lies in [v_lo, v_hi]; else
% unchanged.
if isempty(A) || ~isfield(A, 'fit') || ~isfield(A.fit, 'label')
    txt = sprintf('no analysis: V50 %.4f V, w %.4f V kept', P.V50, P.w);
    return;
end
F = A.fit;
if strcmp(F.label, 'ok') && F.w >= 0.005 && F.w <= 0.5 && F.V50 >= P.v_lo && F.V50 <= P.v_hi
    txt = sprintf('fit ok (n %d): V50 %.4f -> %.4f V, w %.4f -> %.4f V', F.n, P.V50, F.V50, P.w, F.w);
    P.V50 = round(F.V50, 4);
    P.w = round(F.w, 4);
else
    txt = sprintf('fit %s (V50 %.4f V, w %.4f V): V50 %.4f V, w %.4f V kept', F.label, F.V50, F.w, P.V50, P.w);
end
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 11).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage12:BadCal', 'c12Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage12:BadCal', 'c12Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage12:BadCal', 'c12Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage12:BadCal', ...
       'c12Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage12:BadCal', 'c12Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage12:BadCal', 'c12Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage12:BadCal', 'c12Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE12 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage12:Locked', 'instrument lock present: %s', lockFile);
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
% The rule of RUN_PBIT_TEST: check 5 s, hold duration_s, gibbs n_sweeps x
% spins x (set_s + reset_s + 4, + pre_s + 2 with pre_V), final read 2 s.
est = 2;
for k = 1:numel(ph)
    p = ph{k};
    switch p.type
        case 'check'; est = est + 5;
        case 'hold';  est = est + p.duration_s;
        case 'gibbs'
            pre = isfinite(p.pre_V);
            est = est + p.n_sweeps * size(p.J, 1) * (p.set_s + p.reset_s + 4 + pre * (p.pre_s + 2));
    end
end
end
