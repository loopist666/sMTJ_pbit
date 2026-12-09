% pbit_r4c5_stage13.m -- Stage 13 of the R4C5 campaign (spec table
% smtj_r4c5_stage13_spec_table.md): multi-level write from a reset state.
% Stage 12 showed that the D write (fast RESET, read hold, then the kit
% PREPARE phase steps a SET ladder up to +1.50 V until the read is in a band)
% brings the slow state back down every time, that every U cycle after it
% ratchets the state up again (sawtooth), and that the partial SET fraction s
% follows the state. This stage therefore resets before every write: an
% episode is one D write (band [D.lo, D.hi], tighter than stage 12) and one
% write cycle (fast RESET, read hold (R0), one test SET at +V_t (r1), read
% hold of rhold1_s (R_fin: relaxation / retention)). The test biases test.V
% are interleaved in blocks over the episodes (every block holds each bias
% once, in a seeded order from the run tag). Per test bias this gives the
% distribution of the written level (r1, R_fin, s = (R0 - r1) / (R0 - R_ref);
% R_ref = R_std when std.n > 0, else R_D): the programmable level / p-bit
% curve from one reset state. No kit change (check / hold / prepare phases).
% A prepare that ends 'overshoot' (read below D.lo) or 'not_ready' (ladder
% used up) ends the kit run; the runner then starts a new kit run (a sub run)
% at the next unit (the write cycle of the same episode; the analysis flags
% it), up to cfg.max_sub sub runs and cfg.tag_s seconds per run tag. A
% sequence of run tags (default 13a, 13a2), each after a calibration run as
% in stages 7 to 12.
% Units of an episode (every hold is followed by a check = contact check and a
% read at -10 mV; the prepare reads after every step itself):
%   D   rst.n x [hold -rst.V for rst.s] (drst); read hold -0.01 V for
%       rhold0_s (drh0, R0_D); prepare over D.V (dprep, R_v = last read; a
%       step ends early on a compliance hit or when the median R at bias is
%       at or below D.stop_ohm); read hold -0.01 V for D.rhold_s (drh1, R_D)
%   U   std.n x [hold +std.V for std.s] (std, R_std; std.n may be 0); rst.n x
%       [hold -rst.V for rst.s] (rst); read hold -0.01 V for rhold0_s
%       (rhold0, R0); hold +V_t for test.s (test, r1); read hold -0.01 V for
%       rhold1_s (rhold1, R_fin)
% After the last unit: read hold -0.01 V for final_s, check (retention).
% Offline (S13_ANALYZE per run tag over its sub runs, S13_POOL over the
% tags): D outcome and reads; per test bias the level distribution (r1,
% R_fin, s), level separation (d', bits), the s curve and the binary p-bit
% view P(s > thr), relaxation, trends. Stops inside each kit run: short < 8
% Ohm on 3 samples, open > 1 MOhm for 5 s, 50 compliance hits in a row,
% |I| > 135 mA; a kit stop, an error or an R_cal out of range ends the
% sequence. Exploration mode (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c13Mode      'sim' (default): PbitSimDevice stand-in; 'real': the 4200A
%   c13Runs      cell of distinct run tags, '13' + 1 to 4 of a-z / 0-9
%                (default {'13a', '13a2'}); the test bias order comes from
%                the tag
%   c13Cfg       run settings (default local_cfg())
%   c13Cal       calibration: struct on / V / n / s / ref / kmin / kmax;
%                default on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin
%                0.70, kmax 3.00
%   c13SimRlow   sim only: R_low of the stand-in [Ohm] (default 32, inside the
%                default D band [20, 36] Ohm)
%   c13SimSet    sim only: struct V / hz, SET threshold [V] and SET rate [Hz]
%                of the stand-in (default 0.90 V, 0.4 Hz)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's13'));
if ~exist('c13Mode', 'var'); c13Mode = 'sim'; end
if ~exist('c13Runs', 'var'); c13Runs = {'13a', '13a2'}; end
if ~exist('c13Cfg', 'var'); c13Cfg = local_cfg(); end
if ~exist('c13Cal', 'var'); c13Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c13SimRlow', 'var'); c13SimRlow = 32; end
if ~exist('c13SimSet', 'var'); c13SimSet = struct('V', 0.90, 'hz', 0.4); end
assert(any(strcmp(c13Mode, {'sim', 'real'})), 'pbit_r4c5_stage13:Mode', 'c13Mode must be ''sim'' or ''real''.');
assert(iscellstr(c13Runs) && ~isempty(c13Runs) && all(~cellfun(@isempty, regexp(c13Runs, '^13[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c13Runs)) == numel(c13Runs), 'pbit_r4c5_stage13:Runs', ...
       'c13Runs is a cell of distinct tags ''13'' + 1 to 4 of a-z / 0-9.');
assert(isstruct(c13SimSet) && all(isfield(c13SimSet, {'V', 'hz'})) && c13SimSet.V >= 0.4 && c13SimSet.V <= 1.3 && ...
       c13SimSet.hz > 0, 'pbit_r4c5_stage13:SimSet', 'c13SimSet: V 0.4 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c13Runs);
calPlan = local_cal_plan(c13Cal);
q13 = c13Cfg;
for r = 1:nRun                              % every full plan is built (and checked) before any bias
    local_plan(c13Runs{r}, q13, []);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE13 mode %s, runs %s, start %s\n', c13Mode, strjoin(c13Runs, ' '), char(datetime('now')));
if c13Cal.on
    fprintf(['STAGE13 calibration before every run tag: check + %d x [hold %+.2f V %g s, check]; R_cal = median of ' ...
             'the last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c13Cal.n, c13Cal.V, c13Cal.s, ...
            c13Cal.kmin * c13Cal.ref, c13Cal.kmax * c13Cal.ref, local_kit_est(calPlan.phases));
end
fprintf(['STAGE13 D write: fast RESET %d x [%+.2f V %g s]; read hold -0.01 V %g s (R0_D); prepare SET ladder %s V ' ...
         'of %g s steps, a read after each, until the read is in [%g, %g] Ohm (step ends early on a compliance hit or ' ...
         'median R at bias <= %g Ohm); read hold -0.01 V %g s (R_D)\n'], q13.rst.n, -q13.rst.V, q13.rst.s, ...
        q13.rhold0_s, mat2str(q13.D.V), q13.D.hold_s, q13.D.lo, q13.D.hi, q13.D.stop_ohm, q13.D.rhold_s);
fprintf(['STAGE13 write cycle: standard SET %d x [%+.2f V %g s]; fast RESET %d x [%+.2f V %g s]; read hold -0.01 V ' ...
         '%g s (R0); test SET 1 x [+V_t %g s] (r1); read hold -0.01 V %g s (R_fin); a check after every hold\n'], ...
        q13.std.n, q13.std.V, q13.std.s, q13.rst.n, -q13.rst.V, q13.rst.s, q13.rhold0_s, q13.test.s, q13.rhold1_s);
fprintf(['STAGE13 %d episodes per run tag: D, then %d write cycle(s) at test biases %s V (blocks over the episodes); ' ...
         'final read hold %g s; p-bit threshold s > %g\n'], q13.n_ep, q13.n_u, mat2str(q13.test.V), q13.final_s, q13.thr);
for r = 1:nRun
    [pl, Mr] = local_plan(c13Runs{r}, q13, []);
    fprintf('STAGE13 plan %s: seed %d, %d units, %d phases, ceiling %.2f V, budget %d s, kit estimate %.0f s\n', ...
            c13Runs{r}, Mr.seed, numel(Mr.utype), numel(pl.phases), pl.ceiling_V, pl.budget_s, ...
            local_kit_est(pl.phases));
    fprintf('STAGE13 plan %s test bias order: %s\n', c13Runs{r}, sprintf('%.3f ', Mr.uV(Mr.utype == 'U')));
end
fprintf(['STAGE13 sub runs: a prepare that ends overshoot / not_ready ends the kit run; the next sub run starts ' ...
         'with the next unit (at most %d sub runs and %d s per run tag)\n'], q13.max_sub, q13.tag_s);
fprintf('STAGE13 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE13 analysis: %s | %s\n', which('s13_analyze'), which('s13_pool'));
outBase = fullfile(S, 'hw', 's13_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
stopAll = false;
for r = 1:nRun
    tag = c13Runs{r};
    % Simulator stand-in (sim only): the stage 7 to 12 model (two levels, stochastic SET).
    bip = struct('polarity', -1, 'R_low_Ohm', c13SimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c13SimSet.V, 'set_rate', 0.1, 'set_state_hz', c13SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 400 + r);
    k13 = NaN;
    tTag = tic;
    if c13Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c13Cal, c13Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE13 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c13Cal.kmin * c13Cal.ref && calR(r) <= c13Cal.kmax * c13Cal.ref)
            fprintf('STAGE13 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c13Cal.kmin * c13Cal.ref, c13Cal.kmax * c13Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k13 = calR(r) / c13Cal.ref;
    end
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k13); %#ok<SAGROW>
    [~, Mf] = local_plan(tag, q13, []);
    todo = 1:numel(Mf.utype);
    Ms = {};
    nSub = 0;
    while ~isempty(todo)
        left = q13.tag_s - toc(tTag);
        if nSub >= q13.max_sub || left < 180
            fprintf('STAGE13 %s: %d units not run (%d sub runs, %.0f s left of the tag time)\n', tag, numel(todo), ...
                    nSub, left);
            summ{end + 1} = sprintf('NOTE %s: %d units not run (%d sub runs, %.0f s left)', tag, numel(todo), ...
                                    nSub, left); %#ok<SAGROW>
            break;
        end
        nSub = nSub + 1;
        [plan, M] = local_plan(tag, q13, todo);
        plan.budget_s = round(min(q13.budget_s, left - 60));
        sub = sprintf('%s_%d', tag, nSub);
        M.k = k13;
        M.sub = nSub;
        fprintf('\nSTAGE13 run %s start %s: units %d..%d (%d), %d phases, kit estimate %.0f s, budget %d s\n', ...
                sub, char(datetime('now')), todo(1), todo(end), numel(todo), numel(plan.phases), ...
                local_kit_est(plan.phases), plan.budget_s);
        if strcmp(c13Mode, 'real')
            assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage13:Locked', 'instrument lock present: %s', lockFile);
            out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
        else
            bip.seed = 400 + 10 * r + nSub;
            out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
        end
        fprintf('RESULT %s status=%s\n', sub, out.status);
        fprintf('RESULT %s reason=%s\n', sub, out.reason);
        fprintf('RESULT %s run_dir=%s\n', sub, out.run_dir);
        fprintf('RESULT %s dataset_dir=%s\n', sub, out.dataset_dir);
        lastU = NaN;
        lastType = '';
        lastOut = '';
        if ~isempty(out.phases)
            ip = out.phases(end).index;
            lastType = char(out.phases(end).type);
            lastOut = char(out.phases(end).outcome);
            if ip >= 1 && ip <= numel(M.roles); lastU = M.un(ip); end
            fprintf('RESULT %s last phase %d of %d (%s, role %s, unit %d): %s\n', sub, ip, numel(plan.phases), ...
                    lastType, M.roles{min(max(ip, 1), numel(M.roles))}, lastU, lastOut);
        end
        M.mode = c13Mode;
        M.run_dir = out.run_dir;
        M.dataset_dir = out.dataset_dir;
        M.status = out.status;
        M.reason = out.reason;
        M.R_cal = calR(r);
        M.ph_out = out.phases;
        try
            fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c13Mode, sub, stamp)), 'w');
            fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
            fclose(fid);
        catch ex
            fprintf('META %s failed: %s\n', sub, ex.message);
        end
        if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
            Ms{end + 1} = M; %#ok<SAGROW>
        end
        if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
            fprintf('STAGE13 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', sub, ...
                    out.status, out.reason);
            summ{end + 1} = sprintf('STOP %s: status %s, %s', sub, out.status, out.reason); %#ok<SAGROW>
            stopAll = true;
            break;
        end
        if strcmp(out.reason, goal)
            todo = [];
        elseif strcmp(lastType, 'prepare') && any(strcmp(lastOut, {'overshoot', 'not_ready'})) && isfinite(lastU)
            todo = todo(todo > lastU);
            fprintf('STAGE13 %s: unit %d (D of episode %d) ended %s; %d units left\n', sub, lastU, Mf.uep(lastU), ...
                    lastOut, numel(todo));
        else
            fprintf('STAGE13 %s: not every goal reached (%s); the run tag ends.\n', sub, out.reason);
            summ{end + 1} = sprintf('NOTE %s: %s', sub, out.reason); %#ok<SAGROW>
            break;
        end
    end
    summ{end + 1} = sprintf('RUNS %s: %d sub runs', tag, nSub); %#ok<SAGROW>
    if ~isempty(Ms)
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c13Mode, tag, stamp));
        try
            A = s13_analyze(Ms, oDir);
            for j = 1:numel(A.lines)
                fprintf('A13 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(Ms{end}.dataset_dir) && isfolder(Ms{end}.dataset_dir)
                copyfile(A.png, Ms{end}.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A13 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if stopAll; break; end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c13Mode, stamp));
    try
        P = s13_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P13 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE13 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);


function c = local_cfg()
% Default settings (spec table section 3). An episode is one D write and n_u
% write cycles. std.n = 0: no standard SET in the write cycle (s then uses R_D
% of the episode as the reference). test.V: test biases; the n_ep x n_u write
% cycles in order are filled with blocks of numel(test.V) cycles, every block
% holds each bias once. D: the D write (prepare over the SET ladder D.V, steps
% of D.hold_s, until the read is in [D.lo, D.hi] Ohm; a step ends early on a
% compliance hit or when the median R at bias is at or below D.stop_ohm; read
% hold D.rhold_s after it). rhold1_s: read hold after the test SET (R_fin,
% relaxation). thr and branch_ohm are only used by the analysis (p-bit
% threshold on s; split of R0 into a low and a high group).
c.std = struct('V', 1.30, 'n', 0, 's', 2);
c.rst = struct('V', 1.30, 'n', 3, 's', 2);
c.rhold0_s = 10;
c.rhold1_s = 30;
c.test = struct('V', [0.90 1.00 1.10 1.20 1.30], 's', 2);
c.n_u = 1;
c.n_ep = 20;
c.D = struct('V', [1.30 1.35 1.40 1.45 1.50], 'hold_s', 2, 'settle_s', 0.5, 'lo', 20, 'hi', 36, ...
             'stop_ohm', 16, 'rhold_s', 10);
c.final_s = 60;
c.thr = 0.5;
c.branch_ohm = 60;
c.budget_s = 3240;
c.tag_s = 3300;
c.max_sub = 20;
end

function local_cfgchk(c)
% Shape of c13Cfg (the bias limits are checked on the plan by local_chk13).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
cnt = @(x, lo) num(x) && x == round(x) && x >= lo && x <= 6;
id = 'pbit_r4c5_stage13:BadCfg';
assert(isstruct(c) && all(isfield(c, {'std', 'rst', 'rhold0_s', 'rhold1_s', 'test', 'n_u', 'n_ep', 'D', 'final_s', ...
       'thr', 'branch_ohm', 'budget_s', 'tag_s', 'max_sub'})), id, ['c13Cfg needs std / rst / rhold0_s / ' ...
       'rhold1_s / test / n_u / n_ep / D / final_s / thr / branch_ohm / budget_s / tag_s / max_sub.']);
a = c.std;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n, 0) && num(a.s), id, ...
       'c13Cfg.std: V > 0, n 0 to 6, s.');
a = c.rst;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n, 1) && num(a.s), id, ...
       'c13Cfg.rst: V > 0 (applied as -V), n 1 to 6, s.');
a = c.test;
assert(isstruct(a) && all(isfield(a, {'V', 's'})) && isnumeric(a.V) && isreal(a.V) && isrow(a.V) && ...
       numel(a.V) >= 1 && numel(a.V) <= 8 && all(isfinite(a.V)) && numel(unique(a.V)) == numel(a.V) && ...
       all(a.V >= 0.50) && all(a.V <= 1.30) && num(a.s), id, ...
       'c13Cfg.test: V a row of 1 to 8 distinct biases 0.50 to 1.30 V, s.');
assert(num(c.n_u) && c.n_u == round(c.n_u) && c.n_u >= 1 && c.n_u <= 30, id, 'c13Cfg.n_u: 1 to 30 write cycles.');
assert(num(c.n_ep) && c.n_ep == round(c.n_ep) && c.n_ep >= 1 && c.n_ep <= 40, id, 'c13Cfg.n_ep: 1 to 40.');
assert(mod(c.n_ep * c.n_u, numel(c.test.V)) == 0, id, 'c13Cfg: n_ep * n_u must be a multiple of numel(test.V).');
a = c.D;
assert(isstruct(a) && all(isfield(a, {'V', 'hold_s', 'settle_s', 'lo', 'hi', 'stop_ohm', 'rhold_s'})) && ...
       isnumeric(a.V) && isreal(a.V) && isrow(a.V) && ~isempty(a.V) && all(isfinite(a.V)) && all(a.V >= 0.50) && ...
       all(a.V <= 1.50) && all(diff(a.V) >= 0), id, 'c13Cfg.D.V: a non-decreasing row of biases 0.50 to 1.50 V.');
assert(num(a.hold_s) && a.hold_s >= 2 && a.hold_s <= 20 && num(a.settle_s) && a.settle_s >= 0 && ...
       a.settle_s < a.hold_s, id, 'c13Cfg.D: hold_s 2 to 20 s, 0 <= settle_s < hold_s.');
assert(num(a.lo) && num(a.hi) && a.lo >= 20 && a.hi <= 200 && a.hi > a.lo, id, 'c13Cfg.D: 20 <= lo < hi <= 200 Ohm.');
assert(isnumeric(a.stop_ohm) && isscalar(a.stop_ohm) && (isnan(a.stop_ohm) || (a.stop_ohm >= 8 && a.stop_ohm <= 40)), ...
       id, 'c13Cfg.D.stop_ohm: NaN or 8 to 40 Ohm.');
assert(num(a.rhold_s) && a.rhold_s >= 2 && a.rhold_s <= 180, id, 'c13Cfg.D.rhold_s: 2 to 180 s.');
assert(num(c.final_s) && c.final_s >= 2 && c.final_s <= 180, id, 'c13Cfg.final_s: 2 to 180 s.');
assert(num(c.thr) && c.thr >= 0.1 && c.thr <= 0.95, id, 'c13Cfg.thr: 0.1 to 0.95.');
assert(num(c.branch_ohm) && c.branch_ohm >= 20 && c.branch_ohm <= 200, id, 'c13Cfg.branch_ohm: 20 to 200 Ohm.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, id, 'c13Cfg.budget_s: 60 to 3240 s.');
assert(num(c.tag_s) && c.tag_s >= 300 && c.tag_s <= 3600, id, 'c13Cfg.tag_s: 300 to 3600 s.');
assert(num(c.max_sub) && c.max_sub == round(c.max_sub) && c.max_sub >= 1 && c.max_sub <= 30, id, ...
       'c13Cfg.max_sub: 1 to 30.');
assert(num(c.rhold0_s) && num(c.rhold1_s), id, 'c13Cfg.rhold0_s / rhold1_s: numbers.');
end

function [Vt, seed] = local_order(tag, c)
% Test bias per write cycle (n_ep x n_u): the n_ep * n_u write cycles in order
% are filled with consecutive blocks of numel(test.V) cycles, every block a
% random permutation of test.V from a seed derived from the tag.
seed = 1310 + sum(double(tag));
s = RandStream('mt19937ar', 'Seed', seed);
nV = numel(c.test.V);
n = c.n_ep * c.n_u;
v = zeros(1, n);
for g = 1:n / nV
    v((g - 1) * nV + (1:nV)) = c.test.V(randperm(s, nV));
end
Vt = reshape(v, c.n_u, c.n_ep).';
end

function [ut, ue, uk, uV] = local_units(c, Vt)
% Units of a run tag in order: per episode one D write, then n_u write cycles.
% ut: 'D' / 'U'; ue: episode; uk: write cycle within the episode (0 for D);
% uV: test bias (NaN for D).
n = c.n_ep * (1 + c.n_u);
ut = repmat('U', 1, n);
ue = zeros(1, n);
uk = zeros(1, n);
uV = NaN(1, n);
i = 0;
for e = 1:c.n_ep
    i = i + 1;
    ut(i) = 'D';
    ue(i) = e;
    for k = 1:c.n_u
        i = i + 1;
        ue(i) = e;
        uk(i) = k;
        uV(i) = Vt(e, k);
    end
end
end

function [plan, M] = local_plan(tag, c, todo)
% The phases of one kit run over the units todo (all units when empty) and M:
% kind, seed, utype / uep / uk / uV per unit of the full tag, todo, and role /
% episode / unit / x1 / x2 per phase. x1: bias of the hold (NaN for checks and
% the prepare); x2: index of the hold within its role and unit (NaN for checks).
local_cfgchk(c);
[Vt, seed] = local_order(tag, c);
[ut, ue, uk, uV] = local_units(c, Vt);
if isempty(todo); todo = 1:numel(ut); end
assert(all(todo >= 1 & todo <= numel(ut) & todo == round(todo)) && all(diff(todo) > 0), ...
       'pbit_r4c5_stage13:Todo', 'todo: increasing unit indices of the tag.');
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'E', [], 'U', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for u = todo
    e = ue(u);
    if ut(u) == 'D'
        for j = 1:c.rst.n                   % fast RESET
            L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'drst', e, u, round(-c.rst.V, 3), j);
            L = local_add(L, chk, 'check', e, u, NaN, NaN);
        end
        L = local_add(L, local_hold(-0.01, c.rhold0_s), 'drh0', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
        pr = struct('type', 'prepare', 'biases_V', round(c.D.V, 3), 'r_lo_Ohm', c.D.lo, 'r_hi_Ohm', c.D.hi, ...
                    'hold_s', c.D.hold_s, 'hold_stop_ohm', c.D.stop_ohm, 'settle_s', c.D.settle_s);
        L = local_add(L, pr, 'dprep', e, u, NaN, 1);
        L = local_add(L, local_hold(-0.01, c.D.rhold_s), 'drh1', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
    else
        for j = 1:c.std.n                   % standard SET (none when std.n = 0)
            L = local_add(L, local_hold(c.std.V, c.std.s), 'std', e, u, round(c.std.V, 3), j);
            L = local_add(L, chk, 'check', e, u, NaN, NaN);
        end
        for j = 1:c.rst.n                   % fast RESET
            L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rst', e, u, round(-c.rst.V, 3), j);
            L = local_add(L, chk, 'check', e, u, NaN, NaN);
        end
        L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
        L = local_add(L, local_hold(uV(u), c.test.s), 'test', e, u, round(uV(u), 3), 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
        L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
    end
end
L = local_add(L, local_hold(-0.01, c.final_s), 'final', 0, 0, -0.01, 1);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
vols = [];
for i = 1:numel(L.P)
    p = L.P{i};
    if isfield(p, 'V_V'); vols = [vols, p.V_V]; end %#ok<AGROW>
    if isfield(p, 'biases_V'); vols = [vols, p.biases_V]; end %#ok<AGROW>
end
plan = struct('ceiling_V', round(max(abs(vols)), 3), 'label', 'write', 'stop_after_hits', 50, 'short_ohm', 8, ...
              'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = L.P;
plan.budget_s = c.budget_s;
M = struct('tag', tag, 'kind', 'dwrite', 'k', NaN, 'seed', seed);
M.utype = ut;
M.uep = ue;
M.uk = uk;
M.uV = uV;
M.todo = todo;
M.roles = L.R;
M.ep = L.E;
M.un = L.U;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk13(plan, M);
end

function L = local_add(L, ph, role, e, u, x1, x2)
% Appends one phase with its role, episode, unit and values.
L.P{end + 1} = ph;
L.R{end + 1} = role;
L.E(end + 1) = e;
L.U(end + 1) = u;
L.X1(end + 1) = x1;
L.X2(end + 1) = x2;
end

function h = local_hold(V, d)
h = struct('type', 'hold', 'V_V', round(V, 3), 'duration_s', d);
end

function local_chk13(plan, M)
% Limits of the stage 13 table: check / hold / prepare phases only; |V| <= 1.50
% V (above 1.30 V only in the prepare of the D write); a hold is a read hold
% (-0.01 V, 2 to 180 s) or a bias hold (0.50 <= |V| <= 1.30 V, 2 to 20 s); a
% prepare steps positive biases 0.50 to 1.50 V with holds of 2 to 20 s, a band
% inside 20..200 Ohm and hold_stop_ohm NaN or >= 8 Ohm; kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.50 + 1e-9, 'pbit_r4c5_stage13:Ceiling', [w 'ceiling above 1.50 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 180, 'pbit_r4c5_stage13:Hold', [w 'read hold 2 to 180 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage13:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'prepare'
            assert(all(p.biases_V >= 0.50 - 1e-9) && all(p.biases_V <= 1.50 + 1e-9) && p.hold_s >= 2 && ...
                   p.hold_s <= 20 && p.r_lo_Ohm >= 20 && p.r_hi_Ohm <= 200 && p.r_hi_Ohm > p.r_lo_Ohm && ...
                   (isnan(p.hold_stop_ohm) || p.hold_stop_ohm >= 8), 'pbit_r4c5_stage13:Prepare', ...
                   [w 'prepare: biases +0.50 to +1.50 V, holds 2 to 20 s, band 20..200 Ohm, hold_stop_ohm NaN or >= 8.']);
        case 'check'
        otherwise
            error('pbit_r4c5_stage13:Type', '%sphase type %s is not used in stage 13.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage13:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 12).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage13:BadCal', 'c13Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage13:BadCal', 'c13Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage13:BadCal', 'c13Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage13:BadCal', ...
       'c13Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage13:BadCal', 'c13Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage13:BadCal', 'c13Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage13:BadCal', 'c13Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE13 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage13:Locked', 'instrument lock present: %s', lockFile);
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
