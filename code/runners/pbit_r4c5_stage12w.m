% pbit_r4c5_stage12w.m -- Stage 12 of the R4C5 campaign (spec table
% smtj_r4c5_stage12_spec_table.md): multi-level write-verify (MLW). Stage 11
% showed a graded, deterministic partial SET from the reset state (r1 / R0 a
% smooth function of the SET bias). Every write restores the reference state
% (standard SET, fast RESET, read hold as in stage 11); then the kit PREPARE
% phase steps a ladder of partial-SET holds (lad.hold_s each, lad.step apart,
% 0 V and a read at -10 mV after each) until the read is in the target band of
% the write; a read hold then follows the written level (retention). The bands
% are interleaved in blocks (every block writes every band once, in a seeded
% order from the run tag). No kit change (check / hold / prepare phases).
% A prepare that ends 'overshoot' (read below the band) or 'not_ready' (ladder
% used up) ends the kit run; the runner then starts a new kit run (a sub run)
% with the remaining writes, up to cfg.max_sub sub runs and cfg.tag_s seconds
% per run tag. A sequence of run tags (default 12a, 12a2), each after a
% calibration run as in stages 7 to 11.
% Segments of a write (the std / rst / read holds are followed by a check =
% contact check and a read at -10 mV):
%   std     std.n x [hold +std.V for std.s]        (standard SET, R_std)
%   rst     rst.n x [hold -rst.V for rst.s]        (fast RESET)
%   rhold0  read hold -0.01 V for rhold0_s, check  (R0, start of the ladder)
%   prep    prepare: holds at the ladder of band b until the read is in
%           bands(b, :) (R_v = the last read)
%   rhold1  read hold -0.01 V for rhold1_s, check  (R_fin, retention)
% After the last write: read hold -0.01 V for final_s, check (long retention).
% Offline (S12W_ANALYZE per run tag over its sub runs, S12W_POOL over the
% tags): success per band, steps, V_last, level spread, retention drift, level
% separation, trends. Stops inside each kit run: short < 8 Ohm on 3 samples,
% open > 1 MOhm for 5 s, 50 compliance hits in a row, |I| > 135 mA; a kit stop,
% an error or an R_cal out of range ends the sequence. Exploration mode (user
% 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c12wMode     'sim' (default): PbitSimDevice stand-in; 'real': the 4200A
%   c12wRuns     cell of distinct run tags, '12' + 1 to 4 of a-z / 0-9
%                (default {'12a', '12a2'}); the band order comes from the tag
%   c12wCfg      run settings (default local_cfg())
%   c12wCal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%                on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c12wSimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c12wSimSet   sim only: struct V / hz, SET threshold [V] and SET rate [Hz] of
%                the stand-in (default 0.90 V, 0.4 Hz)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's12w'));
if ~exist('c12wMode', 'var'); c12wMode = 'sim'; end
if ~exist('c12wRuns', 'var'); c12wRuns = {'12a', '12a2'}; end
if ~exist('c12wCfg', 'var'); c12wCfg = local_cfg(); end
if ~exist('c12wCal', 'var'); c12wCal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c12wSimRlow', 'var'); c12wSimRlow = 36; end
if ~exist('c12wSimSet', 'var'); c12wSimSet = struct('V', 0.90, 'hz', 0.4); end
assert(any(strcmp(c12wMode, {'sim', 'real'})), 'pbit_r4c5_stage12w:Mode', 'c12wMode must be ''sim'' or ''real''.');
assert(iscellstr(c12wRuns) && ~isempty(c12wRuns) && all(~cellfun(@isempty, regexp(c12wRuns, '^12[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c12wRuns)) == numel(c12wRuns), 'pbit_r4c5_stage12w:Runs', ...
       'c12wRuns is a cell of distinct tags ''12'' + 1 to 4 of a-z / 0-9.');
assert(isstruct(c12wSimSet) && all(isfield(c12wSimSet, {'V', 'hz'})) && c12wSimSet.V >= 0.4 && c12wSimSet.V <= 1.3 && ...
       c12wSimSet.hz > 0, 'pbit_r4c5_stage12w:SimSet', 'c12wSimSet: V 0.4 to 1.3 V, hz > 0.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c12wRuns);
calPlan = local_cal_plan(c12wCal);
q12 = c12wCfg;
for r = 1:nRun                              % every full plan is built (and checked) before any bias
    local_plan(c12wRuns{r}, q12, []);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE12W mode %s, runs %s, start %s\n', c12wMode, strjoin(c12wRuns, ' '), char(datetime('now')));
if c12wCal.on
    fprintf(['STAGE12W calibration before every run tag: check + %d x [hold %+.2f V %g s, check]; R_cal = median of ' ...
             'the last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c12wCal.n, c12wCal.V, c12wCal.s, ...
            c12wCal.kmin * c12wCal.ref, c12wCal.kmax * c12wCal.ref, local_kit_est(calPlan.phases));
end
fprintf(['STAGE12W write: standard SET %d x [%+.2f V %g s]; fast RESET %d x [%+.2f V %g s]; read hold -0.01 V %g s ' ...
         '(R0); prepare ladder of %g s holds %.3f V apart, a read after each, until the read is in the band (R_v); ' ...
         'read hold -0.01 V %g s (R_fin); after the last write a read hold of %g s\n'], q12.std.n, q12.std.V, ...
        q12.std.s, q12.rst.n, -q12.rst.V, q12.rst.s, q12.rhold0_s, q12.lad.hold_s, q12.lad.step, q12.rhold1_s, ...
        q12.final_s);
for b = 1:size(q12.bands, 1)
    lad = local_ladder(q12, b);
    fprintf('STAGE12W band %d: [%.2f, %.2f] Ohm, Vc %.3f V, ladder %.3f..%.3f V (%d steps)\n', b, q12.bands(b, 1), ...
            q12.bands(b, 2), q12.Vc(b), lad(1), lad(end), numel(lad));
end
for r = 1:nRun
    [pl, Mr] = local_plan(c12wRuns{r}, q12, []);
    fprintf('STAGE12W plan %s: seed %d, %d writes, %d phases, ceiling %.2f V, budget %d s, kit estimate %.0f s\n', ...
            c12wRuns{r}, Mr.seed, numel(Mr.bseq), numel(pl.phases), pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
    fprintf('STAGE12W plan %s band order: %s\n', c12wRuns{r}, sprintf('%d ', Mr.bseq));
end
fprintf(['STAGE12W sub runs: a prepare that ends overshoot / not_ready ends the kit run; the next sub run starts ' ...
         'with the next write (at most %d sub runs and %d s per run tag)\n'], q12.max_sub, q12.tag_s);
fprintf('STAGE12W kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE12W analysis: %s | %s\n', which('s12w_analyze'), which('s12w_pool'));
outBase = fullfile(S, 'hw', 's12w_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
As = {};
stopAll = false;
for r = 1:nRun
    tag = c12wRuns{r};
    % Simulator stand-in (sim only): the stage 7 to 11 model (two levels, stochastic SET).
    bip = struct('polarity', -1, 'R_low_Ohm', c12wSimRlow, 'ratio', 1.6, 'V50_V', 1.00, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c12wSimSet.V, 'set_rate', 0.1, 'set_state_hz', c12wSimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 300 + r);
    k12 = NaN;
    tTag = tic;
    if c12wCal.on
        [calR(r), cOut] = local_cal_run(calPlan, c12wCal, c12wMode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE12W calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c12wCal.kmin * c12wCal.ref && calR(r) <= c12wCal.kmax * c12wCal.ref)
            fprintf('STAGE12W calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c12wCal.kmin * c12wCal.ref, c12wCal.kmax * c12wCal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k12 = calR(r) / c12wCal.ref;
    end
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k12); %#ok<SAGROW>
    [~, Mf] = local_plan(tag, q12, []);
    todo = 1:numel(Mf.bseq);
    Ms = {};
    nSub = 0;
    while ~isempty(todo)
        left = q12.tag_s - toc(tTag);
        if nSub >= q12.max_sub || left < 180
            fprintf('STAGE12W %s: %d writes not run (%d sub runs, %.0f s left of the tag time)\n', tag, numel(todo), ...
                    nSub, left);
            summ{end + 1} = sprintf('NOTE %s: %d writes not run (%d sub runs, %.0f s left)', tag, numel(todo), ...
                                    nSub, left); %#ok<SAGROW>
            break;
        end
        nSub = nSub + 1;
        [plan, M] = local_plan(tag, q12, todo);
        plan.budget_s = round(min(q12.budget_s, left - 60));
        sub = sprintf('%s_%d', tag, nSub);
        M.k = k12;
        M.sub = nSub;
        fprintf('\nSTAGE12W run %s start %s: writes %d..%d (%d), %d phases, kit estimate %.0f s, budget %d s\n', ...
                sub, char(datetime('now')), todo(1), todo(end), numel(todo), numel(plan.phases), ...
                local_kit_est(plan.phases), plan.budget_s);
        if strcmp(c12wMode, 'real')
            assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage12w:Locked', 'instrument lock present: %s', lockFile);
            out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
        else
            bip.seed = 300 + 10 * r + nSub;
            out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
        end
        fprintf('RESULT %s status=%s\n', sub, out.status);
        fprintf('RESULT %s reason=%s\n', sub, out.reason);
        fprintf('RESULT %s run_dir=%s\n', sub, out.run_dir);
        fprintf('RESULT %s dataset_dir=%s\n', sub, out.dataset_dir);
        lastW = NaN;
        lastType = '';
        lastOut = '';
        if ~isempty(out.phases)
            ip = out.phases(end).index;
            lastType = char(out.phases(end).type);
            lastOut = char(out.phases(end).outcome);
            if ip >= 1 && ip <= numel(M.roles); lastW = M.wr(ip); end
            fprintf('RESULT %s last phase %d of %d (%s, role %s, write %d): %s\n', sub, ip, numel(plan.phases), ...
                    lastType, M.roles{min(max(ip, 1), numel(M.roles))}, lastW, lastOut);
        end
        M.mode = c12wMode;
        M.run_dir = out.run_dir;
        M.dataset_dir = out.dataset_dir;
        M.status = out.status;
        M.reason = out.reason;
        M.R_cal = calR(r);
        M.ph_out = out.phases;
        try
            fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c12wMode, sub, stamp)), 'w');
            fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
            fclose(fid);
        catch ex
            fprintf('META %s failed: %s\n', sub, ex.message);
        end
        if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
            Ms{end + 1} = M; %#ok<SAGROW>
        end
        if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
            fprintf('STAGE12W %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', sub, ...
                    out.status, out.reason);
            summ{end + 1} = sprintf('STOP %s: status %s, %s', sub, out.status, out.reason); %#ok<SAGROW>
            stopAll = true;
            break;
        end
        if strcmp(out.reason, goal)
            todo = [];
        elseif strcmp(lastType, 'prepare') && any(strcmp(lastOut, {'overshoot', 'not_ready'})) && isfinite(lastW)
            todo = todo(todo > lastW);
            fprintf('STAGE12W %s: write %d ended %s; %d writes left\n', sub, lastW, lastOut, numel(todo));
        else
            fprintf('STAGE12W %s: not every goal reached (%s); the run tag ends.\n', sub, out.reason);
            summ{end + 1} = sprintf('NOTE %s: %s', sub, out.reason); %#ok<SAGROW>
            break;
        end
    end
    summ{end + 1} = sprintf('RUNS %s: %d sub runs', tag, nSub); %#ok<SAGROW>
    if ~isempty(Ms)
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c12wMode, tag, stamp));
        try
            A = s12w_analyze(Ms, oDir);
            for j = 1:numel(A.lines)
                fprintf('A12W %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(Ms{end}.dataset_dir) && isfolder(Ms{end}.dataset_dir)
                copyfile(A.png, Ms{end}.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A12W %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if stopAll; break; end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c12wMode, stamp));
    try
        P = s12w_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P12W failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE12W end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

function c = local_cfg()
% Default settings (spec table section 3). bands: target read bands [Ohm],
% one row per band; Vc: bias [V] where one stage 11 pulse from the reset state
% lands at the band centre (the ladder of band b covers Vc(b) - lad.below to
% Vc(b) + lad.above, lad.step apart, capped to 0.50..1.30 V).
c.std = struct('V', 1.30, 'n', 1, 's', 2);
c.rst = struct('V', 1.30, 'n', 3, 's', 2);
c.rhold0_s = 10;
c.rhold1_s = 20;
c.final_s = 120;
c.bands = [44.75 47.25; 49.75 52.25; 54.75 57.25; 59.75 62.25];
c.Vc = [1.22 1.14 1.06 0.99];
c.lad = struct('step', 0.010, 'below', 0.08, 'above', 0.06, 'hold_s', 2, 'settle_s', 0.5);
c.n_rep = 6;
c.budget_s = 3240;
c.tag_s = 3300;
c.max_sub = 12;
end

function local_cfgchk(c)
% Shape of c12wCfg (the bias limits are checked on the plan by local_chk12w).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
cnt = @(x) num(x) && x == round(x) && x >= 1 && x <= 6;
assert(isstruct(c) && all(isfield(c, {'std', 'rst', 'rhold0_s', 'rhold1_s', 'final_s', 'bands', 'Vc', 'lad', ...
       'n_rep', 'budget_s', 'tag_s', 'max_sub'})), 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg needs std / rst / rhold0_s / rhold1_s / final_s / bands / Vc / lad / n_rep / budget_s / tag_s / max_sub.');
a = c.std;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n) && num(a.s), ...
       'pbit_r4c5_stage12w:BadCfg', 'c12wCfg.std: V > 0, n 1 to 6, s.');
a = c.rst;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V > 0 && cnt(a.n) && num(a.s), ...
       'pbit_r4c5_stage12w:BadCfg', 'c12wCfg.rst: V > 0 (applied as -V), n 1 to 6, s.');
B = c.bands;
assert(isnumeric(B) && isreal(B) && size(B, 2) == 2 && size(B, 1) >= 1 && size(B, 1) <= 6 && all(isfinite(B(:))) && ...
       all(B(:, 1) >= 20) && all(B(:, 2) <= 200) && all(B(:, 2) - B(:, 1) >= 0.5), 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg.bands: 1 to 6 rows [lo hi], 20 <= lo, hi <= 200 Ohm, hi - lo >= 0.5 Ohm.');
assert(isnumeric(c.Vc) && isreal(c.Vc) && numel(c.Vc) == size(B, 1) && all(isfinite(c.Vc)) && all(c.Vc >= 0.5) && ...
       all(c.Vc <= 1.3), 'pbit_r4c5_stage12w:BadCfg', 'c12wCfg.Vc: one bias per band, 0.50 to 1.30 V.');
a = c.lad;
assert(isstruct(a) && all(isfield(a, {'step', 'below', 'above', 'hold_s', 'settle_s'})) && num(a.step) && ...
       a.step >= 0.005 && a.step <= 0.05 && num(a.below) && a.below >= 0 && a.below <= 0.3 && num(a.above) && ...
       a.above >= 0 && a.above <= 0.3 && num(a.hold_s) && num(a.settle_s) && a.settle_s >= 0 && ...
       a.settle_s < a.hold_s, 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg.lad: step 0.005 to 0.05 V, below / above 0 to 0.3 V, 0 <= settle_s < hold_s.');
assert(num(c.n_rep) && c.n_rep == round(c.n_rep) && c.n_rep >= 1 && c.n_rep <= 20, 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg.n_rep: 1 to 20.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg.budget_s: 60 to 3240 s.');
assert(num(c.tag_s) && c.tag_s >= 300 && c.tag_s <= 3600, 'pbit_r4c5_stage12w:BadCfg', 'c12wCfg.tag_s: 300 to 3600 s.');
assert(num(c.max_sub) && c.max_sub == round(c.max_sub) && c.max_sub >= 1 && c.max_sub <= 30, ...
       'pbit_r4c5_stage12w:BadCfg', 'c12wCfg.max_sub: 1 to 30.');
assert(num(c.rhold0_s) && num(c.rhold1_s) && num(c.final_s), 'pbit_r4c5_stage12w:BadCfg', ...
       'c12wCfg.rhold0_s / rhold1_s / final_s: numbers.');
end

function lad = local_ladder(c, b)
% Ladder of band b: Vc(b) - below .. Vc(b) + above, step apart, inside 0.50..1.30 V.
n1 = round(c.lad.below / c.lad.step);
n2 = round(c.lad.above / c.lad.step);
lad = round(c.Vc(b) + (-n1:n2) * c.lad.step, 3);
lad = lad(lad >= 0.50 - 1e-9 & lad <= 1.30 + 1e-9);
assert(~isempty(lad), 'pbit_r4c5_stage12w:Ladder', 'band %d: empty ladder inside 0.50..1.30 V.', b);
end

function [bseq, blk, seed] = local_order(tag, c)
% Bands in write order: n_rep blocks, each with every band once, in a random
% order from a seed derived from the tag.
seed = 1200 + sum(double(tag));
s = RandStream('mt19937ar', 'Seed', seed);
nB = size(c.bands, 1);
bseq = zeros(1, 0);
blk = zeros(1, 0);
for k = 1:c.n_rep
    bseq = [bseq, randperm(s, nB)]; %#ok<AGROW>
    blk = [blk, k * ones(1, nB)]; %#ok<AGROW>
end
end

function [plan, M] = local_plan(tag, c, todo)
% The phases of one kit run over the writes todo (all writes when empty) and M:
% kind, seed, bseq / wblk (band and block per write of the full tag), todo, and
% role / block / write / x1 / x2 per phase. x1: bias of the hold (NaN for
% checks; the band for prepare); x2: index of the hold within its role and
% write (NaN for checks).
local_cfgchk(c);
[bseq, blkW, seed] = local_order(tag, c);
if isempty(todo); todo = 1:numel(bseq); end
assert(all(todo >= 1 & todo <= numel(bseq) & todo == round(todo)) && all(diff(todo) > 0), ...
       'pbit_r4c5_stage12w:Todo', 'todo: increasing write indices of the tag.');
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'W', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for w = todo
    b = blkW(w);
    for j = 1:c.std.n                       % standard SET
        L = local_add(L, local_hold(c.std.V, c.std.s), 'std', b, w, round(c.std.V, 3), j);
        L = local_add(L, chk, 'check', b, w, NaN, NaN);
    end
    for j = 1:c.rst.n                       % fast RESET
        L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rst', b, w, round(-c.rst.V, 3), j);
        L = local_add(L, chk, 'check', b, w, NaN, NaN);
    end
    L = local_add(L, local_hold(-0.01, c.rhold0_s), 'rhold0', b, w, -0.01, 1);
    L = local_add(L, chk, 'check', b, w, NaN, NaN);
    bb = bseq(w);
    pr = struct('type', 'prepare', 'biases_V', local_ladder(c, bb), 'r_lo_Ohm', c.bands(bb, 1), ...
                'r_hi_Ohm', c.bands(bb, 2), 'hold_s', c.lad.hold_s, 'settle_s', c.lad.settle_s);
    L = local_add(L, pr, 'prep', b, w, bb, 1);
    L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', b, w, -0.01, 1);
    L = local_add(L, chk, 'check', b, w, NaN, NaN);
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
M = struct('tag', tag, 'kind', 'mlw', 'k', NaN, 'seed', seed);
M.bseq = bseq;
M.wblk = blkW;
M.todo = todo;
M.roles = L.R;
M.blk = L.B;
M.wr = L.W;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk12w(plan, M);
end

function L = local_add(L, ph, role, b, w, x1, x2)
% Appends one phase with its role, block, write and values.
L.P{end + 1} = ph;
L.R{end + 1} = role;
L.B(end + 1) = b;
L.W(end + 1) = w;
L.X1(end + 1) = x1;
L.X2(end + 1) = x2;
end

function h = local_hold(V, d)
h = struct('type', 'hold', 'V_V', round(V, 3), 'duration_s', d);
end

function local_chk12w(plan, M)
% Limits of the stage 12 table: check / hold / prepare phases only; |V| <= 1.30
% V; a hold is a read hold (-0.01 V, 2 to 180 s) or a bias hold (0.50 <= |V| <=
% 1.30 V, 2 to 20 s); a prepare steps positive biases 0.50 to 1.30 V with holds
% of 2 to 20 s and a band inside 20..200 Ohm; kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage12w:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 180, 'pbit_r4c5_stage12w:Hold', [w 'read hold 2 to 180 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage12w:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'prepare'
            assert(all(p.biases_V >= 0.50 - 1e-9) && all(p.biases_V <= 1.30 + 1e-9) && p.hold_s >= 2 && ...
                   p.hold_s <= 20 && p.r_lo_Ohm >= 20 && p.r_hi_Ohm <= 200 && p.r_hi_Ohm > p.r_lo_Ohm, ...
                   'pbit_r4c5_stage12w:Prepare', [w 'prepare: biases +0.50 to +1.30 V, holds 2 to 20 s, band 20..200 Ohm.']);
        case 'check'
        otherwise
            error('pbit_r4c5_stage12w:Type', '%sphase type %s is not used in stage 12.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage12w:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 11).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage12w:BadCal', 'c12wCal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage12w:BadCal', 'c12wCal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage12w:BadCal', 'c12wCal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage12w:BadCal', ...
       'c12wCal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage12w:BadCal', 'c12wCal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage12w:BadCal', 'c12wCal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage12w:BadCal', 'c12wCal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE12W calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage12w:Locked', 'instrument lock present: %s', lockFile);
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
