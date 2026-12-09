% pbit_r4c5_stage5.m -- Stage 5 of the R4C5 p-bit campaign (spec table
% smtj_r4c5_stage5_spec_table.md): write-verify. A sequence of custom plans
% (default 5a / 5b / 5a2) run with RUN_PBIT_PLAN (compliance 105 mA, reads and
% contact at -10 mV). Before each plan a calibration run (check, then c5Cal.n x
% [hold +c5Cal.V for c5Cal.s, check]) gives R_cal, the median of the reads after
% its last three holds; the bands of that plan (lo, hi and the recovery hi) are
% the template bands x R_cal / c5Cal.ref (the device drifts: the late 4c A2 SET
% level was about 60 Ohm, the templates were made for 36.5 Ohm). An R_cal
% outside [kmin, kmax] x ref ends the sequence. Each plan: check; recovery
% prepare (band [1, rec.hi], acts only above rec.hi); n_per blocks x [SET-verify
% prepare (band [1, hi], positive biases), fix prepare (band [lo, 1e5], negative
% biases), second SET-verify prepare (band [1, hi]), RESET attempt -|V| att_s,
% check], each block a random order of the plan's v_list. A prepare acts only
% when the read is outside its band, so every attempt starts from a read in
% [lo, hi] (or as close as the bias lists got). No pre-RESET (the 4c ratchet
% driver).
% Questions: with the start state held in a band, is P(|V|) stationary (no
% ratchet) and reproducible (5a2 vs 5a)? Does the band move the curve (5b vs 5a:
% programmable by preconditioning)? How many verify steps does a cycle need,
% and does that drift? How does the read after a switched attempt grow with |V|?
% Stops inside each plan (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for
% 5 s, 50 compliance hits in a row, |I| > 135 mA; the budget ends it early; a
% prepare that misses its band after its last bias (not_ready) ends that run
% (data; the next run starts with its own recovery prepare). A kit stop, an
% error or a not_ready recovery prepare ends the sequence. Exploration mode
% (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c5Mode    'sim' (default): PbitSimDevice stand-in, temporary folders; 'real':
%             the 4200A, only after the spec table
%   c5Seq     struct array name / lo / hi / set_V / fix_V / set2_V / set_s /
%             fix_s / att_s / v_list (default: local_seq); with the calibration
%             on, lo / hi are templates for R_cal = c5Cal.ref
%   c5Rec     recovery prepare: struct V (biases), hi (band [1, hi], a template
%             like lo / hi), s (hold); default V [1.20 1.20 1.25 1.25 1.30
%             1.30], hi 45, s 5
%   c5Cal     calibration: struct on / V / n / s / ref / kmin / kmax; default
%             on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 2.50
%   c5VList   optional: one RESET attempt |V| list [V] for every run (replaces
%             the v_list of c5Seq)
%   c5NPer    attempts per level (default 6)
%   c5RefB    optional run folder of pv_b (5a is compared with it)
%   c5RefA1   optional run folder of 4c A1 (5a is compared with it)
%   c5SimRlow sim only: R_low of the stand-in per run [Ohm] (default [36 46 36])
%   c5SimV50  sim only: V50 of the stand-in per run [V] (default [1.00 0.95 1.00])
%   c5Path    sim only: a folder put first on the path (draft kit files)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('c5Mode', 'var'); c5Mode = 'sim'; end
if ~exist('c5Seq', 'var'); c5Seq = local_seq(); end
if ~exist('c5Rec', 'var'); c5Rec = struct('V', [1.20 1.20 1.25 1.25 1.30 1.30], 'hi', 45, 's', 5); end
if ~exist('c5Cal', 'var'); c5Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 2.50); end
if exist('c5VList', 'var') && ~isempty(c5VList)
    [c5Seq.v_list] = deal(c5VList);
end
if ~exist('c5NPer', 'var'); c5NPer = 6; end
if ~exist('c5RefB', 'var'); c5RefB = ''; end
if ~exist('c5RefA1', 'var'); c5RefA1 = ''; end
if ~exist('c5SimRlow', 'var'); c5SimRlow = [36 46 36]; end
if ~exist('c5SimV50', 'var'); c5SimV50 = [1.00 0.95 1.00]; end
if ~exist('c5Path', 'var'); c5Path = ''; end
assert(any(strcmp(c5Mode, {'sim', 'real'})), 'pbit_r4c5_stage5:Mode', 'c5Mode must be ''sim'' or ''real''.');
need = {'name', 'lo', 'hi', 'set_V', 'fix_V', 'set2_V', 'set_s', 'fix_s', 'att_s', 'v_list'};
assert(isstruct(c5Seq) && ~isempty(c5Seq) && all(isfield(c5Seq, need)), 'pbit_r4c5_stage5:Seq', ...
       'c5Seq is a struct array with %s.', strjoin(need, ' / '));
assert(isempty(c5Path) || (strcmp(c5Mode, 'sim') && isfolder(c5Path)), 'pbit_r4c5_stage5:Path', ...
       'c5Path is an existing folder and only allowed in sim mode.');
assert(isempty(c5RefB) || isfolder(c5RefB), 'pbit_r4c5_stage5:Ref', 'c5RefB must be a folder.');
assert(isempty(c5RefA1) || isfolder(c5RefA1), 'pbit_r4c5_stage5:Ref', 'c5RefA1 must be a folder.');
if ~isempty(c5Path); addpath(c5Path, '-begin'); end
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c5Seq);
if isscalar(c5SimRlow); c5SimRlow = repmat(c5SimRlow, 1, nRun); end
if isscalar(c5SimV50); c5SimV50 = repmat(c5SimV50, 1, nRun); end
calPlan = local_cal_plan(c5Cal);            % checked even when the calibration is off
if c5Cal.on; kTry = [c5Cal.kmin, c5Cal.kmax]; tpl = ' (template)'; else; kTry = 1; tpl = ''; end
plans = cell(1, nRun);
roles = cell(1, nRun);
cycs = cell(1, nRun);
for r = 1:nRun                              % every plan is built (and checked) before any bias, at both scale ends
    for kk = kTry
        [qS, recS] = local_scale(c5Seq(r), c5Rec, kk);
        [plans{r}, roles{r}, cycs{r}] = local_plan(qS, recS, c5Seq(r).v_list, c5NPer, 60 + r);
    end
end
fprintf('STAGE5 mode %s, %d runs, %d per level, start %s\n', c5Mode, nRun, c5NPer, char(datetime('now')));
if c5Cal.on
    fprintf(['STAGE5 calibration before every plan: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; bands = template x R_cal / %g Ohm; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], ...
            c5Cal.n, c5Cal.V, c5Cal.s, c5Cal.ref, c5Cal.kmin * c5Cal.ref, c5Cal.kmax * c5Cal.ref, ...
            local_kit_est(calPlan.phases));
else
    fprintf('STAGE5 calibration off: the bands are used as given\n');
end
fprintf('STAGE5 recovery prepare: band [1, %g] Ohm%s, biases %s V, %g s each\n', c5Rec.hi, tpl, mat2str(c5Rec.V), c5Rec.s);
for r = 1:nRun
    q = c5Seq(r);
    fprintf(['STAGE5 plan %s: band [%g, %g] Ohm%s, |V| %s, SET-verify %s V (%g s), fix %s V (%g s), ' ...
             'SET-verify 2 %s V, attempt %g s; ceiling %.2f V, budget %d s, kit estimate %.0f s, %d phases\n'], ...
            q.name, q.lo, q.hi, tpl, mat2str(round(q.v_list, 3)), mat2str(q.set_V), q.set_s, mat2str(q.fix_V), ...
            q.fix_s, mat2str(q.set2_V), q.att_s, plans{r}.ceiling_V, plans{r}.budget_s, ...
            local_kit_est(plans{r}.phases), numel(plans{r}.phases));
end
fprintf('STAGE5 kit: %s | %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'), which('pbit_write_report'));
refs = struct('B', [], 'A1', []);
try
    if ~isempty(c5RefB); refs.B = pbit_write_report(c5RefB, '', struct('kind', 'pv')); end
    if ~isempty(c5RefA1)
        refs.A1 = pbit_write_report(c5RefA1, '', struct('kind', 'pv', 'pv_attempts', 'after_set'));
    end
catch ex
    fprintf('REF failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
end
Ws = cell(1, nRun);
Vs = cell(1, nRun);
fDirs = cell(1, nRun);
summ = {};
seqU = c5Seq;                               % the bands each run used (scaled)
calR = NaN(1, nRun);
for r = 1:nRun
    tag = c5Seq(r).name;
    % Simulator stand-in (sim only): the stage 4c model with R_low / V50 of this run.
    bip = struct('polarity', -1, 'R_low_Ohm', c5SimRlow(r), 'ratio', 1.6, 'V50_V', c5SimV50(r), 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 80 + r);
    k5 = 1;
    if c5Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c5Cal, c5Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE5 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c5Cal.kmin * c5Cal.ref && calR(r) <= c5Cal.kmax * c5Cal.ref)
            fprintf('STAGE5 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c5Cal.kmin * c5Cal.ref, c5Cal.kmax * c5Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k5 = calR(r) / c5Cal.ref;
    end
    [q, recR] = local_scale(c5Seq(r), c5Rec, k5);
    [plans{r}, roles{r}, cycs{r}] = local_plan(q, recR, q.v_list, c5NPer, 60 + r);
    seqU(r) = q;
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f, band [%g, %g] Ohm, recovery band [1, %g] Ohm', ...
                            tag, calR(r), k5, q.lo, q.hi, recR.hi); %#ok<SAGROW>
    fprintf(['\nSTAGE5 run %s start %s: scale %.3f, band [%g, %g] Ohm, recovery band [1, %g] Ohm, |V| %s, ' ...
             'kit estimate %.0f s\n'], tag, char(datetime('now')), k5, q.lo, q.hi, recR.hi, ...
            mat2str(round(q.v_list, 3)), local_kit_est(plans{r}.phases));
    if strcmp(c5Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage5:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plans{r}, 0.105);
    else
        fprintf('STAGE5 sim stand-in: %s\n', jsonencode(bip));
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plans{r}, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    lastOc = '';
    lastRole = '';
    if ~isempty(out.phases)
        lastOc = out.phases(end).outcome;
        lastRole = roles{r}{min(out.phases(end).index, numel(roles{r}))};
        fprintf('RESULT %s last phase %d (%s, role %s): %s\n', tag, out.phases(end).index, ...
                out.phases(end).type, lastRole, lastOc);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = out.dataset_dir;
        if isempty(oDir)                                       % never into data/raw
            oDir = fullfile(S, 'hw', sprintf('c5_%s_%s_%s', c5Mode, tag, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
        end
        try
            fDirs{r} = local_filter(out.run_dir, fullfile(S, 'hw', 'c5_filt'), [c5Mode '_' tag]);
            ttl = sprintf('018S R4C5 stage 5 %s: band [%g, %g] Ohm, write-verify (%s; prepare holds left out)', ...
                          tag, q.lo, q.hi, c5Mode);
            wo = struct('kind', 'pv', 'title', ttl, 'pv_attempts', 'neg');
            if r > 1 && ~isempty(Ws{1}); wo.pv_ref = Ws{1}; end
            W = pbit_write_report(fDirs{r}, oDir, wo);
            Ws{r} = W;
            for j = 1:numel(W.lines)
                fprintf('WR %s %s\n', tag, W.lines{j});
            end
        catch ex
            fprintf('WR %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
        fprintf('RESULT %s report_dir=%s\n', tag, oDir);
        try
            Vs{r} = local_verify(out.run_dir, roles{r}, cycs{r}, q);
            for j = 1:numel(Vs{r}.lines)
                fprintf('V5 %s %s\n', tag, Vs{r}.lines{j});
            end
            for j = 1:numel(Vs{r}.trace)
                fprintf('T5 %s %s\n', tag, Vs{r}.trace{j});
            end
            summ = [summ, strcat({[tag ' ']}, Vs{r}.lines(startsWith(Vs{r}.lines, {'verify', 'start state'})))]; %#ok<AGROW>
        catch ex
            fprintf('V5 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
        if ~isempty(Ws{r})
            try
                L = local_explore(Ws{r}, q);
                for j = 1:numel(L)
                    fprintf('C5 %s %s\n', tag, L{j});
                end
                summ = [summ, strcat({[tag ' ']}, L(startsWith(L, {'curve', 'in-band curve', 'halves'})))]; %#ok<AGROW>
            catch ex
                fprintf('C5 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
            end
            try
                summ = [summ, local_cmp_lines(tag, r, Ws, fDirs, refs, c5Seq)]; %#ok<AGROW>
            catch ex
                fprintf('CMP %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
            end
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE5 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif strcmp(lastRole, 'rec') && ~strcmp(lastOc, 'ready')
        fprintf('STAGE5 %s: the recovery prepare ended %s; the sequence ends.\n', tag, lastOc);
        summ{end + 1} = sprintf('STOP %s: recovery prepare %s (%s)', tag, lastOc, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s (last role %s: %s)', tag, out.reason, ...
                                lastRole, lastOc); %#ok<SAGROW>
    end
end
summ = [summ, local_final(Ws, Vs, seqU)];
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE5 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function q = local_seq()
% Default sequence (template bands for R_cal 36.5 Ohm): 5a band [34, 40] Ohm,
% 5b band [42, 50] Ohm, 5a2 = 5a. |V| 0.86..1.22 V for 5a / 5a2 and 0.90..1.26 V
% for 5b (a higher start state needs a larger |V| to reach x1.15), 10 levels.
q = struct('name', {'5a', '5b', '5a2'}, 'lo', {34, 42, 34}, 'hi', {40, 50, 40}, ...
           'set_V', {[1.15 1.20 1.25 1.30], [1.00 1.10 1.20 1.30], [1.15 1.20 1.25 1.30]}, ...
           'fix_V', {[-1.00 -1.15 -1.30], [-0.95 -1.05 -1.15], [-1.00 -1.15 -1.30]}, ...
           'set2_V', {[1.20 1.30], [1.00 1.10], [1.20 1.30]}, ...
           'set_s', {3, 3, 3}, 'fix_s', {2, 2, 2}, 'att_s', {2, 2, 2}, ...
           'v_list', {0.86:0.04:1.22, 0.90:0.04:1.26, 0.86:0.04:1.22});
end

function [q, rec] = local_scale(q, rec, k)
% The bands times k (= R_cal / ref), rounded to 0.1 Ohm; the bias lists stay.
q.lo = round(q.lo * k, 1);
q.hi = round(q.hi * k, 1);
rec.hi = round(rec.hi * k, 1);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check]. Same
% stop settings as the write-verify plans.
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage5:BadCal', 'c5Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage5:BadCal', 'c5Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage5:BadCal', 'c5Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage5:BadCal', ...
       'c5Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage5:BadCal', 'c5Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage5:BadCal', 'c5Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage5:BadCal', 'c5Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE5 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage5:Locked', 'instrument lock present: %s', lockFile);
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

function [plan, roles, cyc] = local_plan(q, rec, vl, np, seed)
% The phases of one write-verify plan with their roles and cycle numbers.
local_chk(q, rec, vl, np);
chk = struct('type', 'check');
pSet = struct('type', 'prepare', 'biases_V', round(q.set_V, 3), 'r_lo_Ohm', 1, 'r_hi_Ohm', q.hi, ...
              'hold_s', q.set_s, 'settle_s', 0.5);
pFix = struct('type', 'prepare', 'biases_V', round(q.fix_V, 3), 'r_lo_Ohm', q.lo, 'r_hi_Ohm', 1e5, ...
              'hold_s', q.fix_s, 'settle_s', 0.5);
pSet2 = pSet;
pSet2.biases_V = round(q.set2_V, 3);
pRec = struct('type', 'prepare', 'biases_V', round(rec.V, 3), 'r_lo_Ohm', 1, 'r_hi_Ohm', rec.hi, ...
              'hold_s', rec.s, 'settle_s', 0.5);
ph = {chk, pRec};
roles = {'check', 'rec'};
cyc = [0 0];
v = local_blocks(-round(vl, 3), np, seed);
for c = 1:numel(v)
    ph = [ph, {pSet, pFix, pSet2, struct('type', 'hold', 'V_V', v(c), 'duration_s', q.att_s), chk}]; %#ok<AGROW>
    roles = [roles, {'set', 'fix', 'set2', 'att', 'check'}]; %#ok<AGROW>
    cyc = [cyc, c * ones(1, 5)]; %#ok<AGROW>
end
plan = struct('ceiling_V', round(max(abs([q.set_V, q.fix_V, q.set2_V, rec.V, vl])), 3), 'label', 'write', ...
              'stop_after_hits', 50, 'short_ohm', 8, 'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = ph;
plan.budget_s = 2700;
est = local_kit_est(ph);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage5:TooLong', 'Plan %s: kit estimate %.0f s is above 3240 s.', q.name, est);
end

function local_chk(q, rec, vl, np)
% Limits of the stage 5 table: every |V| <= 1.30 V, SET biases positive, fix
% biases negative, holds 2 to 10 s, 10 <= lo < hi <= 200 Ohm.
w = sprintf('Plan %s: ', q.name);
inr = @(x, a, b) isnumeric(x) && isreal(x) && ~isempty(x) && all(isfinite(x(:))) && all(x(:) >= a - 1e-12) ...
                 && all(x(:) <= b + 1e-12);
assert(inr(q.set_V, 0.60, 1.30) && inr(q.set2_V, 0.60, 1.30), 'pbit_r4c5_stage5:BadSet', ...
       [w 'SET-verify biases must be +0.60 to +1.30 V.']);
assert(inr(q.fix_V, -1.30, -0.50), 'pbit_r4c5_stage5:BadFix', [w 'fix biases must be -1.30 to -0.50 V.']);
assert(inr(rec.V, 0.60, 1.30) && inr(rec.hi, 20, 200) && isscalar(rec.hi) && inr(rec.s, 2, 10) && ...
       isscalar(rec.s), 'pbit_r4c5_stage5:BadRec', 'Recovery: V +0.60 to +1.30 V, hi 20 to 200 Ohm, s 2 to 10 s.');
assert(inr(vl, 0.30, 1.30) && numel(unique(round(vl, 3))) == numel(vl) && numel(vl) >= 3, ...
       'pbit_r4c5_stage5:BadVList', 'v_list: 3 or more distinct |V| from 0.30 to 1.30 V.');
assert(isscalar(np) && np == round(np) && np >= 3 && np <= 20, 'pbit_r4c5_stage5:BadNPer', 'n_per: 3 to 20.');
assert(isscalar(q.lo) && isscalar(q.hi) && inr(q.lo, 10, 200) && inr(q.hi, 10, 200) && q.lo < q.hi, ...
       'pbit_r4c5_stage5:BadBand', [w 'need 10 <= lo < hi <= 200 Ohm.']);
assert(isscalar(q.set_s) && isscalar(q.fix_s) && isscalar(q.att_s) && inr([q.set_s q.fix_s q.att_s], 2, 10), ...
       'pbit_r4c5_stage5:BadHold', [w 'holds must be 2 to 10 s.']);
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

function v = local_blocks(vals, nBlocks, seed)
% nBlocks blocks, each a random order of vals (fixed seed, global generator untouched).
rs = RandStream('mt19937ar', 'Seed', seed);
v = zeros(1, 0);
for b = 1:nBlocks
    v = [v, vals(randperm(rs, numel(vals)))]; %#ok<AGROW>
end
end

function fd = local_filter(runDir, base, tag)
% A copy of measurement_data.csv without the bias samples of the prepare
% phases (the reads stay), so that PBIT_WRITE_REPORT sees the attempts only and
% R_pre of an attempt is the read after the last verify step. data/raw is not
% touched.
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
drop = T.phase_type == "prepare" & T.sample_kind == "bias";
[~, nm] = fileparts(runDir);
fd = fullfile(base, [nm '_' tag]);
if ~exist(fd, 'dir'); mkdir(fd); end
writetable(T(~drop, :), fullfile(fd, 'measurement_data.csv'));
end

function V = local_verify(runDir, roles, cyc, q)
% Write-verify statistics from the full run (prepare holds included): verify
% steps per cycle, their read ratios per bias, the start state of the attempts,
% drift proxies, the recovery prepare, and one trace line per cycle.
Wa = pbit_write_report(runDir, '', struct('kind', 'holds'));
H = Wa.holds;
P = readtable(fullfile(runDir, 'pbit_holds.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
[ok, j] = ismember(H.hold_index, P.hold_index);
ph = NaN(height(H), 1);
ph(ok) = P.phase_index(j(ok));
role = repmat({''}, height(H), 1);
cy = zeros(height(H), 1);
for k = 1:height(H)
    if isfinite(ph(k)) && ph(k) >= 1 && ph(k) <= numel(roles)
        role{k} = roles{ph(k)};
        cy(k) = cyc(ph(k));
    end
end
isSet = ismember(role, {'set', 'set2'});
isFix = strcmp(role, 'fix');
isAtt = strcmp(role, 'att');
isRec = strcmp(role, 'rec');
nA = max([cy(isAtt); 0]);                  % cycles with an attempt
nC = max([cy; 0]);                          % also an unfinished last cycle (a run that ended inside it)
V = struct('lines', {{}}, 'trace', {{}}, 'nC', nA, 'nIn', 0, 'tp', NaN, 'pp', NaN, 'creep', false, ...
           'meanSet', NaN);
if any(isRec)
    k = find(isRec);
    V.lines{end + 1} = sprintf('recovery: %d hold(s) at %s V, read %.4g -> %.4g Ohm', numel(k), ...
                               mat2str(H.bias_V(k).'), H.R_pre_Ohm(k(1)), H.R_post_Ohm(k(end)));
else
    V.lines{end + 1} = 'recovery: no hold (read already in its band)';
end
if nA == 0
    V.lines{end + 1} = 'verify: no attempt ran';
    return;
end
nSet = accumarray(cy(isSet & cy > 0), 1, [nC 1]);
nFix = accumarray(cy(isFix & cy > 0), 1, [nC 1]);
vMax = zeros(nC, 1);
ia = NaN(nC, 1);
for k = 1:height(H)
    if cy(k) < 1; continue; end
    if isSet(k); vMax(cy(k)) = max(vMax(cy(k)), H.bias_V(k)); end
    if isAtt(k); ia(cy(k)) = k; end
end
dn = find(isfinite(ia));
x = abs(H.bias_V(ia(dn)));
rp = H.R_pre_Ohm(ia(dn));
ro = H.R_post_Ohm(ia(dn));
ra = H.ratio(ia(dn));
sw = ra > 1.15;
inb = rp >= q.lo & rp <= q.hi;
V.nC = numel(dn);
V.nIn = nnz(inb);
V.meanSet = mean(nSet(dn));
prev = dn(dn >= 2) - 1;
prev = prev(isfinite(ia(prev)));
swPrev = H.ratio(ia(prev)) > 1.15;
nxt = prev + 1;
V.lines{end + 1} = sprintf(['verify: %d cycles; SET-verify steps per cycle mean %.2f (max %d), cycles with a SET step ' ...
                            '%d/%d; fix steps %d in %d cycles; SET steps after a switched / stayed attempt: mean ' ...
                            '%.2f (n %d) / %.2f (n %d); largest SET bias per cycle: %s'], V.nC, V.meanSet, ...
                           max(nSet(dn)), nnz(nSet(dn) > 0), V.nC, sum(nFix(dn)), nnz(nFix(dn) > 0), ...
                           mean(nSet(nxt(swPrev))), nnz(swPrev), mean(nSet(nxt(~swPrev))), nnz(~swPrev), ...
                           local_counts(vMax(dn)));
V.lines{end + 1} = ['verify steps per bias (read ratio median [q1..q3], reached the band k/n): ' ...
                    local_eff(H, isSet, q.hi, 'le') '; fix: ' local_eff(H, isFix, q.lo, 'ge')];
if nC > nA
    V.lines{end + 1} = sprintf('unfinished cycle %d (the run ended before its attempt): SET steps %d, fix steps %d', ...
                               nC, nSet(nC), nFix(nC));
end
[V.tp, V.pp] = local_trend(rp);
V.creep = isfinite(V.pp) && V.pp <= 0.01 && abs(V.tp) >= 0.3;
V.lines{end + 1} = sprintf(['start state (read before every attempt): in band [%g, %g] %d/%d (below %d, above %d); ' ...
                            'median %.2f Ohm, cv %.3f, range %.2f..%.2f; trend %+.3f %%/cycle (p %.3g) -> creep %d'], ...
                           q.lo, q.hi, V.nIn, V.nC, nnz(rp < q.lo), nnz(rp > q.hi), local_desc(rp), V.tp, V.pp, ...
                           V.creep);
[rs1, ps1] = local_pearson(dn, nSet(dn));
[tb, pb] = local_trend(H.R_start_Ohm(ia(dn)));
[ts, ps] = local_trend(ro(sw));
V.lines{end + 1} = sprintf(['drift proxies: SET steps vs cycle r %.3f (p %.3g); attempt R at bias (start) median %.2f ' ...
                            'Ohm, trend %+.3f %%/cycle (p %.3g); read after the switched attempts median %.2f Ohm, ' ...
                            'trend %+.3f %%/switch (p %.3g, n %d)'], rs1, ps1, local_q(H.R_start_Ohm(ia(dn)), 50), ...
                           tb, pb, local_q(ro(sw), 50), ts, ps, nnz(sw));
for i = 1:numel(dn)
    c = dn(i);
    V.trace{end + 1} = sprintf('c%02d |V| %.3f read %.2f -> %.2f (x%.3f, sw %d, band %d) set %d (max %+.2f) fix %d', ...
                               c, x(i), rp(i), ro(i), ra(i), sw(i), inb(i), nSet(c), vMax(c), nFix(c));
end
end

function s = local_counts(v)
% "value: count" of the distinct values of v (2 decimals).
u = unique(round(v, 3)).';
parts = arrayfun(@(a) sprintf('%+.2f: %d', a, sum(round(v, 3) == a)), u, 'UniformOutput', false);
s = strjoin(parts, ', ');
end

function s = local_eff(H, sel, lim, how)
% Per bias of the selected verify holds: read ratio median [q1..q3] and how
% many reads after the hold met the limit (le: <= lim, ge: >= lim).
k = find(sel & isfinite(H.ratio));
if isempty(k); s = 'none'; return; end
b = round(H.bias_V(k), 3);
parts = {};
for u = unique(b).'
    j = k(b == u);
    if strcmp(how, 'le'); hit = H.R_post_Ohm(j) <= lim; else; hit = H.R_post_Ohm(j) >= lim; end
    parts{end + 1} = sprintf('%+.2f V x%.3f [%.3f..%.3f] %d/%d', u, local_q(H.ratio(j), 50), ...
                             local_q(H.ratio(j), 25), local_q(H.ratio(j), 75), nnz(hit), numel(j)); %#ok<AGROW>
end
s = strjoin(parts, ', ');
end

function L = local_explore(W, q)
% Exploration lines of one write-verify run (filtered data: every negative
% hold is an attempt): the curve, the curve of the attempts that started in the
% band, the two halves, an R_pre split, ratio classes, the multi-level read after
% the switched attempts. Switched: ratio > 1.15 (theta 0.15).
H = W.holds;
F = W.pv.fit;
a = find(H.bias_V < 0 & isfinite(H.ratio));
if isempty(a)
    L = {'curve: no attempt with a finite ratio'};
    return;
end
v = round(abs(H.bias_V(a)), 3);
r = H.ratio(a);
sw = r > 1.15;
rs = H.R_pre_Ohm(a);
uv = unique(v).';
n = numel(a);
L = {};
parts = arrayfun(@(u) sprintf('%.2f %d/%d', u, sum(sw(v == u)), sum(v == u)), uv, 'UniformOutput', false);
L{end + 1} = sprintf('curve: V50 %.4f V (%.4f..%.4f), w %.3g V, side %s, n %d; P per |V|: %s', F.V50, ...
                     F.V50_lo, F.V50_hi, F.w, F.side, n, strjoin(parts, ', '));
ib = rs >= q.lo & rs <= q.hi;
[ci, wi] = local_fit(v(ib), sw(ib));
L{end + 1} = sprintf('in-band curve (start read in [%g, %g] Ohm, n %d): V50 %.4f V, w %.3g V; out of band %d (switched %d)', ...
                     q.lo, q.hi, nnz(ib), ci, wi, nnz(~ib), nnz(sw(~ib)));
h1 = (1:n).' <= floor(n / 2);
[c1, w1] = local_fit(v(h1), sw(h1));
[c2, w2] = local_fit(v(~h1), sw(~h1));
L{end + 1} = sprintf('halves (first | second half) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     local_rows(uv, v, sw, h1), c1, c2, w1, w2);
rm = median(rs);
lo = rs <= rm;
[c3, w3] = local_fit(v(lo), sw(lo));
[c4, w4] = local_fit(v(~lo), sw(~lo));
L{end + 1} = sprintf('R_pre split at %.2f Ohm (low | high) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     rm, local_rows(uv, v, sw, lo), c3, c4, w3, w4);
L{end + 1} = sprintf(['ratio classes (attempts): none <= 1.15 %d, mid 1.15..1.5 %d, full > 1.5 %d (of %d); ' ...
                      'median ratio of the switched %.3f'], sum(r <= 1.15), sum(r > 1.15 & r <= 1.5), ...
                     sum(r > 1.5), n, local_q(r(sw), 50));
parts = arrayfun(@(u) sprintf('%.2f %.3f/%.3f/%.3f', u, local_q(r(v == u), 25), local_q(r(v == u), 50), ...
                 local_q(r(v == u), 75)), uv, 'UniformOutput', false);
L{end + 1} = ['ratio per |V| (q1/median/q3): ' strjoin(parts, ', ')];
rp = H.R_post_Ohm(a);
k = sw & isfinite(rp) & rp > 0;
if nnz(k) >= 3
    parts = {};
    for u = uv
        j = k & v == u;
        if any(j)
            parts{end + 1} = sprintf('%.2f %.1f [%.1f..%.1f] n%d', u, median(rp(j)), local_q(rp(j), 25), ...
                                     local_q(rp(j), 75), nnz(j)); %#ok<AGROW>
        end
    end
    [rho, pr] = local_pearson(v(k), log(rp(k)));
    L{end + 1} = sprintf(['multi-level (read after the switched attempts, median [q1..q3] Ohm): %s; ' ...
                          'Pearson r(log R, |V|) %.3f (p %.3g, n %d)'], strjoin(parts, ', '), rho, pr, nnz(k));
else
    L{end + 1} = sprintf('multi-level: only %d switched attempts', nnz(k));
end
end


function L = local_cmp_lines(tag, r, Ws, fDirs, refs, seq)
% Curve comparisons: the one inside the report (every run after the first vs
% the first run), the first run vs pv_b and 4c A1, and from the third run on
% vs the run before it (refitted here from the filtered copy).
L = {};
W = Ws{r};
if r > 1 && ~isempty(fieldnames(W.pv.compare))
    L{end + 1} = local_cmp_text(tag, seq(1).name, W.pv.compare);
end
ex = cell(0, 2);
if r == 1 && ~isempty(refs.B); ex(end + 1, :) = {'pv_b', refs.B}; end
if r == 1 && ~isempty(refs.A1); ex(end + 1, :) = {'4c_A1', refs.A1}; end
if r >= 3 && ~isempty(Ws{r - 1}); ex(end + 1, :) = {seq(r - 1).name, Ws{r - 1}}; end
for k = 1:size(ex, 1)
    X = pbit_write_report(fDirs{r}, '', struct('kind', 'pv', 'pv_attempts', 'neg', 'pv_ref', ex{k, 2}));
    L{end + 1} = local_cmp_text(tag, ex{k, 1}, X.pv.compare); %#ok<AGROW>
end
for k = 1:numel(L)
    fprintf('CMP %s\n', L{k});
end
end

function t = local_cmp_text(tag, rn, C)
t = sprintf(['compare %s vs %s: V50 %.4f -> %.4f V (dV50 %+.4f), common w %.3g V dV50 %+.4f, p1 %.3g, ' ...
             'p %.3g, overlap %d, shifted %d (%s)'], tag, rn, C.V50_ref, C.V50, C.dV50, C.w_common, ...
            C.dV50_common, C.p1, C.p, C.overlap, C.shifted, C.test);
end

function L = local_final(Ws, Vs, seq)
% Loose labels (exploration mode). Per run: crossing, start state in band,
% R_pre trend (creep: p <= 0.01 and |trend| >= 0.3 %/cycle), SET-verify steps
% per cycle. programmable = run 2 vs run 1 shifted with a crossing in both (a
% run without a crossing "shifts" by failing, as 4c B did); reproducible = run 3
% vs run 1 not shifted with a crossing in both; an Ising calibration proposal
% from run 3 (else run 1), w at least 10 mV, v_hi at most 1.30 V.
L = {};
nm = {seq.name};
have = @(i) i <= numel(Ws) && ~isempty(Ws{i});
cross = @(F) any(strcmp(F.side, {'fit', 'steep'}));
for i = 1:numel(seq)
    if ~have(i)
        L{end + 1} = sprintf('final %s: no report', nm{i}); %#ok<AGROW>
        continue;
    end
    F = Ws{i}.pv.fit;
    s = sprintf('final %s: crossing %d (side %s, V50 %.4f V, w %.3g V, n %d)', nm{i}, cross(F), F.side, ...
                F.V50, F.w, Ws{i}.pv.n);
    t = '';
    if i <= numel(Vs) && ~isempty(Vs{i})
        v = Vs{i};
        t = sprintf('; start in band %d/%d, R_pre trend %+.3f %%/cycle (p %.3g) -> creep %d; SET steps/cycle %.2f', ...
                    v.nIn, v.nC, v.tp, v.pp, v.creep, v.meanSet);
    end
    L{end + 1} = [s, t]; %#ok<AGROW>
end
if have(1) && have(2) && ~isempty(fieldnames(Ws{2}.pv.compare))
    C = Ws{2}.pv.compare;
    prog = cross(Ws{1}.pv.fit) && cross(Ws{2}.pv.fit) && isequal(C.shifted, 1);
    L{end + 1} = sprintf(['final programmable (%s vs %s shifted, both crossing): %d (shifted %d, dV50 %+.4f V, ' ...
                          'common-w dV50 %+.4f V, p1 %.3g, p %.3g)'], nm{2}, nm{1}, prog, C.shifted, C.dV50, ...
                         C.dV50_common, C.p1, C.p);
else
    L{end + 1} = 'final programmable: n/a';
end
if have(1) && have(3) && ~isempty(fieldnames(Ws{3}.pv.compare))
    C = Ws{3}.pv.compare;
    rep = cross(Ws{1}.pv.fit) && cross(Ws{3}.pv.fit) && isequal(C.shifted, 0);
    L{end + 1} = sprintf(['final reproducible (%s vs %s not shifted, both crossing): %d (dV50 %+.4f V, ' ...
                          'p1 %.3g, p %.3g)'], nm{3}, nm{1}, rep, C.dV50, C.p1, C.p);
else
    L{end + 1} = 'final reproducible: n/a';
end
ic = [];
if have(3) && cross(Ws{3}.pv.fit)
    ic = 3;
elseif have(1) && cross(Ws{1}.pv.fit)
    ic = 1;
end
if ~isempty(ic)
    F = Ws{ic}.pv.fit;
    L{end + 1} = sprintf(['final Ising calibration proposal (from %s): V50 %.4f V, w %.4f V (fit w %.3g), ' ...
                          'v_lo %.4f, v_hi %.4f, band [%g, %g] Ohm, SET-verify %s V, fix %s V, SET-verify 2 %s V'], ...
                         nm{ic}, F.V50, max(F.w, 0.010), F.w, F.V50 - 0.15, min(F.V50 + 0.15, 1.30), seq(ic).lo, ...
                         seq(ic).hi, mat2str(seq(ic).set_V), mat2str(seq(ic).fix_V), mat2str(seq(ic).set2_V));
else
    L{end + 1} = 'final Ising calibration proposal: none (no crossing in the first / third run)';
end
end

function d = local_desc(x)
% [median, cv, min, max] of the finite positive values of x (NaN when empty).
x = x(isfinite(x) & x > 0);
d = NaN(1, 4);
if isempty(x); return; end
d = [median(x), std(x) / mean(x), min(x), max(x)];
end

function q = local_q(x, p)
% p-th percentile of the finite values of x (NaN when empty).
x = x(isfinite(x));
q = NaN;
if ~isempty(x); q = prctile(x, p); end
end

function [pct, p] = local_trend(r)
% OLS slope of log R against the index, in % per step, and its two-sided p.
pct = NaN;
p = NaN;
y = log(r(:));
x = (1:numel(y)).';
u = isfinite(y);
if nnz(u) < 3; return; end
X = [ones(nnz(u), 1), x(u)];
b = X \ y(u);
e = y(u) - X * b;
df = nnz(u) - 2;
Ci = (X.' * X) \ eye(2);
t = b(2) / sqrt((e.' * e) / df * Ci(2, 2));
pct = 100 * (exp(b(2)) - 1);
p = betainc(df / (df + t ^ 2), df / 2, 0.5);
end

function [rho, p] = local_pearson(x, y)
% Pearson r and its two-sided p (t distribution through BETAINC).
rho = NaN;
p = NaN;
n = numel(x);
if n < 3 || numel(unique(x)) < 2 || numel(unique(y)) < 2; return; end
c = corrcoef(x(:), y(:));
rho = c(1, 2);
if abs(rho) >= 1; p = 0; return; end
t = rho * sqrt((n - 2) / (1 - rho ^ 2));
p = betainc((n - 2) / (n - 2 + t ^ 2), (n - 2) / 2, 0.5);
end

function s = local_rows(uv, v, sw, g)
% "level: k/n | k/n" of the group g and of the rest, per level.
parts = cell(1, numel(uv));
for k = 1:numel(uv)
    s1 = g & v == uv(k);
    s2 = ~g & v == uv(k);
    parts{k} = sprintf('%.2f: %d/%d | %d/%d', uv(k), sum(sw(s1)), sum(s1), sum(sw(s2)), sum(s2));
end
s = strjoin(parts, '; ');
end

function [c, w] = local_fit(v, y)
% Logistic maximum likelihood fit P = 1 / (1 + exp(-(v - c) / w)), w >= 2 mV;
% NaN with fewer than 4 attempts, no spread of v, or no crossing (all y equal).
c = NaN;
w = NaN;
if numel(v) < 4 || numel(unique(v)) < 2 || ~any(y) || all(y); return; end
nll = @(p) local_nll(p, v, y);
p = fminsearch(nll, [median(v), log(0.02)], optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000));
c = p(1);
w = max(exp(p(2)), 0.002);
end

function f = local_nll(p, v, y)
w = max(exp(p(2)), 0.002);
z = (v - p(1)) / w;
lp = -log1p(exp(-z));                 % log P
lq = -log1p(exp(z));                  % log (1 - P)
lp(z < -30) = z(z < -30);
lq(z > 30) = -z(z > 30);
f = -sum(y .* lp + (1 - y) .* lq);
end
