% pbit_r4c5_stage15.m -- Stage 15 of the R4C5 campaign: RESET-verify before
% every test write. Stage 14 found a resistance floor: after one deep SET-verify
% write (+1.65 V, 49 -> 31.4 Ohm) the usual fast RESET (-1.30 V, 3 x 2 s) only
% brought R back to 35..38 Ohm (each 2 s pulse adding 0.1..0.5 Ohm), and test
% SETs at +0.90..+1.20 V dropped R by 0.3..0.8 Ohm and relaxed back within
% 30 s: the switching window had collapsed. Survey holds on this cell at
% -0.9..-1.5 V gave 46..62 Ohm and -1.6 V once 404.8 Ohm (R at bias still about
% 19 Ohm, four compliance hits in 30 s); negative holds drift up (+12..+108
% %/min). This stage puts a RESET-verify in front of every test write: a
% negative prepare ladder R.V (default -1.30..-1.65 V in steps of 0.05 V,
% R.hold_s each, a read after every step) until the read is in [R.lo, R.hi] =
% [42, 5000] Ohm; a step ends early when the median R at bias of the last 10
% samples is at or above R.stop_ohm (30 Ohm: the RESET shows at bias);
% compliance hits do not end a step (the kit's rule when R has to go up). Then
% a read hold (R0) and one test SET at +V_t (r1) with a read hold after it
% (R_fin). Questions: does the window reopen (R0 well above the floor
% reference Rref = 35 Ohm, an s curve again); where does the RESET succeed (the
% bias V_R of the ready step; its distribution is a RESET-side p-bit); how far
% R0 relaxes after the RESET; is it stationary. No kit change (check / hold /
% prepare; the kit accepts negative prepare biases).
% A run tag is run in chunks: every kit run takes the longest prefix of the
% units left that ends at an episode boundary and whose kit estimate fits in
% min(budget_s, tag time left - 60 s); a chunk that reaches its goal is
% followed by the next chunk. A prepare that ends 'not_ready' (ladder used up)
% or 'overshoot' (read above R.hi) ends the kit run; the next kit run (a sub
% run) starts at the next unit, i.e. the write cycle of the same episode (the
% test SET happens from whatever state; the analysis flags R_ok = 0). At most
% cfg.max_sub kit runs and cfg.tag_s seconds per run tag. A sequence of run
% tags (default the single tag 15a), each after a calibration run as in stages
% 7 to 14.
% Units of an episode (every hold is followed by a check = contact check and a
% read at -10 mV; the prepare reads after every step itself):
%   R   rst.n x [hold -rst.V for rst.s] (rrst; default none); prepare over R.V
%       (rprep; R_pre = read before it, V_R = bias of the ready step, R_v =
%       read after the last step); read hold -0.01 V for R.rhold_s (rrh, R0)
%   U   hold +V_t for test.s (test, r1; R0u = the read before it); read hold
%       -0.01 V for rhold1_s (rhold1, R_fin)
% After the last unit of the tag (only in the kit run that holds it): read
% hold -0.01 V for final_s, check (retention).
% Offline (S15_ANALYZE per run tag over its kit runs, S15_POOL over the tags):
% R-verify outcome, steps, V_R, R_pre / R_v / R0 and the relaxation; per
% ladder bias the reads, R at bias, hits and successes (RLADDER) and the
% empirical P(V_R <= |V|) (RCDF); per test bias r1, R_fin and s = (R0u - r1) /
% (R0u - Rref); s curve, p-bit fit, trends and loose labels. Stops inside each
% kit run: short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s, 50 compliance
% hits in a row, |I| > 135 mA; a kit stop, an error or an R_cal out of range
% ends the sequence. Exploration mode: loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c15Mode      'sim' (default): PbitSimDevice stand-in; 'real': the 4200A
%   c15Runs      cell of distinct run tags, '15' + 1 to 4 of a-z / 0-9
%                (default {'15a'}); the test bias order comes from the tag
%   c15Cfg       run settings put over local_cfg(): a full struct or only the
%                fields that differ (e.g. c15Cfg.R.V = [-1.30 -1.35 -1.40]);
%                default local_cfg()
%   c15Cal       calibration: struct on / V / n / s / ref / kmin / kmax;
%                default on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin
%                0.70, kmax 3.00
%   c15SimRlow   sim only: R_low of the stand-in [Ohm] (default 35 = Rref;
%                R_high = 1.6 x R_low = 56 Ohm, inside the default band)
%   c15SimSet    sim only: struct V / hz, SET threshold [V] and SET rate [Hz]
%                of the stand-in (default 0.90 V, 0.4 Hz)
%   c15SimRst    sim only: struct V50 / W, RESET midpoint and width [V] of the
%                stand-in (|V| of a negative bias; default 1.45 V, 0.03 V: the
%                RESET mostly succeeds at -1.40..-1.55 V, a spread of V_R); an
%                optional field jump_hz: rate of the x1.5 jumps of both levels
%                beyond -(V50 + 0.012) V (default 0.005 Hz, 0 = none)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's15'));
if ~exist('c15Mode', 'var'); c15Mode = 'sim'; end
if ~exist('c15Runs', 'var'); c15Runs = {'15a'}; end
if ~exist('c15Cfg', 'var'); c15Cfg = local_cfg(); end
if ~exist('c15Cal', 'var'); c15Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c15SimRlow', 'var'); c15SimRlow = 35; end
if ~exist('c15SimSet', 'var'); c15SimSet = struct('V', 0.90, 'hz', 0.4); end
if ~exist('c15SimRst', 'var'); c15SimRst = struct('V50', 1.45, 'W', 0.03); end
assert((ischar(c15Mode) || isstring(c15Mode)) && any(strcmp(c15Mode, {'sim', 'real'})), 'pbit_r4c5_stage15:Mode', ...
       'c15Mode must be ''sim'' or ''real''.');
c15Mode = char(c15Mode);
assert(iscellstr(c15Runs) && ~isempty(c15Runs) && all(~cellfun(@isempty, regexp(c15Runs, '^15[a-z0-9]{1,4}$', 'once'))) ...
       && numel(unique(c15Runs)) == numel(c15Runs), 'pbit_r4c5_stage15:Runs', ...
       'c15Runs is a cell of distinct tags ''15'' + 1 to 4 of a-z / 0-9.');
assert(isnumeric(c15SimRlow) && isreal(c15SimRlow) && isscalar(c15SimRlow) && c15SimRlow > 0, ...
       'pbit_r4c5_stage15:SimRlow', 'c15SimRlow: R_low of the stand-in, > 0 Ohm.');
assert(isstruct(c15SimSet) && all(isfield(c15SimSet, {'V', 'hz'})) && c15SimSet.V >= 0.4 && c15SimSet.V <= 1.3 && ...
       c15SimSet.hz > 0, 'pbit_r4c5_stage15:SimSet', 'c15SimSet: V 0.4 to 1.3 V, hz > 0.');
assert(isstruct(c15SimRst) && all(isfield(c15SimRst, {'V50', 'W'})) && c15SimRst.V50 >= 0.8 && ...
       c15SimRst.V50 <= 2.0 && c15SimRst.W >= 0.005 && c15SimRst.W <= 0.2 && (~isfield(c15SimRst, 'jump_hz') || ...
       (isscalar(c15SimRst.jump_hz) && c15SimRst.jump_hz >= 0 && c15SimRst.jump_hz <= 1)), 'pbit_r4c5_stage15:SimRst', ...
       'c15SimRst: V50 0.8 to 2.0 V, W 0.005 to 0.2 V, optional jump_hz 0 to 1 Hz.');
simJump = 0.005;
if isfield(c15SimRst, 'jump_hz'); simJump = c15SimRst.jump_hz; end
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c15Runs);
calPlan = local_cal_plan(c15Cal);
q15 = local_merge(local_cfg(), c15Cfg, 'c15Cfg');
local_cfgchk(q15);
for r = 1:nRun                              % every chunk of every full plan is built (and checked) before any bias
    local_chunks(c15Runs{r}, q15);
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE15 mode %s, runs %s, start %s\n', c15Mode, strjoin(c15Runs, ' '), char(datetime('now')));
if c15Cal.on
    fprintf(['STAGE15 calibration before every run tag: check + %d x [hold %+.2f V %g s, check]; R_cal = median of ' ...
             'the last 3 reads; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], c15Cal.n, c15Cal.V, c15Cal.s, ...
            c15Cal.kmin * c15Cal.ref, c15Cal.kmax * c15Cal.ref, local_kit_est(calPlan.phases));
end
fprintf(['STAGE15 R-verify: fast RESET %d x [%+.2f V %g s]; prepare RESET ladder %s V of %g s steps (settle %g s), ' ...
         'a read after each, until the read is in [%g, %g] Ohm (a step ends early when the median R at bias of the ' ...
         'last 10 samples is >= %g Ohm; no early end on compliance hits); read hold -0.01 V %g s (R0)\n'], ...
        q15.rst.n, -q15.rst.V, q15.rst.s, mat2str(q15.R.V), q15.R.hold_s, q15.R.settle_s, q15.R.lo, q15.R.hi, ...
        q15.R.stop_ohm, q15.R.rhold_s);
fprintf(['STAGE15 write cycle: test SET 1 x [+V_t %g s] (r1; R0u = the read before it); read hold -0.01 V %g s ' ...
         '(R_fin); a check after every hold\n'], q15.test.s, q15.rhold1_s);
fprintf(['STAGE15 %d episodes per run tag: R-verify, then %d write cycle(s) at test biases %s V (blocks over the ' ...
         'episodes); final read hold %g s; s = (R0u - r1) / (R0u - Rref) with Rref %g Ohm; p-bit threshold s > %g\n'], ...
        q15.n_ep, q15.n_u, mat2str(q15.test.V), q15.final_s, q15.Rref, q15.thr);
for r = 1:nRun
    [nc, Mr, estc, cmax] = local_chunks(c15Runs{r}, q15);
    fprintf(['STAGE15 plan %s: seed %d, %d units; at the full budget %d s: %d chunk(s) of %s units, kit estimates %s s, ' ...
             'ceiling %.2f V\n'], c15Runs{r}, Mr.seed, numel(Mr.utype), q15.budget_s, numel(nc), mat2str(nc), ...
            mat2str(round(estc)), cmax);
    fprintf('STAGE15 plan %s test bias order: %s\n', c15Runs{r}, sprintf('%.3f ', Mr.uV(Mr.utype == 'U')));
end
fprintf(['STAGE15 kit runs: chunks end at episode boundaries; a prepare that ends not_ready / overshoot ends the kit ' ...
         'run and the next kit run starts with the next unit, the write cycle of the same episode (at most %d kit ' ...
         'runs and %d s per run tag)\n'], q15.max_sub, q15.tag_s);
if strcmp(c15Mode, 'sim')
    pst = 1 ./ (1 + exp(-(abs(q15.R.V) - c15SimRst.V50) / c15SimRst.W));
    fprintf(['STAGE15 sim stand-in: R_low %g Ohm, R_high %g Ohm; RESET midpoint %.3f V, width %.3f V (P(high) at ' ...
             'the end of each ladder step %s); SET above %+.2f V at %.2f Hz; drift_rate 0.005; x1.5 jumps beyond ' ...
             '-%.3f V at %g Hz; rebuilt in the low state for every kit run\n'], c15SimRlow, 1.6 * c15SimRlow, ...
            c15SimRst.V50, c15SimRst.W, mat2str(round(pst, 3)), c15SimSet.V, c15SimSet.hz, c15SimRst.V50 + 0.012, simJump);
end
fprintf('STAGE15 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE15 analysis: %s | %s\n', which('s15_analyze'), which('s15_pool'));
outBase = fullfile(S, 'hw', 's15_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
pDir = fullfile(outBase, sprintf('%s_pool_%s', c15Mode, stamp));
for kSt = 1:20                              % claim the stamp (mkdir is atomic): a run started in the same second
    [~, ~, stMid] = mkdir(pDir);            % (a concurrent sim) gets a suffixed stamp, no shared output folders
    if ~strcmp(stMid, 'MATLAB:MKDIR:DirectoryExists'); break; end
    stamp = sprintf('%s_%d', char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')), kSt);
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c15Mode, stamp));
end
fprintf('STAGE15 outputs: %s\n', fullfile(outBase, sprintf('%s_<tag|pool>_%s', c15Mode, stamp)));
summ = {};
calR = NaN(1, nRun);
As = {};
stopAll = false;
for r = 1:nRun
    tag = c15Runs{r};
    % Simulator stand-in (sim only): the stage 7 to 14 two-level model with polarity -1, so a negative bias
    % drives it to the high state (RESET) and a positive bias above set_V back to the low state (SET). Stage 15
    % sets the RESET midpoint / width from c15SimRst (stage 14: 1.00 V / 0.010 V, RESET at -1.30 V always) and a
    % lower drift_rate (0.005 instead of 0.02: the floor drift on the cell is 0.1..0.5 Ohm per 2 s pulse; with
    % 0.02 the stand-in ratchets up about 2 Ohm per episode under the ladder and lands in the band by itself).
    bip = struct('polarity', -1, 'R_low_Ohm', c15SimRlow, 'ratio', 1.6, 'V50_V', c15SimRst.V50, 'W_V', c15SimRst.W, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', c15SimSet.V, 'set_rate', 0.1, 'set_state_hz', c15SimSet.hz, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.005, 'jump_hz', simJump, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 400 + r);
    k15 = NaN;
    tTag = tic;
    if c15Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c15Cal, c15Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE15 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c15Cal.kmin * c15Cal.ref && calR(r) <= c15Cal.kmax * c15Cal.ref)
            fprintf('STAGE15 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c15Cal.kmin * c15Cal.ref, c15Cal.kmax * c15Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k15 = calR(r) / c15Cal.ref;
    end
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f', tag, calR(r), k15); %#ok<SAGROW>
    [~, Mf] = local_build(tag, q15, [], true);
    nU = numel(Mf.utype);
    todo = 1:nU;
    Ms = {};
    nSub = 0;
    while ~isempty(todo)
        left = q15.tag_s - toc(tTag);
        if nSub >= q15.max_sub || left < 180
            fprintf('STAGE15 %s: %d units not run (%d kit runs, %.0f s left of the tag time)\n', tag, numel(todo), ...
                    nSub, left);
            summ{end + 1} = sprintf('NOTE %s: %d units not run (%d kit runs, %.0f s left)', tag, numel(todo), ...
                                    nSub, left); %#ok<SAGROW>
            break;
        end
        cap = floor(min(q15.budget_s, left - 60));
        nTake = local_chunk(tag, q15, todo, cap);
        if nTake < 1
            fprintf('STAGE15 %s: the next episode does not fit in %d s; %d units not run (%d kit runs)\n', tag, cap, ...
                    numel(todo), nSub);
            summ{end + 1} = sprintf('NOTE %s: %d units not run (the next episode does not fit in %d s)', tag, ...
                                    numel(todo), cap); %#ok<SAGROW>
            break;
        end
        part = todo(1:nTake);
        nSub = nSub + 1;
        [plan, M] = local_plan(tag, q15, part, part(end) == nU);
        plan.budget_s = cap;
        sub = sprintf('%s_%d', tag, nSub);
        M.k = k15;
        M.sub = nSub;
        fprintf(['\nSTAGE15 run %s start %s: units %d..%d (%d of %d left), %d phases, kit estimate %.0f s, ' ...
                 'budget %d s\n'], sub, char(datetime('now')), part(1), part(end), nTake, numel(todo), ...
                numel(plan.phases), local_kit_est(plan.phases), plan.budget_s);
        if strcmp(c15Mode, 'real')
            assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage15:Locked', 'instrument lock present: %s', lockFile);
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
        M.mode = c15Mode;
        M.run_dir = out.run_dir;
        M.dataset_dir = out.dataset_dir;
        M.status = out.status;
        M.reason = out.reason;
        M.R_cal = calR(r);
        M.ph_out = out.phases;
        try
            fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c15Mode, sub, stamp)), 'w');
            fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
            fclose(fid);
        catch ex
            fprintf('META %s failed: %s\n', sub, ex.message);
        end
        if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
            Ms{end + 1} = M; %#ok<SAGROW>
        end
        if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
            fprintf('STAGE15 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', sub, ...
                    out.status, out.reason);
            summ{end + 1} = sprintf('STOP %s: status %s, %s', sub, out.status, out.reason); %#ok<SAGROW>
            stopAll = true;
            break;
        end
        if strcmp(out.reason, goal)
            todo = todo(nTake + 1:end);
            if ~isempty(todo)
                fprintf('STAGE15 %s: chunk done (units %d..%d); %d units left\n', sub, part(1), part(end), numel(todo));
            end
        elseif strcmp(lastType, 'prepare') && any(strcmp(lastOut, {'overshoot', 'not_ready'})) && isfinite(lastU)
            todo = todo(todo > lastU);
            fprintf(['STAGE15 %s: unit %d (R-verify of episode %d) ended %s; %d units left (the next kit run starts ' ...
                     'with the write cycle of episode %d)\n'], sub, lastU, Mf.uep(lastU), lastOut, numel(todo), ...
                    Mf.uep(lastU));
        else
            fprintf('STAGE15 %s: not every goal reached (%s); the run tag ends.\n', sub, out.reason);
            summ{end + 1} = sprintf('NOTE %s: %s', sub, out.reason); %#ok<SAGROW>
            break;
        end
    end
    summ{end + 1} = sprintf('RUNS %s: %d kit runs', tag, nSub); %#ok<SAGROW>
    if ~isempty(Ms)
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c15Mode, tag, stamp));
        try
            A = s15_analyze(Ms, oDir);
            for j = 1:numel(A.lines)
                fprintf('A15 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(Ms{end}.dataset_dir) && isfolder(Ms{end}.dataset_dir)
                copyfile(A.png, Ms{end}.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
            As{end + 1} = A; %#ok<SAGROW>
        catch ex
            fprintf('A15 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if stopAll; break; end
end
if ~isempty(As)
    pDir = fullfile(outBase, sprintf('%s_pool_%s', c15Mode, stamp));
    try
        P = s15_pool(As, pDir);
        for j = 1:numel(P.lines)
            fprintf('%s\n', P.lines{j});
        end
        summ = [summ, P.lines];
        fprintf('RESULT pool report=%s\n', P.png);
    catch ex
        fprintf('P15 failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
if isempty(As) && isfolder(pDir) && numel(dir(pDir)) <= 2
    rmdir(pDir);                            % the stamp claim of a sequence without any analysis (empty folder)
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE15 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);


function c = local_cfg()
% Default settings. An episode is one R-verify and n_u write cycles. rst:
% optional fast RESET pulses before the ladder (n = 0: none). R: the RESET
% ladder (prepare over the negative biases R.V, steps of R.hold_s, until the
% read is in [R.lo, R.hi] Ohm; a step ends early when the median R at bias of
% the last 10 samples is at or above R.stop_ohm; read hold R.rhold_s after it,
% R0). test.V: test biases; the n_ep x n_u write cycles in order are filled
% with blocks of numel(test.V) cycles, every block holds each bias once.
% rhold1_s: read hold after the test SET (R_fin, relaxation). thr and Rref are
% only used by the analysis (p-bit threshold on s; fixed floor reference of
% s). budget_s: kit budget of one kit run (chunks are cut to fit it); tag_s:
% time per run tag (calibration included).
c.rst = struct('V', 1.30, 'n', 0, 's', 2);
c.R = struct('V', round(-(1.30:0.05:1.65), 3), 'hold_s', 3, 'settle_s', 0.5, 'lo', 42, 'hi', 5000, ...
             'stop_ohm', 30, 'rhold_s', 20);
c.test = struct('V', [0.90 1.00 1.10 1.20 1.30], 's', 2);
c.rhold1_s = 30;
c.n_u = 1;
c.n_ep = 20;
c.final_s = 60;
c.thr = 0.5;
c.Rref = 35;
c.budget_s = 3240;
c.tag_s = 3600;
c.max_sub = 30;
end

function c = local_merge(c, o, nm)
% Settings c with the fields of o put over them; struct fields are merged field
% by field (c15Cfg may hold only what differs from local_cfg(); a full struct
% works too). A field that is not a stage 15 setting is an error.
assert(isstruct(o) && isscalar(o), 'pbit_r4c5_stage15:BadCfg', '%s must be a scalar struct.', nm);
f = fieldnames(o);
for i = 1:numel(f)
    assert(isfield(c, f{i}), 'pbit_r4c5_stage15:BadCfg', '%s.%s is not a stage 15 setting.', nm, f{i});
    if isstruct(c.(f{i})) && isstruct(o.(f{i}))
        c.(f{i}) = local_merge(c.(f{i}), o.(f{i}), [nm '.' f{i}]);
    else
        c.(f{i}) = o.(f{i});
    end
end
end

function local_cfgchk(c)
% Shape and ranges of the settings (the bias limits are checked again on the
% plan by local_chk15).
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
id = 'pbit_r4c5_stage15:BadCfg';
assert(isstruct(c) && all(isfield(c, {'rst', 'R', 'test', 'rhold1_s', 'n_u', 'n_ep', 'final_s', 'thr', 'Rref', ...
       'budget_s', 'tag_s', 'max_sub'})), id, ['c15Cfg needs rst / R / test / rhold1_s / n_u / n_ep / final_s / ' ...
       'thr / Rref / budget_s / tag_s / max_sub.']);
a = c.rst;
assert(isstruct(a) && all(isfield(a, {'V', 'n', 's'})) && num(a.V) && a.V >= 0.50 && a.V <= 1.30 && num(a.n) && ...
       a.n == round(a.n) && a.n >= 0 && a.n <= 6 && num(a.s) && a.s >= 2 && a.s <= 20, id, ...
       'c15Cfg.rst: V 0.50 to 1.30 V (applied as -V), n 0 to 6, s 2 to 20 s.');
a = c.R;
assert(isstruct(a) && all(isfield(a, {'V', 'hold_s', 'settle_s', 'lo', 'hi', 'stop_ohm', 'rhold_s'})), id, ...
       'c15Cfg.R needs V / hold_s / settle_s / lo / hi / stop_ohm / rhold_s.');
assert(isnumeric(a.V) && isreal(a.V) && isrow(a.V) && ~isempty(a.V) && numel(a.V) <= 20 && all(isfinite(a.V)) && ...
       all(a.V >= -1.70) && all(a.V <= -0.50) && all(diff(abs(a.V)) >= 0), id, ...
       'c15Cfg.R.V: a row of negative biases -0.50 to -1.70 V with non-decreasing |V|.');
assert(num(a.hold_s) && a.hold_s >= 2 && a.hold_s <= 20 && num(a.settle_s) && a.settle_s >= 0 && ...
       a.settle_s <= 2 && a.settle_s < a.hold_s, id, 'c15Cfg.R: hold_s 2 to 20 s, settle_s 0 to 2 s (below hold_s).');
assert(num(a.lo) && num(a.hi) && a.lo >= 20 && a.lo <= 200 && a.hi > a.lo && a.hi <= 10000, id, ...
       'c15Cfg.R: lo 20 to 200 Ohm, lo < hi <= 10000 Ohm.');
assert(isnumeric(a.stop_ohm) && isreal(a.stop_ohm) && isscalar(a.stop_ohm) && (isnan(a.stop_ohm) || ...
       (a.stop_ohm >= 8 && a.stop_ohm <= 200)), id, 'c15Cfg.R.stop_ohm: NaN or 8 to 200 Ohm.');
assert(num(a.rhold_s) && a.rhold_s >= 2 && a.rhold_s <= 180, id, 'c15Cfg.R.rhold_s: 2 to 180 s.');
a = c.test;
assert(isstruct(a) && all(isfield(a, {'V', 's'})) && isnumeric(a.V) && isreal(a.V) && isrow(a.V) && ...
       numel(a.V) >= 1 && numel(a.V) <= 8 && all(isfinite(a.V)) && numel(unique(a.V)) == numel(a.V) && ...
       all(a.V >= 0.50) && all(a.V <= 1.30) && num(a.s) && a.s >= 2 && a.s <= 20, id, ...
       'c15Cfg.test: V a row of 1 to 8 distinct biases 0.50 to 1.30 V, s 2 to 20 s.');
assert(num(c.rhold1_s) && c.rhold1_s >= 2 && c.rhold1_s <= 180, id, 'c15Cfg.rhold1_s: 2 to 180 s.');
assert(num(c.n_u) && c.n_u == round(c.n_u) && c.n_u >= 1 && c.n_u <= 30, id, 'c15Cfg.n_u: 1 to 30 write cycles.');
assert(num(c.n_ep) && c.n_ep == round(c.n_ep) && c.n_ep >= 1 && c.n_ep <= 40, id, 'c15Cfg.n_ep: 1 to 40.');
assert(mod(c.n_ep * c.n_u, numel(c.test.V)) == 0, id, 'c15Cfg: n_ep * n_u must be a multiple of numel(test.V).');
assert(num(c.final_s) && c.final_s >= 2 && c.final_s <= 180, id, 'c15Cfg.final_s: 2 to 180 s.');
assert(num(c.thr) && c.thr >= 0.1 && c.thr <= 0.95, id, 'c15Cfg.thr: 0.1 to 0.95.');
assert(num(c.Rref) && c.Rref >= 20 && c.Rref <= 100, id, 'c15Cfg.Rref: 20 to 100 Ohm.');
assert(num(c.budget_s) && c.budget_s >= 60 && c.budget_s <= 3240, id, 'c15Cfg.budget_s: 60 to 3240 s.');
assert(num(c.tag_s) && c.tag_s >= 300 && c.tag_s <= 3600, id, 'c15Cfg.tag_s: 300 to 3600 s.');
assert(num(c.max_sub) && c.max_sub == round(c.max_sub) && c.max_sub >= 1 && c.max_sub <= 30, id, ...
       'c15Cfg.max_sub: 1 to 30.');
end

function [Vt, seed] = local_order(tag, c)
% Test bias per write cycle (n_ep x n_u): the n_ep * n_u write cycles in order
% are filled with consecutive blocks of numel(test.V) cycles, every block a
% random permutation of test.V from a seed derived from the tag.
seed = 1510 + sum(double(tag));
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
% Units of a run tag in order: per episode one R-verify, then n_u write
% cycles. ut: 'R' / 'U'; ue: episode; uk: write cycle within the episode (0
% for R); uV: test bias (NaN for R).
n = c.n_ep * (1 + c.n_u);
ut = repmat('U', 1, n);
ue = zeros(1, n);
uk = zeros(1, n);
uV = NaN(1, n);
i = 0;
for e = 1:c.n_ep
    i = i + 1;
    ut(i) = 'R';
    ue(i) = e;
    for k = 1:c.n_u
        i = i + 1;
        ue(i) = e;
        uk(i) = k;
        uV(i) = Vt(e, k);
    end
end
end

function [plan, M] = local_build(tag, c, todo, withFinal)
% The phases of one kit run over the units todo (all units when empty) and M:
% kind, seed, utype / uep / uk / uV per unit of the full tag, todo, final, and
% role / episode / unit / x1 / x2 per phase. x1: bias of the hold (NaN for
% checks and the prepare); x2: index of the hold within its role and unit (NaN
% for checks). withFinal: append the final read hold and check (only the kit
% run that holds the last unit of the tag). No limit check (local_plan).
local_cfgchk(c);
[Vt, seed] = local_order(tag, c);
[ut, ue, uk, uV] = local_units(c, Vt);
if isempty(todo); todo = 1:numel(ut); end
assert(all(todo >= 1 & todo <= numel(ut) & todo == round(todo)) && all(diff(todo) > 0), ...
       'pbit_r4c5_stage15:Todo', 'todo: increasing unit indices of the tag.');
chk = struct('type', 'check');
L = struct('P', {{}}, 'R', {{}}, 'E', [], 'U', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
for u = todo
    e = ue(u);
    if ut(u) == 'R'
        for j = 1:c.rst.n                   % optional fast RESET (none when rst.n = 0)
            L = local_add(L, local_hold(-c.rst.V, c.rst.s), 'rrst', e, u, round(-c.rst.V, 3), j);
            L = local_add(L, chk, 'check', e, u, NaN, NaN);
        end
        pr = struct('type', 'prepare', 'biases_V', round(c.R.V, 3), 'r_lo_Ohm', c.R.lo, 'r_hi_Ohm', c.R.hi, ...
                    'hold_s', c.R.hold_s, 'hold_stop_ohm', c.R.stop_ohm, 'settle_s', c.R.settle_s);
        L = local_add(L, pr, 'rprep', e, u, NaN, 1);
        L = local_add(L, local_hold(-0.01, c.R.rhold_s), 'rrh', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
    else
        L = local_add(L, local_hold(uV(u), c.test.s), 'test', e, u, round(uV(u), 3), 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
        L = local_add(L, local_hold(-0.01, c.rhold1_s), 'rhold1', e, u, -0.01, 1);
        L = local_add(L, chk, 'check', e, u, NaN, NaN);
    end
end
if withFinal
    L = local_add(L, local_hold(-0.01, c.final_s), 'final', 0, 0, -0.01, 1);
    L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
end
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
M = struct('tag', tag, 'kind', 'rverify', 'k', NaN, 'seed', seed);
M.utype = ut;
M.uep = ue;
M.uk = uk;
M.uV = uV;
M.todo = todo;
M.final = logical(withFinal);
M.roles = L.R;
M.ep = L.E;
M.un = L.U;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
end

function [plan, M] = local_plan(tag, c, todo, withFinal)
% LOCAL_BUILD, then the stage 15 limits (local_chk15).
[plan, M] = local_build(tag, c, todo, withFinal);
local_chk15(plan, M);
end

function n = local_chunk(tag, c, todo, cap)
% Units of todo (from its start) for the next kit run: the longest prefix that
% ends at an episode boundary (the unit after it, if any, is an R-verify) and
% whose kit estimate is at most cap s (the final hold counted only when the
% prefix ends with the last unit of the tag); 0 when no such prefix fits.
[~, Mf] = local_build(tag, c, [], true);
nU = numel(Mf.utype);
n = 0;
for j = 1:numel(todo)
    if j < numel(todo) && Mf.utype(todo(j + 1)) ~= 'R'; continue; end
    pl = local_build(tag, c, todo(1:j), todo(j) == nU);
    if local_kit_est(pl.phases) <= cap
        n = j;
    else
        break;
    end
end
end

function [nc, Mf, estc, cmax] = local_chunks(tag, c)
% Splits the full run tag into kit runs at the full budget (what the runner
% does when every kit run reaches its goal and the tag time does not bite) and
% checks every chunk plan (local_plan). nc: units per chunk; estc: kit
% estimates [s]; cmax: highest ceiling [V].
[~, Mf] = local_build(tag, c, [], true);
nU = numel(Mf.utype);
todo = 1:nU;
nc = zeros(1, 0);
estc = zeros(1, 0);
cmax = 0;
while ~isempty(todo)
    n = local_chunk(tag, c, todo, c.budget_s);
    assert(n >= 1, 'pbit_r4c5_stage15:Chunk', 'Plan %s: no episode fits in the budget of %g s.', tag, c.budget_s);
    pl = local_plan(tag, c, todo(1:n), todo(n) == nU);
    nc(end + 1) = n; %#ok<AGROW>
    estc(end + 1) = local_kit_est(pl.phases); %#ok<AGROW>
    cmax = max(cmax, pl.ceiling_V);
    todo = todo(n + 1:end);
end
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

function local_chk15(plan, M)
% Limits of stage 15: check / hold / prepare phases only; |V| <= 1.70 V (above
% 1.30 V only in the prepare of the R-verify); a hold is a read hold (-0.01 V,
% 2 to 180 s) or a bias hold (0.50 <= |V| <= 1.30 V, 2 to 20 s); a prepare
% steps negative biases -0.50 to -1.70 V with non-decreasing |V| and holds of
% 2 to 20 s, a band with lo >= 20 Ohm, hi <= 10000 Ohm and hi > lo, and
% hold_stop_ohm NaN or 8 to 200 Ohm; kit estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.70 + 1e-9, 'pbit_r4c5_stage15:Ceiling', [w 'ceiling above 1.70 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 180, 'pbit_r4c5_stage15:Hold', [w 'read hold 2 to 180 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage15:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'prepare'
            b = p.biases_V;
            assert(~isempty(b) && all(isfinite(b)) && all(b <= -0.50 + 1e-9) && all(b >= -1.70 - 1e-9) && ...
                   all(diff(abs(b)) >= -1e-9) && p.hold_s >= 2 && p.hold_s <= 20 && p.r_lo_Ohm >= 20 && ...
                   p.r_hi_Ohm <= 10000 && p.r_hi_Ohm > p.r_lo_Ohm && (isnan(p.hold_stop_ohm) || ...
                   (p.hold_stop_ohm >= 8 && p.hold_stop_ohm <= 200)), 'pbit_r4c5_stage15:Prepare', ...
                   [w 'prepare: biases -0.50 to -1.70 V with non-decreasing |V|, holds 2 to 20 s, band lo >= 20 ' ...
                    'and lo < hi <= 10000 Ohm, hold_stop_ohm NaN or 8 to 200 Ohm.']);
        case 'check'
        otherwise
            error('pbit_r4c5_stage15:Type', '%sphase type %s is not used in stage 15.', w, p.type);
    end
end
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage15:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stages 7 to 14).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage15:BadCal', 'c15Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage15:BadCal', 'c15Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage15:BadCal', 'c15Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage15:BadCal', ...
       'c15Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage15:BadCal', 'c15Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage15:BadCal', 'c15Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage15:BadCal', 'c15Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE15 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage15:Locked', 'instrument lock present: %s', lockFile);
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
