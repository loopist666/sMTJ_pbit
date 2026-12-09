% pbit_r4c5_stage7.m -- Stage 7 of the R4C5 campaign (spec table
% smtj_r4c5_stage7_spec_table.md): analog state map, no kit change (check /
% prepare / hold phases only). A sequence of runs (default 7d, 7c, 7b, 7a), each
% after a calibration run as in stage 5 (check, then c7Cal.n x [hold +c7Cal.V for
% c7Cal.s, check]; R_cal = median of the reads after the last three holds; the
% bands of the run = template x R_cal / c7Cal.ref). A read hold is a hold at
% -0.01 V (the read bias): R(t) at the read bias (retention, read noise).
%   7d train     open-loop pulse trains, no verify: per block (Vs, Vr) n_cyc x
%                [hold +Vs, check, hold -Vr, check]; the stationary distribution
%                of the reads after SET and after RESET per block (programmable
%                stable distributions; block 5 repeats block 1)
%   7c levels    per cycle: SET-verify, fix, SET-verify 2, write -|V| (|V| 0: a
%                read hold of the same length), check, read hold, check; levels
%                in random blocks (multi-level write, retention, read noise)
%   7b duration  per cycle: SET-verify, fix, SET-verify 2, write -|V| for d s,
%                check; (|V|, d) in random blocks (RESET kinetics)
%   7a stair     SET-verify, read hold, then n_loops x [RESET staircase up
%                (n_rep holds per |V|, check after each), RESET back, read hold,
%                SET staircase up, SET back, read hold] (cumulative or saturating,
%                fixed points, one- or two-sided, loop 2 vs loop 1)
% Stops inside each run (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends it early; a prepare
% that misses its band after its last bias (not_ready) ends that run (the next
% run starts with its own calibration and recovery prepare). A kit stop, an
% error, an R_cal out of range or a not_ready recovery prepare ends the
% sequence. Exploration mode (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c7Mode     'sim' (default): PbitSimDevice stand-in, temporary folders;
%              'real': the 4200A, only after the spec table
%   c7Runs     cell of run tags in order (default {'7d', '7c', '7b', '7a'})
%   c7Cfg      run settings (default local_cfg())
%   c7Cal      calibration: struct on / V / n / s / ref / kmin / kmax; default
%              on, +1.20 V, 4 holds of 3 s, ref 36.5 Ohm, kmin 0.70, kmax 3.00
%   c7SimRlow  sim only: R_low of the stand-in [Ohm] (default 36)
%   c7SimV50   sim only: V50 of the stand-in [V] (default 1.00)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'ana', 's7'));
if ~exist('c7Mode', 'var'); c7Mode = 'sim'; end
if ~exist('c7Runs', 'var'); c7Runs = {'7d', '7c', '7b', '7a'}; end
if ~exist('c7Cfg', 'var'); c7Cfg = local_cfg(); end
if ~exist('c7Cal', 'var'); c7Cal = struct('on', true, 'V', 1.20, 'n', 4, 's', 3, 'ref', 36.5, 'kmin', 0.70, 'kmax', 3.00); end
if ~exist('c7SimRlow', 'var'); c7SimRlow = 36; end
if ~exist('c7SimV50', 'var'); c7SimV50 = 1.00; end
assert(any(strcmp(c7Mode, {'sim', 'real'})), 'pbit_r4c5_stage7:Mode', 'c7Mode must be ''sim'' or ''real''.');
assert(iscellstr(c7Runs) && ~isempty(c7Runs) && all(ismember(c7Runs, {'7a', '7b', '7c', '7d'})), ...
       'pbit_r4c5_stage7:Runs', 'c7Runs is a cell of ''7a'' / ''7b'' / ''7c'' / ''7d''.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c7Runs);
calPlan = local_cal_plan(c7Cal);
if c7Cal.on; kTry = [c7Cal.kmin, c7Cal.kmax]; else; kTry = 1; end
for r = 1:nRun                              % every plan is built (and checked) before any bias, at both scale ends
    for kk = kTry
        local_plan(c7Runs{r}, c7Cfg, kk);
    end
end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
fprintf('STAGE7 mode %s, runs %s, start %s\n', c7Mode, strjoin(c7Runs, ' '), char(datetime('now')));
if c7Cal.on
    fprintf(['STAGE7 calibration before every run: check + %d x [hold %+.2f V %g s, check]; R_cal = median of the ' ...
             'last 3 reads; bands = template x R_cal / %g Ohm; allowed R_cal %.1f..%.1f Ohm; kit estimate %.0f s\n'], ...
            c7Cal.n, c7Cal.V, c7Cal.s, c7Cal.ref, c7Cal.kmin * c7Cal.ref, c7Cal.kmax * c7Cal.ref, ...
            local_kit_est(calPlan.phases));
end
b = c7Cfg.band;
fprintf('STAGE7 template bands: verify [%g, %g] Ohm, recovery [1, %g] Ohm (for R_cal = %g Ohm)\n', b.lo, b.hi, ...
        b.rec_hi, c7Cal.ref);
for r = 1:nRun
    [pl, Mr] = local_plan(c7Runs{r}, c7Cfg, 1);
    fprintf('STAGE7 plan %s (%s): %d phases, %d holds, ceiling %.2f V, budget %d s, kit estimate %.0f s (template bands)\n', ...
            c7Runs{r}, Mr.kind, numel(pl.phases), sum(strcmp(cellfun(@(p) p.type, pl.phases, 'UniformOutput', false), ...
            'hold')), pl.ceiling_V, pl.budget_s, local_kit_est(pl.phases));
end
fprintf('STAGE7 kit: %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'));
fprintf('STAGE7 analysis: %s\n', which('s7_analyze'));
outBase = fullfile(S, 'hw', 's7_out');
if ~exist(outBase, 'dir'); mkdir(outBase); end
summ = {};
calR = NaN(1, nRun);
for r = 1:nRun
    tag = c7Runs{r};
    % Simulator stand-in (sim only): the stage 4c / 5 model.
    bip = struct('polarity', -1, 'R_low_Ohm', c7SimRlow, 'ratio', 1.6, 'V50_V', c7SimV50, 'W_V', 0.010, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 90 + r);
    k7 = 1;
    if c7Cal.on
        [calR(r), cOut] = local_cal_run(calPlan, c7Cal, c7Mode, lockFile, bip, tag);
        if ~strcmp(cOut.status, 'completed') || startsWith(cOut.reason, 'stop criterion')
            fprintf('STAGE7 calibration %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', ...
                    tag, cOut.status, cOut.reason);
            summ{end + 1} = sprintf('STOP calibration %s: status %s, %s', tag, cOut.status, cOut.reason); %#ok<SAGROW>
            break;
        end
        if ~(calR(r) >= c7Cal.kmin * c7Cal.ref && calR(r) <= c7Cal.kmax * c7Cal.ref)
            fprintf('STAGE7 calibration %s: R_cal %.4g Ohm is outside %.1f..%.1f Ohm; the sequence ends.\n', tag, ...
                    calR(r), c7Cal.kmin * c7Cal.ref, c7Cal.kmax * c7Cal.ref);
            summ{end + 1} = sprintf('STOP calibration %s: R_cal %.4g Ohm out of range', tag, calR(r)); %#ok<SAGROW>
            break;
        end
        k7 = calR(r) / c7Cal.ref;
    end
    [plan, M] = local_plan(tag, c7Cfg, k7);
    summ{end + 1} = sprintf('CAL %s: R_cal %.4g Ohm, scale %.3f, band [%g, %g] Ohm, recovery band [1, %g] Ohm', ...
                            tag, calR(r), k7, M.lo, M.hi, M.rec_hi); %#ok<SAGROW>
    fprintf('\nSTAGE7 run %s (%s) start %s: scale %.3f, band [%g, %g] Ohm, recovery [1, %g] Ohm, kit estimate %.0f s\n', ...
            tag, M.kind, char(datetime('now')), k7, M.lo, M.hi, M.rec_hi, local_kit_est(plan.phases));
    if strcmp(c7Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage7:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    else
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    lastOc = '';
    lastRole = '';
    if ~isempty(out.phases)
        lastOc = out.phases(end).outcome;
        lastRole = M.roles{min(out.phases(end).index, numel(M.roles))};
        fprintf('RESULT %s last phase %d of %d (%s, role %s): %s\n', tag, out.phases(end).index, numel(plan.phases), ...
                out.phases(end).type, lastRole, lastOc);
    end
    M.mode = c7Mode;
    M.run_dir = out.run_dir;
    M.dataset_dir = out.dataset_dir;
    M.status = out.status;
    M.reason = out.reason;
    M.R_cal = calR(r);
    try
        fid = fopen(fullfile(outBase, sprintf('meta_%s_%s_%s.json', c7Mode, tag, stamp)), 'w');
        fprintf(fid, '%s', jsonencode(M, 'PrettyPrint', true));
        fclose(fid);
    catch ex
        fprintf('META %s failed: %s\n', tag, ex.message);
    end
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = fullfile(outBase, sprintf('%s_%s_%s', c7Mode, tag, stamp));
        try
            A = s7_analyze(out.run_dir, M, oDir);
            for j = 1:numel(A.lines)
                fprintf('A7 %s %s\n', tag, A.lines{j});
            end
            summ = [summ, strcat({[tag ' ']}, A.summary)]; %#ok<AGROW>
            if ~isempty(A.png) && ~isempty(out.dataset_dir) && isfolder(out.dataset_dir)
                copyfile(A.png, out.dataset_dir);
            end
            fprintf('RESULT %s report=%s\n', tag, A.png);
        catch ex
            fprintf('A7 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE7 %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif strcmp(lastRole, 'rec') && ~strcmp(lastOc, 'ready')
        fprintf('STAGE7 %s: the recovery prepare ended %s; the sequence ends.\n', tag, lastOc);
        summ{end + 1} = sprintf('STOP %s: recovery prepare %s (%s)', tag, lastOc, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s (last role %s: %s)', tag, out.reason, ...
                                lastRole, lastOc); %#ok<SAGROW>
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE7 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function c = local_cfg()
% Default settings. Bands are templates for R_cal = c7Cal.ref (stage 5: 5a / 5a2).
c.band = struct('lo', 34, 'hi', 40, 'rec_hi', 45);
c.rec = struct('V', [1.20 1.20 1.25 1.25 1.30 1.30], 's', 5);
c.set = struct('V', [1.15 1.20 1.25 1.30], 's', 3);
c.fix = struct('V', [-1.00 -1.15 -1.30], 's', 2);
c.set2 = struct('V', [1.20 1.30], 's', 3);
c.train = struct('pairs', [1.15 1.14; 1.15 1.06; 1.15 1.22; 1.25 1.14; 1.15 1.14], 'n_cyc', 20, 's', 2);
c.levels = struct('V', [0 1.06 1.12 1.18 1.24 1.30], 'n_rep', 3, 's', 2, 'rhold_s', 30);
c.duration = struct('V', [1.02 1.18], 'd', [2 4 8 16], 'n_rep', 3);
c.stair = struct('reset_up', [0.90 0.98 1.06 1.10 1.14 1.18 1.22 1.26 1.30], 'reset_back', [1.10 0.98], ...
                 'set_up', [0.90 0.95 1.00 1.05 1.10 1.15 1.20 1.25 1.30], 'set_back', [1.10 1.00], ...
                 'n_rep', 4, 'n_loops', 2, 's', 2, 'rhold_s', 20, 'rhold0_s', 10);
c.budget_s = 3000;
end

function [plan, M] = local_plan(tag, c, k)
% The phases of run tag with the bands scaled by k, and M: kind, role / block /
% cycle / x1 / x2 per phase, the scaled bands. x1 / x2: train Vs / Vr, levels
% |V| / NaN, duration |V| / d, stair signed V / segment (1 RESET up, 2 RESET
% back, 3 SET up, 4 SET back); block: train block, stair loop.
lo = round(c.band.lo * k, 1);
hi = round(c.band.hi * k, 1);
rhi = round(c.band.rec_hi * k, 1);
chk = struct('type', 'check');
pRec = local_prep(c.rec.V, 1, rhi, c.rec.s);
pSet = local_prep(c.set.V, 1, hi, c.set.s);
pFix = local_prep(c.fix.V, lo, 1e5, c.fix.s);
pSet2 = local_prep(c.set2.V, 1, hi, c.set2.s);
L = struct('P', {{}}, 'R', {{}}, 'B', [], 'C', [], 'X1', [], 'X2', []);
L = local_add(L, chk, 'check', 0, 0, NaN, NaN);
L = local_add(L, pRec, 'rec', 0, 0, NaN, NaN);
switch tag
    case '7d'
        kind = 'train';
        q = c.train;
        L = local_add(L, pSet, 'set', 0, 0, NaN, NaN);
        for bb = 1:size(q.pairs, 1)
            for cy = 1:q.n_cyc
                L = local_add(L, local_hold(q.pairs(bb, 1), q.s), 'trainS', bb, cy, q.pairs(bb, 1), q.pairs(bb, 2));
                L = local_add(L, chk, 'check', bb, cy, q.pairs(bb, 1), q.pairs(bb, 2));
                L = local_add(L, local_hold(-q.pairs(bb, 2), q.s), 'trainR', bb, cy, q.pairs(bb, 1), q.pairs(bb, 2));
                L = local_add(L, chk, 'check', bb, cy, q.pairs(bb, 1), q.pairs(bb, 2));
            end
        end
    case '7c'
        kind = 'levels';
        q = c.levels;
        v = local_blocks(q.V, q.n_rep, 72);
        for cy = 1:numel(v)
            L = local_add(L, pSet, 'set', 0, cy, v(cy), NaN);
            L = local_add(L, pFix, 'fix', 0, cy, v(cy), NaN);
            L = local_add(L, pSet2, 'set2', 0, cy, v(cy), NaN);
            if v(cy) == 0
                L = local_add(L, local_hold(-0.01, q.s), 'att', 0, cy, 0, NaN);
            else
                L = local_add(L, local_hold(-v(cy), q.s), 'att', 0, cy, v(cy), NaN);
            end
            L = local_add(L, chk, 'check', 0, cy, v(cy), NaN);
            L = local_add(L, local_hold(-0.01, q.rhold_s), 'rhold', 0, cy, v(cy), NaN);
            L = local_add(L, chk, 'check', 0, cy, v(cy), NaN);
        end
    case '7b'
        kind = 'duration';
        q = c.duration;
        [VV, DD] = ndgrid(q.V, q.d);
        cmb = [VV(:), DD(:)];
        idx = local_blocks(1:size(cmb, 1), q.n_rep, 73);
        for cy = 1:numel(idx)
            Vq = cmb(idx(cy), 1);
            d = cmb(idx(cy), 2);
            L = local_add(L, pSet, 'set', 0, cy, Vq, d);
            L = local_add(L, pFix, 'fix', 0, cy, Vq, d);
            L = local_add(L, pSet2, 'set2', 0, cy, Vq, d);
            L = local_add(L, local_hold(-Vq, d), 'att', 0, cy, Vq, d);
            L = local_add(L, chk, 'check', 0, cy, Vq, d);
        end
    case '7a'
        kind = 'stair';
        q = c.stair;
        L = local_add(L, pSet, 'set', 0, 0, NaN, NaN);
        L = local_add(L, local_hold(-0.01, q.rhold0_s), 'rhold', 0, 0, NaN, 0);
        L = local_add(L, chk, 'check', 0, 0, NaN, 0);
        segs = {-q.reset_up, -q.reset_back, q.set_up, q.set_back};
        for lp = 1:q.n_loops
            for g = 1:4
                for Vq = segs{g}
                    for rr = 1:q.n_rep
                        L = local_add(L, local_hold(Vq, q.s), 'stair', lp, rr, Vq, g);
                        L = local_add(L, chk, 'check', lp, rr, Vq, g);
                    end
                end
                if g == 2 || g == 4
                    L = local_add(L, local_hold(-0.01, q.rhold_s), 'rhold', lp, 0, NaN, g);
                    L = local_add(L, chk, 'check', lp, 0, NaN, g);
                end
            end
        end
    otherwise
        error('pbit_r4c5_stage7:Tag', 'Unknown run tag %s.', tag);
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
M = struct('tag', tag, 'kind', kind, 'k', k, 'lo', lo, 'hi', hi, 'rec_hi', rhi);
M.roles = L.R;
M.blk = L.B;
M.cyc = L.C;
M.x1 = L.X1;
M.x2 = L.X2;
M.cfg = c;
local_chk7(plan, M);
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

function p = local_prep(V, lo, hi, s)
p = struct('type', 'prepare', 'biases_V', round(V, 3), 'r_lo_Ohm', lo, 'r_hi_Ohm', hi, 'hold_s', s, 'settle_s', 0.5);
end

function local_chk7(plan, M)
% Limits of the stage 7 table: |V| <= 1.30 V; a hold is a read hold (-0.01 V,
% 2 to 60 s) or a bias hold (0.50 <= |V| <= 1.30 V, 2 to 20 s); a prepare is
% all positive (+0.60 to +1.30 V) or all negative (-1.30 to -0.50 V), 2 to 10 s
% per step; bands 10 <= lo < hi <= 200 Ohm, recovery hi 20 to 200 Ohm; kit
% estimate <= 3240 s.
w = sprintf('Plan %s: ', M.tag);
assert(plan.ceiling_V <= 1.30 + 1e-9, 'pbit_r4c5_stage7:Ceiling', [w 'ceiling above 1.30 V.']);
for i = 1:numel(plan.phases)
    p = plan.phases{i};
    switch p.type
        case 'hold'
            if abs(p.V_V + 0.01) < 1e-9
                assert(p.duration_s >= 2 && p.duration_s <= 60, 'pbit_r4c5_stage7:Hold', [w 'read hold 2 to 60 s.']);
            else
                assert(abs(p.V_V) >= 0.50 - 1e-9 && abs(p.V_V) <= 1.30 + 1e-9 && p.duration_s >= 2 && ...
                       p.duration_s <= 20, 'pbit_r4c5_stage7:Hold', [w 'bias hold 0.50 to 1.30 V, 2 to 20 s.']);
            end
        case 'prepare'
            v = p.biases_V;
            assert((all(v >= 0.60 - 1e-9) && all(v <= 1.30 + 1e-9)) || (all(v <= -0.50 + 1e-9) && ...
                   all(v >= -1.30 - 1e-9)), 'pbit_r4c5_stage7:Prep', [w 'prepare biases +0.60..+1.30 or -1.30..-0.50 V.']);
            assert(p.hold_s >= 2 && p.hold_s <= 10, 'pbit_r4c5_stage7:Prep', [w 'prepare steps 2 to 10 s.']);
        case 'check'
        otherwise
            error('pbit_r4c5_stage7:Type', '%sphase type %s is not used in stage 7.', w, p.type);
    end
end
assert(M.lo >= 10 && M.lo < M.hi && M.hi <= 200 && M.rec_hi >= 20 && M.rec_hi <= 200, 'pbit_r4c5_stage7:Band', ...
       [w 'need 10 <= lo < hi <= 200 Ohm and 20 <= recovery hi <= 200 Ohm.']);
est = local_kit_est(plan.phases);
assert(est <= 0.9 * 3600, 'pbit_r4c5_stage7:TooLong', '%skit estimate %.0f s is above 3240 s.', w, est);
end

function plan = local_cal_plan(cal)
% Calibration plan: check, then cal.n x [hold +cal.V for cal.s, check] (as stage 5).
assert(isstruct(cal) && isscalar(cal) && all(isfield(cal, {'on', 'V', 'n', 's', 'ref', 'kmin', 'kmax'})), ...
       'pbit_r4c5_stage7:BadCal', 'c7Cal is a struct with on / V / n / s / ref / kmin / kmax.');
num = @(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(isscalar(cal.on) && (islogical(cal.on) || (num(cal.on) && any(cal.on == [0 1]))), ...
       'pbit_r4c5_stage7:BadCal', 'c7Cal.on is true or false.');
assert(num(cal.V) && cal.V >= 0.60 && cal.V <= 1.30, 'pbit_r4c5_stage7:BadCal', 'c7Cal.V: +0.60 to +1.30 V.');
assert(num(cal.n) && cal.n == round(cal.n) && cal.n >= 3 && cal.n <= 8, 'pbit_r4c5_stage7:BadCal', ...
       'c7Cal.n: 3 to 8 holds.');
assert(num(cal.s) && cal.s >= 2 && cal.s <= 10, 'pbit_r4c5_stage7:BadCal', 'c7Cal.s: 2 to 10 s.');
assert(num(cal.ref) && cal.ref >= 20 && cal.ref <= 100, 'pbit_r4c5_stage7:BadCal', 'c7Cal.ref: 20 to 100 Ohm.');
assert(num(cal.kmin) && num(cal.kmax) && cal.kmin >= 0.5 && cal.kmin < 1 && cal.kmax > 1 && cal.kmax <= 3, ...
       'pbit_r4c5_stage7:BadCal', 'c7Cal: 0.5 <= kmin < 1 < kmax <= 3.');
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
fprintf('\nSTAGE7 calibration %s start %s\n', tag, char(datetime('now')));
if strcmp(mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage7:Locked', 'instrument lock present: %s', lockFile);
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

function v = local_blocks(vals, nBlocks, seed)
% nBlocks blocks, each a random order of vals (fixed seed, global generator untouched).
rs = RandStream('mt19937ar', 'Seed', seed);
v = zeros(1, 0);
for b = 1:nBlocks
    v = [v, vals(randperm(rs, numel(vals)))]; %#ok<AGROW>
end
end
