function plan = pbit_r4c5_plans(name, opts)
%PBIT_R4C5_PLANS  Plans of the R4C5 p-bit spec tables (cell 018S R4C5).
%
%   plan = PBIT_R4C5_PLANS(name)
%   plan = PBIT_R4C5_PLANS('map', struct('center_V', V))
%   plan = PBIT_R4C5_PLANS('map', struct('center_V', V, 'min_rel_step', s))
%   plan = PBIT_R4C5_PLANS('pv', struct('set_V', V))
%   plan = PBIT_R4C5_PLANS('pv', struct('set_V', V, 'v_list', L, 'n_per', n))
%   plan = PBIT_R4C5_PLANS('ising', struct('V50_V', V50, 'w_V', w, ...))
%
%   opts fields: center_V (map only, required); min_rel_step (map only,
%   optional, 0.002 to 0.5): the smallest relative step the run's telegraph
%   detector (PBIT_LEVELS, plan.detector) takes as switching, default 0.10.
%   Set it to about half the step the survey found when that step is below
%   10 % (a small RTN). set_V (pv: required, ising: default +0.90 V; +0.60
%   to +1.20 V): the SET bias that preconditions every attempt. pv only:
%   v_list (default 0.70:0.10:1.30; 3 to 13 distinct |V| from 0.30 to 1.50 V,
%   rounded to 1 mV) and n_per (default 10, integer 4 to 20): the RESET
%   attempt levels and the attempts per level. ising only:
%   V50_V and w_V (required; the logistic P_RESET(|V|) = 1 / (1 + exp(-(|V|
%   - V50_V) / w_V)) of a pv fit, v_lo <= V50_V <= v_hi, 0.005 <= w_V <=
%   0.5), beta (default 1, 0 to 3), n_sweeps (default 40, integer 1 to 200),
%   problem (default 'aba'; see below), r_pre_max_Ohm (default NaN: no
%   limit; else an update whose read after the SET is above it keeps the
%   spin, valid 0), v_lo and v_hi (default 0.70 and 1.30 V, 0.30 <= v_lo <
%   v_hi <= 1.50: the attempt |V| range). pv and ising: pre_V (default none;
%   -1.50 to -0.50 V) and pre_s (default 2 when pre_V is set; 1 to 10 s): a
%   pre-RESET hold at pre_V for pre_s, with a check after it, before every
%   SET hold (stage 4c: every SET then starts from the same written-up
%   state). Any other field is an error.
%
%   Plans (run with run_pbit_plan(@device_018S_R4C5_pbit, mode, plan, 0.105);
%   each plan sets its own ceiling, at most the 2 V the user allowed on
%   2026-12-08 18:31):
%       'small'     ceiling 0.30 V. Check; holds at -0.05, +0.05, -0.10,
%                   +0.10 V, 30 s each, with a check (contact -10 mV + read
%                   -10 mV) after each. About 2.5 min.
%       'survey'    ceiling 0.30 V. Check; holds at -0.05, +0.05, -0.10,
%                   +0.10, ... -0.30, +0.30 V (signs interleaved, |V|
%                   rising), 60 s each, a check after each; then a return
%                   pass at -0.05 and +0.05 V (30 s each, a check after
%                   each). About 14 min.
%       'survey_hi' ceiling 2.00 V (run after 'survey'). Check; holds at
%                   -0.35, +0.35, -0.40, +0.40, ... -0.80, +0.80 V (0.05 V
%                   steps), then -0.9, +0.9, ... -2.0, +2.0 V (0.1 V steps),
%                   30 s each, a check after each; then the return pass at
%                   -0.05 and +0.05 V (30 s each, a check after each). About
%                   27 min.
%       'map'       (stage 2, only after a survey found switching near
%                   center_V) check; map rounds at center_V + [-0.02 -0.01 0
%                   0.01 0.02] V, 30 s per hold, 3 rounds, recentering on the
%                   fitted V50 by at most 5 mV per round and 15 mV in total;
%                   then a 300 s hold at the fitted V50 (inside center_V +-
%                   0.035 V); a final check. |center_V| must be at most
%                   1.96 V; the ceiling is |center_V| + 0.04 V (5 mV above
%                   the largest bias the map can reach), at most 2.00 V.
%                   About 14 min.
%       'cyc'       (stage 3a, bipolar write cycles; the cell RESETs to high
%                   R at negative bias and SETs to low R at positive bias)
%                   ceiling 1.20 V. Check; 10 x [RESET hold -1.20 V 10 s,
%                   check, SET hold +1.00 V 10 s, check]. About 4 min (kit
%                   estimate 5 min).
%       'mlw'       (stage 3b, multi-level SET) ceiling 1.30 V. Check; 16 x
%                   [RESET hold -1.30 V 10 s, check, SET hold V_k 10 s,
%                   check], V_k = 4 blocks, each a random order of +0.90,
%                   +1.00, +1.10 and +1.20 V (fixed seed 31: the same order
%                   on every call). About 6 min (kit estimate 8 min).
%       'pv'        (stage 3c, write p-bit) ceiling max(1.30 V, set_V, the
%                   largest |V| of v_list). Check; 70 x [SET hold set_V 5 s,
%                   check, RESET attempt V_r 2 s, check], V_r = 10 blocks,
%                   each a random order of -0.70, -0.80, ..., -1.30 V (fixed
%                   seed 41: the same order for every set_V; 10 per |V|, so
%                   that a V50 shift of about 0.15 V between two runs is
%                   found). About 10 min (kit estimate 20 min). With v_list /
%                   n_per: n_per blocks, each a random order of -v_list
%                   (same seed). With pre_V: every attempt is [pre-RESET
%                   hold pre_V pre_s, check, SET hold set_V 5 s, check,
%                   RESET attempt V_r 2 s, check]; the ceiling also covers
%                   |pre_V|; analyse with PBIT_WRITE_REPORT pv_attempts
%                   'after_set' (the attempts are the negative holds right
%                   after a SET hold).
%       'ising'     (stage 4, time-multiplexed Ising network on the one
%                   cell) ceiling max(v_hi, set_V). Check; then per block a
%                   gibbs phase (RUN_PBIT_TEST) and a check. Every update of
%                   spin i is [SET hold set_V 5 s, check, RESET attempt at
%                   -|V| 2 s, check], |V| = V50_V + 2 beta w_V I_i clipped to
%                   [v_lo, v_hi] and rounded to 1 mV, I_i = h_i + sum_j J_ij
%                   m_j; m_i = +1 when the read rose by more than 15 %.
%                   Sequential order, random start (fixed seed 51). problem:
%                   'aba' blocks F1, AF, F2 (2 spins, J = [0 1; 1 0], then
%                   J = [0 -1; -1 0], then J = [0 1; 1 0] again, h = 0), 'f'
%                   one block F, 'af' one block AF, 'and3' one block AND (3
%                   spins, J = [0 -1 2; -1 0 2; 2 2 0], h = [1 1 -2]: spin 3
%                   = spin 1 AND spin 2 in the ground states). 'aba' with 40
%                   sweeps: 240 updates, about 38 min (kit estimate 44 min).
%                   With pre_V every update starts with [pre-RESET hold
%                   pre_V pre_s, check] (gibbs pre_V / pre_s of
%                   RUN_PBIT_TEST): about 12.6 s an update, so 'aba' needs
%                   n_sweeps <= 35.
%                   budget_s = min(1.5 x the estimate + 120 s, 3200 s); a
%                   plan whose estimate is above 3200 s is refused.
%   Common fields: stop_after_hits 50, short_ohm 8, short_points 3, open_ohm
%   1e6, open_s 5, budget_s = 1.5 x the estimate + 120 s. There is no stop on
%   a resistance jump: a level change is data. Above 0.84 V (105 mA x 8 Ohm)
%   a drop to near 8 Ohm meets the compliance first; V/I at the compliance is
%   then above 8 Ohm, so the short rule cannot act there and 50 compliance
%   hits in a row (about 4 s) end the run.
%
%   See also RUN_PBIT_PLAN, RUN_PBIT_TEST, PBIT_NOISE_SURVEY.

if nargin < 2; opts = struct(); end
name = validatestring(name, {'small', 'survey', 'survey_hi', 'map', 'cyc', 'mlw', 'pv', 'ising'});
assert(isstruct(opts) && isscalar(opts), 'pbit_r4c5_plans:BadOpts', 'opts must be a scalar struct.');
isingOpts = {'V50_V', 'w_V', 'beta', 'n_sweeps', 'problem', 'r_pre_max_Ohm', 'v_lo', 'v_hi'};
bad = setdiff(fieldnames(opts), [{'center_V', 'min_rel_step', 'set_V', 'v_list', 'n_per', 'pre_V', 'pre_s'}, ...
                                 isingOpts]);
assert(isempty(bad), 'pbit_r4c5_plans:UnknownOption', 'Unknown option "%s".', strjoin(bad(:).', '", "'));
assert(~isfield(opts, 'set_V') || any(strcmp(name, {'pv', 'ising'})), 'pbit_r4c5_plans:SetVPvOnly', ...
       'set_V is a pv or ising option.');
pre = local_pre(opts, name);
assert(~(isfield(opts, 'v_list') || isfield(opts, 'n_per')) || strcmp(name, 'pv'), ...
       'pbit_r4c5_plans:PvOnly', 'v_list and n_per are pv options.');
used = intersect(fieldnames(opts), isingOpts);
assert(isempty(used) || strcmp(name, 'ising'), 'pbit_r4c5_plans:IsingOnly', ...
       'Option "%s" is an ising option.', strjoin(used(:).', '", "'));
detector = struct();
if isfield(opts, 'min_rel_step')
    s = opts.min_rel_step;
    assert(strcmp(name, 'map'), 'pbit_r4c5_plans:MinStepMapOnly', ...
           'min_rel_step is a map option (the small and survey holds have fixed durations).');
    assert(isnumeric(s) && isscalar(s) && isfinite(s) && s >= 0.002 && s <= 0.5, ...
           'pbit_r4c5_plans:BadMinStep', 'min_rel_step must be a number from 0.002 to 0.5.');
    detector.min_rel_step = double(s);
end
chk = struct('type', 'check');
ceilV = 0.30;
switch name
    case 'small'
        ph = {chk};
        for v = [-0.05 0.05 -0.10 0.10]
            ph = [ph, {local_hold(v, 30), chk}]; %#ok<AGROW>
        end
        label = 'noise';
    case 'survey'
        ph = {chk};
        for m = 0.05:0.05:0.30
            for s = [-1 1]
                ph = [ph, {local_hold(round(s * m, 3), 60), chk}]; %#ok<AGROW>
            end
        end
        ph = local_return(ph, chk);
        label = 'noise';
    case 'survey_hi'
        ph = {chk};
        for m = round([0.35:0.05:0.80, 0.90:0.10:2.00], 3)
            for s = [-1 1]
                ph = [ph, {local_hold(round(s * m, 3), 30), chk}]; %#ok<AGROW>
            end
        end
        ph = local_return(ph, chk);
        label = 'noise';
        ceilV = 2.00;
    case 'map'
        assert(isstruct(opts) && isfield(opts, 'center_V') && isscalar(opts.center_V) && ...
               isfinite(opts.center_V), 'pbit_r4c5_plans:NoCenter', ...
               'The map plan needs opts.center_V (the bias where the survey found switching).');
        c = opts.center_V;
        assert(abs(c) <= 1.96 + 1e-12, 'pbit_r4c5_plans:CenterTooHigh', ...
               '|center_V| = %.3f V is above 1.96 V: a recentered map could pass 2.00 V.', abs(c));
        ceilV = min(2.00, round(abs(c) + 0.04, 3));
        mp = struct('type', 'map', 'center_V', c, 'offsets_V', [-0.02 -0.01 0 0.01 0.02], ...
                    'hold_s', 30, 'n_rounds', 3, 'max_shift_V', 0.005, ...
                    'max_total_shift_V', 0.015, 'drift_dP', 0.3);
        hd = struct('type', 'hold', 'duration_s', 300, 'v_min', max(c - 0.035, -ceilV), ...
                    'v_max', min(c + 0.035, ceilV));
        ph = {chk, mp, hd, chk};
        label = 'pmap';
    case 'cyc'
        ph = {chk};
        for k = 1:10
            ph = [ph, {local_hold(-1.20, 10), chk, local_hold(1.00, 10), chk}]; %#ok<AGROW>
        end
        label = 'write';
        ceilV = 1.20;
    case 'mlw'
        ph = {chk};
        for v = local_blocks([0.90 1.00 1.10 1.20], 4, 31)
            ph = [ph, {local_hold(-1.30, 10), chk, local_hold(v, 10), chk}]; %#ok<AGROW>
        end
        label = 'write';
        ceilV = 1.30;
    case 'pv'
        assert(isfield(opts, 'set_V') && isnumeric(opts.set_V) && isscalar(opts.set_V) && ...
               isfinite(opts.set_V) && opts.set_V >= 0.60 - 1e-12 && opts.set_V <= 1.20 + 1e-12, ...
               'pbit_r4c5_plans:BadSetV', 'The pv plan needs opts.set_V from +0.60 to +1.20 V.');
        sv = round(double(opts.set_V), 3);
        vl = 0.70:0.10:1.30;
        if isfield(opts, 'v_list')
            vl = opts.v_list;
            assert(isnumeric(vl) && isreal(vl) && isvector(vl) && all(isfinite(vl)) && numel(vl) >= 3 && ...
                   numel(vl) <= 13 && all(vl >= 0.30 - 1e-12) && all(vl <= 1.50 + 1e-12), ...
                   'pbit_r4c5_plans:BadVList', 'v_list must hold 3 to 13 |V| values from 0.30 to 1.50 V.');
            vl = round(double(vl(:).'), 3);
            assert(numel(unique(vl)) == numel(vl), 'pbit_r4c5_plans:BadVList', ...
                   'v_list values must be distinct after rounding to 1 mV.');
        end
        np = 10;
        if isfield(opts, 'n_per')
            np = opts.n_per;
            assert(isnumeric(np) && isscalar(np) && isfinite(np) && np == round(np) && np >= 4 && np <= 20, ...
                   'pbit_r4c5_plans:BadNPer', 'n_per must be an integer from 4 to 20.');
            np = double(np);
        end
        ph = {chk};
        for v = local_blocks(-vl, np, 41)
            if ~isempty(pre)
                ph = [ph, {local_hold(pre.V, pre.s), chk}]; %#ok<AGROW>
            end
            ph = [ph, {local_hold(sv, 5), chk, local_hold(round(v, 3), 2), chk}]; %#ok<AGROW>
        end
        label = 'write';
        ceilV = round(max([1.30, sv, vl, abs(local_pre_v(pre))]), 3);
    case 'ising'
        q = local_ising_opts(opts);
        ph = {chk};
        for b = 1:numel(q.blocks)
            g = struct('type', 'gibbs', 'name', q.blocks(b).name, 'J', q.blocks(b).J, ...
                       'h', q.blocks(b).h, 'beta', q.beta, 'V50_V', q.V50_V, 'w_V', q.w_V, ...
                       'set_V', q.set_V, 'set_s', 5, 'reset_s', 2, 'reset_sign', -1, ...
                       'v_lo', q.v_lo, 'v_hi', q.v_hi, 'n_sweeps', q.n_sweeps, ...
                       'order', 'sequential', 'theta', 0.15, 'r_pre_max_Ohm', q.r_pre_max_Ohm);
            if ~isempty(pre)
                g.pre_V = pre.V;
                g.pre_s = pre.s;
            end
            ph = [ph, {g, chk}]; %#ok<AGROW>
        end
        label = 'ising';
        ceilV = round(max([q.v_hi, q.set_V, abs(local_pre_v(pre))]), 3);
end
plan = struct('ceiling_V', ceilV, 'label', label, 'stop_after_hits', 50, 'short_ohm', 8, ...
              'short_points', 3, 'open_ohm', 1e6, 'open_s', 5);
plan.phases = ph;
if ~isempty(fieldnames(detector)); plan.detector = detector; end
est = local_estimate(ph);
plan.budget_s = ceil(1.5 * est + 120);
if strcmp(name, 'ising')
    assert(est <= 3200, 'pbit_r4c5_plans:TooLong', ['The ising plan needs %.0f s (kit estimate), ' ...
           'above 3200 s: lower n_sweeps.'], est);
    plan.budget_s = min(plan.budget_s, 3200);
    plan.seed = 51;
end
end

function q = local_ising_opts(opts)
% Options of the ising plan with their defaults, checked.
q = struct('set_V', 0.90, 'beta', 1, 'n_sweeps', 40, 'problem', 'aba', 'r_pre_max_Ohm', NaN, ...
           'v_lo', 0.70, 'v_hi', 1.30, 'V50_V', NaN, 'w_V', NaN);
f = fieldnames(opts);
for k = 1:numel(f)
    q.(f{k}) = opts.(f{k});
end
num = @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x);
assert(isfield(opts, 'V50_V') && isfield(opts, 'w_V'), 'pbit_r4c5_plans:NoCalibration', ...
       'The ising plan needs opts.V50_V and opts.w_V (a pv fit of the cell).');
assert(num(q.v_lo) && num(q.v_hi) && q.v_lo >= 0.30 - 1e-12 && q.v_hi <= 1.50 + 1e-12 && q.v_lo < q.v_hi, ...
       'pbit_r4c5_plans:BadRange', 'v_lo and v_hi must satisfy 0.30 <= v_lo < v_hi <= 1.50 V.');
q.v_lo = round(double(q.v_lo), 3);
q.v_hi = round(double(q.v_hi), 3);
assert(num(q.V50_V) && q.V50_V >= q.v_lo - 1e-12 && q.V50_V <= q.v_hi + 1e-12, ...
       'pbit_r4c5_plans:BadV50', 'V50_V must be from v_lo = %.3f to v_hi = %.3f V.', q.v_lo, q.v_hi);
assert(num(q.w_V) && q.w_V >= 0.005 - 1e-12 && q.w_V <= 0.5 + 1e-12, 'pbit_r4c5_plans:BadW', ...
       'w_V must be from 0.005 to 0.5 V.');
assert(num(q.set_V) && q.set_V >= 0.60 - 1e-12 && q.set_V <= 1.20 + 1e-12, 'pbit_r4c5_plans:BadSetV', ...
       'set_V must be from +0.60 to +1.20 V.');
assert(num(q.beta) && q.beta >= 0 && q.beta <= 3, 'pbit_r4c5_plans:BadBeta', 'beta must be from 0 to 3.');
assert(num(q.n_sweeps) && q.n_sweeps >= 1 && q.n_sweeps <= 200 && q.n_sweeps == round(q.n_sweeps), ...
       'pbit_r4c5_plans:BadSweeps', 'n_sweeps must be an integer from 1 to 200.');
r = q.r_pre_max_Ohm;
assert(isnumeric(r) && isscalar(r) && (isnan(r) || (isfinite(r) && r > 0)), 'pbit_r4c5_plans:BadRpre', ...
       'r_pre_max_Ohm must be NaN or a positive number.');
q.problem = validatestring(q.problem, {'aba', 'f', 'af', 'and3'});
q.V50_V = round(double(q.V50_V), 4);
q.w_V = double(q.w_V);
q.set_V = round(double(q.set_V), 3);
q.beta = double(q.beta);
q.n_sweeps = double(q.n_sweeps);
q.r_pre_max_Ohm = double(r);
F = [0 1; 1 0];
switch q.problem
    case 'aba'
        q.blocks = struct('name', {'F1', 'AF', 'F2'}, 'J', {F, -F, F}, 'h', {[0 0], [0 0], [0 0]});
    case 'f'
        q.blocks = struct('name', {'F'}, 'J', {F}, 'h', {[0 0]});
    case 'af'
        q.blocks = struct('name', {'AF'}, 'J', {-F}, 'h', {[0 0]});
    case 'and3'
        q.blocks = struct('name', {'AND'}, 'J', {[0 -1 2; -1 0 2; 2 2 0]}, 'h', {[1 1 -2]});
end
end

function h = local_hold(v, dur)
h = struct('type', 'hold', 'V_V', v, 'duration_s', dur);
end

function pre = local_pre(opts, name)
% The pre-RESET option of the pv and ising plans: [] when off, else a struct
% with V (pre_V, -1.50 to -0.50 V, rounded to 1 mV) and s (pre_s, 1 to 10 s,
% default 2).
pre = [];
if ~isfield(opts, 'pre_V')
    assert(~isfield(opts, 'pre_s'), 'pbit_r4c5_plans:PreSWithoutV', 'pre_s needs pre_V.');
    return;
end
assert(any(strcmp(name, {'pv', 'ising'})), 'pbit_r4c5_plans:PrePvIsing', ...
       'pre_V and pre_s are pv or ising options.');
v = opts.pre_V;
assert(isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v >= -1.50 - 1e-12 && v <= -0.50 + 1e-12, ...
       'pbit_r4c5_plans:BadPreV', 'pre_V must be from -1.50 to -0.50 V (the RESET polarity).');
s = 2;
if isfield(opts, 'pre_s')
    s = opts.pre_s;
    assert(isnumeric(s) && isscalar(s) && isreal(s) && isfinite(s) && s >= 1 - 1e-12 && s <= 10 + 1e-12, ...
           'pbit_r4c5_plans:BadPreS', 'pre_s must be from 1 to 10 s.');
end
pre = struct('V', round(double(v), 3), 's', double(s));
end

function v = local_pre_v(pre)
% pre_V of a pre-RESET option, 0 when it is off.
v = 0;
if ~isempty(pre); v = pre.V; end
end

function v = local_blocks(vals, nBlocks, seed)
% nBlocks blocks, each a random order of vals; a fixed seed gives the same
% order on every call (the global generator is not touched).
rs = RandStream('mt19937ar', 'Seed', seed);
v = zeros(1, 0);
for b = 1:nBlocks
    v = [v, vals(randperm(rs, numel(vals)))]; %#ok<AGROW>
end
end

function ph = local_return(ph, chk)
% The return pass of the surveys: -0.05 and +0.05 V, 30 s each, a check after each.
for v = [-0.05 0.05]
    ph = [ph, {local_hold(v, 30), chk}]; %#ok<AGROW>
end
end

function est = local_estimate(ph)
% The same rule as RUN_PBIT_TEST: check 5 s, hold = duration, map = rounds x
% holds (plus the two center holds of drift_dP), gibbs = sweeps x spins x
% (set_s + reset_s + 4 s for the two checks, + pre_s + 2 s with pre_V), final
% read 2 s.
est = 2;
for k = 1:numel(ph)
    q = ph{k};
    switch q.type
        case 'check'
            est = est + 5;
        case 'hold'
            est = est + q.duration_s;
        case 'map'
            est = est + q.n_rounds * (numel(q.offsets_V) + 2 - any(q.offsets_V == 0)) * q.hold_s;
        case 'gibbs'
            u = q.set_s + q.reset_s + 4;
            if isfield(q, 'pre_V'); u = u + q.pre_s + 2; end
            est = est + q.n_sweeps * size(q.J, 1) * u;
    end
end
end
