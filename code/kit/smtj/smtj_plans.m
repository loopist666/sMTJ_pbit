function plan = smtj_plans(name, opts)
%SMTJ_PLANS  Named plans of the sMTJ p-bit spec table (018S R4C4).
%
%   plan  = SMTJ_PLANS(name) returns the plan struct of one named plan.
%   plan  = SMTJ_PLANS(name, opts) with opts.quick = true shortens the plan for
%           simulator rehearsals only (holds x 0.1, at least 3 s; n_rep / 5,
%           at least 3; sweeps / 10, at least 10). RUN_SMTJ refuses quick plans
%           in 'real' mode.
%   names = SMTJ_PLANS('list') returns the plan names.
%
%   Plans (read bias -1 V as in github.com/loopist666/sMTJ_annealing):
%       stage_check    contact check at -10 mV / 1 mA, then a ladder to +-1 V
%                      with the compliance at 3 x the expected current
%       conform_small  1 cycle: +1.5 V prep 18 s -> -1 V read 19 s + 150 s,
%                      then the same after a -1.5 V prep
%       conform_full   3 cycles, two 150 s reads after each prep
%       fit_long_prep  1 cycle with +-1.5 V preps of 60 s
%       fit_pm2        1 cycle with +-2 V preps of 18 s (clamped at 105 mA as in
%                      the repo); only if +-1.5 V does not separate the branches
%       prob_small     P(bit | delta) at V_ref -1 V after -1.5 V (30 repeats)
%                      and after +1.5 V (15 repeats)
%       prob_full      2 cycles: after -1.5 V at V_ref -1.0, -0.8 and -1.2 V,
%                      after +1.5 V at -1.0 V
%       mlw_small      multi-level write: 8 write biases (+-0.75 ... +-1.5 V,
%                      18 s) after an opposite 1.5 V reset, -1 V reads
%       mlw_full       mlw_small x 3 repeats (new random order each)
%       mlw_dur        write duration 2, 6, 18, 54 s at +-1.5 V
%       ising_small    Gibbs sampling: 2-spin ferromagnet (60 sweeps), AND gate
%                      (3 spins, 40 sweeps), spins time-multiplexed on the cell
%       ising_full     AND gate 500 sweeps, ferromagnet 300, antiferromagnet 300
%       ising_beta     ferromagnet at beta 0.5 and 1.5 (200 sweeps each)
%   All Gibbs segments use random chopping (chop = true): each update block
%   draws c = +-1, applies the offset d0 + c 2 beta w I and inverts the
%   comparator bit when c = -1, so correlated block noise does not act as an
%   extra coupling between consecutively updated spins.
%
%   Plan fields: name, description, ceiling_V, max_comp_A, ramp_step_V,
%   dt_est_s, set_overhead_s, seed, dmax_mV, quick, stop (short_ohm, short_n,
%   open_ohm, open_s, hit_n, bad_n, neg_n, r_min_V, zero_A, zero_n), segs
%   (SMTJ_SEG array), est_s and budget_s (set by SMTJ_PLAN_CHECK).
%
%   See also SMTJ_SEG, SMTJ_PLAN_CHECK, RUN_SMTJ.

names = {'stage_check', 'conform_small', 'conform_full', 'fit_long_prep', 'fit_pm2', ...
         'prob_small', 'prob_full', 'mlw_small', 'mlw_full', 'mlw_dur', ...
         'ising_small', 'ising_full', 'ising_beta'};
if nargin < 1 || ~ischar(name)
    error('smtj_plans:BadName', 'name must be a char plan name.');
end
if strcmp(name, 'list')
    plan = names;
    return;
end
if ~any(strcmp(name, names))
    error('smtj_plans:UnknownPlan', 'Unknown plan "%s". Known: %s.', name, strjoin(names, ', '));
end
if nargin < 2 || isempty(opts); opts = struct(); end
quick = isfield(opts, 'quick') && logical(opts.quick);

plan = struct('name', name, 'description', '', 'ceiling_V', 1.55, 'max_comp_A', 0.105, ...
    'ramp_step_V', 0.1, 'dt_est_s', 0.085, 'set_overhead_s', 0.02, 'seed', 20261206, ...
    'dmax_mV', 60, 'quick', quick, ...
    'stop', struct('short_ohm', 12, 'short_n', 3, 'open_ohm', 1000, 'open_s', 5, ...
                   'hit_n', 3, 'bad_n', 3, 'neg_n', 3, 'r_min_V', 0.05, 'zero_A', 1e-3, 'zero_n', 3), ...
    'segs', [], 'est_s', NaN, 'budget_s', NaN);
rs = RandStream('mt19937ar', 'Seed', plan.seed);

s = {};
switch name
    case 'stage_check'
        plan.ceiling_V = 1.05;
        plan.description = 'contact check (-10 mV, 1 mA) and resistance ladder to -1 V and +1 V';
        s{end + 1} = local_check(true);

    case 'conform_small'
        plan.description = 'conformance, 1 cycle: +-1.5 V prep 18 s, -1 V reads 19 s + 150 s';
        s = [{local_check(false)}, local_cycle(1, 1.5, 18, 1, false)];

    case 'conform_full'
        plan.description = 'conformance, 3 cycles: +-1.5 V prep 18 s, -1 V reads 19 s + 2 x 150 s';
        s = {local_check(false)};
        for c = 1:3
            s = [s, local_cycle(c, 1.5, 18, 2, false)]; %#ok<AGROW>
        end

    case 'fit_long_prep'
        plan.description = 'fit attempt: +-1.5 V prep 60 s, -1 V reads 19 s + 150 s';
        s = [{local_check(false)}, local_cycle(1, 1.5, 60, 1, false)];

    case 'fit_pm2'
        plan.ceiling_V = 2.05;
        plan.description = 'fit attempt: +-2 V prep 18 s clamped at 105 mA (as in the repo), -1 V reads';
        s = [{local_check(false)}, local_cycle(1, 2.0, 18, 1, true)];

    case 'prob_small'
        plan.description = 'P(bit | delta) at V_ref -1 V after -1.5 V (30 rep) and after +1.5 V (15 rep)';
        s = {local_check(false)};
        s{end + 1} = local_prep(-1.5, 18, 'prep_neg_c1', 1);
        s{end + 1} = local_pcurve('pc_neg_m1p00_c1', -1.0, 30, 'after_neg', 1);
        s{end + 1} = local_prep(+1.5, 18, 'prep_pos_c1', 1);
        s{end + 1} = local_pcurve('pc_pos_m1p00_c1', -1.0, 15, 'after_pos', 1);

    case 'prob_full'
        plan.description = ['P(bit | delta), 2 cycles: after -1.5 V at V_ref -1.0 (60 rep), -0.8 and ' ...
                            '-1.2 V (40 rep), after +1.5 V at -1.0 V (30 rep); re-prep before each curve'];
        s = {local_check(false)};
        for c = 1:2
            s{end + 1} = local_prep(-1.5, 18, sprintf('prep_neg_a_c%d', c), c); %#ok<AGROW>
            s{end + 1} = local_pcurve(sprintf('pc_neg_m1p00_c%d', c), -1.0, 60, 'after_neg', c); %#ok<AGROW>
            s{end + 1} = local_prep(-1.5, 18, sprintf('prep_neg_b_c%d', c), c); %#ok<AGROW>
            s{end + 1} = local_pcurve(sprintf('pc_neg_m0p80_c%d', c), -0.8, 40, 'after_neg', c); %#ok<AGROW>
            s{end + 1} = local_prep(-1.5, 18, sprintf('prep_neg_c_c%d', c), c); %#ok<AGROW>
            s{end + 1} = local_pcurve(sprintf('pc_neg_m1p20_c%d', c), -1.2, 40, 'after_neg', c); %#ok<AGROW>
            s{end + 1} = local_prep(+1.5, 18, sprintf('prep_pos_c%d', c), c); %#ok<AGROW>
            s{end + 1} = local_pcurve(sprintf('pc_pos_m1p00_c%d', c), -1.0, 30, 'after_pos', c); %#ok<AGROW>
        end

    case {'mlw_small', 'mlw_full'}
        nRep = 1;
        if strcmp(name, 'mlw_full'); nRep = 3; end
        plan.description = sprintf(['multi-level write, %d repeat(s): reset at the opposite 1.5 V 18 s, ' ...
            '-1 V read 15 s, write 18 s at one of 8 biases (random order), -1 V read 30 s'], nRep);
        amps = [-1.5 -1.25 -1.0 -0.75 0.75 1.0 1.25 1.5];
        s = {local_check(false)};
        for r = 1:nRep
            order = amps(randperm(rs, numel(amps)));
            for a = order
                s = [s, local_write(a, 18, r)]; %#ok<AGROW>
            end
        end

    case 'mlw_dur'
        plan.description = ['write duration: reset at the opposite 1.5 V 18 s, -1 V read 15 s, ' ...
                            'write +-1.5 V for 2, 6, 18 or 54 s (random order), -1 V read 30 s'];
        combos = [kron([-1.5; 1.5], ones(4, 1)), repmat([2; 6; 18; 54], 2, 1)];
        combos = combos(randperm(rs, size(combos, 1)), :);
        s = {local_check(false)};
        for k = 1:size(combos, 1)
            s = [s, local_write(combos(k, 1), combos(k, 2), 1)]; %#ok<AGROW>
        end

    case 'ising_small'
        plan.description = ['Ising p-bits time-multiplexed on the cell at V_ref -1 V after -1.5 V: ' ...
                            '2-spin ferromagnet 60 sweeps, AND gate 40 sweeps'];
        s = {local_check(false)};
        s{end + 1} = local_prep(-1.5, 18, 'prep_neg_1', 1);
        s{end + 1} = local_gibbs('gibbs_ferro2', 'ferro2', 1, 60, 12);
        s{end + 1} = local_gibbs('gibbs_and3', 'and3', 1, 40, 12);

    case 'ising_full'
        plan.description = ['Ising p-bits time-multiplexed on the cell at V_ref -1 V after -1.5 V: ' ...
                            'AND gate 500 sweeps, ferromagnet 300, antiferromagnet 300 (recal every 100)'];
        s = {local_check(false)};
        s{end + 1} = local_prep(-1.5, 18, 'prep_neg_1', 1);
        s{end + 1} = local_gibbs('gibbs_and3', 'and3', 1, 500, 20);
        s{end + 1} = local_prep(-1.5, 18, 'prep_neg_2', 1);
        s{end + 1} = local_gibbs('gibbs_ferro2', 'ferro2', 1, 300, 20);
        s{end + 1} = local_gibbs('gibbs_anti2', 'anti2', 1, 300, 20);

    case 'ising_beta'
        plan.description = 'programmable temperature: 2-spin ferromagnet at beta 0.5 and 1.5, 200 sweeps each';
        s = {local_check(false)};
        s{end + 1} = local_prep(-1.5, 18, 'prep_neg_1', 1);
        s{end + 1} = local_gibbs('gibbs_ferro2_b0p5', 'ferro2', 0.5, 200, 20);
        s{end + 1} = local_gibbs('gibbs_ferro2_b1p5', 'ferro2', 1.5, 200, 20);
end

segs = [s{:}];
if quick
    for k = 1:numel(segs)
        switch segs(k).kind
            case 'hold'
                segs(k).duration_s = max(3, 0.1 * segs(k).duration_s);
            case 'pcurve'
                segs(k).params.n_rep = max(3, round(segs(k).params.n_rep / 5));
            case 'gibbs'
                q = segs(k).params;
                q.cal_n_rep   = max(3, round(q.cal_n_rep / 5));
                q.recal_n_rep = max(3, round(q.recal_n_rep / 5));
                q.sweeps      = max(10, round(q.sweeps / 10));
                q.recal_every = max(5, round(q.recal_every / 10));
                segs(k).params = q;
        end
    end
    plan.name = [name '_quick'];
    plan.description = [plan.description ' (QUICK: simulator rehearsal only)'];
end
plan.segs = segs;
end

% ------------------------------------------------------------------------
function seg = local_check(full)
if full
    b = [-0.01 -0.02 -0.05 -0.1 -0.2 -0.5 -1.0 0.05 0.1 0.2 0.5 1.0];
    n = 10;
    lab = 'check_full';
else
    b = [-0.01 -0.1 -0.5 -1.0];
    n = 5;
    lab = 'check_lite';
end
p = struct('biases_V', b, 'n_samples', n, 'contact_V', -0.01, 'comp_start_A', 1e-3, ...
    'comp_factor', 3, 'change_warn', 0.5);
seg = smtj_seg('check', lab, 'role', 'check', 'V', 0, 'compliance_A', 1e-3, 'params', p);
end

function seg = local_prep(V, dur, label, cycle)
if V > 0; tg = 'pos'; else; tg = 'neg'; end
seg = smtj_seg('hold', label, 'role', 'prep', 'tag', tg, 'cycle', cycle, 'V', V, ...
    'duration_s', dur, 'info', struct('prep_V', V, 'prep_s', dur));
end

function s = local_cycle(c, prepV, prepS, nLong, allow)
% +prep, short read, long reads, then the same after -prep.
s = {};
for sg = [1, -1]
    if sg > 0; tg = 'pos'; else; tg = 'neg'; end
    nfo = struct('prep_V', sg * prepV, 'prep_s', prepS);
    s{end + 1} = smtj_seg('hold', sprintf('prep_%s_c%d', tg, c), 'role', 'prep', 'tag', tg, ...
        'cycle', c, 'V', sg * prepV, 'duration_s', prepS, 'allow_compliance', allow, 'info', nfo); %#ok<AGROW>
    s{end + 1} = smtj_seg('hold', sprintf('read_short_%s_c%d', tg, c), 'role', 'read_short', ...
        'tag', ['after_' tg], 'cycle', c, 'V', -1.0, 'duration_s', 19, 'info', nfo); %#ok<AGROW>
    for j = 1:nLong
        s{end + 1} = smtj_seg('hold', sprintf('read_long%d_%s_c%d', j, tg, c), 'role', 'read_long', ...
            'tag', ['after_' tg], 'cycle', c, 'V', -1.0, 'duration_s', 150, 'info', nfo); %#ok<AGROW>
    end
end
end

function seg = local_pcurve(label, Vref, nRep, tag, cycle)
p = struct('delta_mV', [-40 -20 -10 -5 -2 0 2 5 10 20 40], 'n_rep', nRep, 'n_ref', 4, ...
    'n_test', 2, 'n_avg', 1, 'baseline', 'block', 'tau_B_s', 2, 'settle_s', 3);
seg = smtj_seg('pcurve', label, 'role', 'pcurve', 'tag', tag, 'cycle', cycle, 'V', Vref, ...
    'params', p, 'info', struct('V_ref', Vref));
end

function s = local_write(a, dur, r)
% Reset at the opposite 1.5 V, read, write a for dur s, read.
resetV = -sign(a) * 1.5;
tg = local_vtag(a);
if dur ~= 18; tg = sprintf('%s_%gs', tg, dur); end
nfo = struct('write_V', a, 'write_s', dur, 'reset_V', resetV, 'repeat', r);
s = {smtj_seg('hold', sprintf('reset_%s_r%d', tg, r), 'role', 'reset', 'tag', tg, 'cycle', r, ...
         'V', resetV, 'duration_s', 18, 'info', nfo), ...
     smtj_seg('hold', sprintf('read_reset_%s_r%d', tg, r), 'role', 'read_reset', 'tag', tg, ...
         'cycle', r, 'V', -1.0, 'duration_s', 15, 'info', nfo), ...
     smtj_seg('hold', sprintf('write_%s_r%d', tg, r), 'role', 'write', 'tag', tg, 'cycle', r, ...
         'V', a, 'duration_s', dur, 'info', nfo), ...
     smtj_seg('hold', sprintf('read_write_%s_r%d', tg, r), 'role', 'read_write', 'tag', tg, ...
         'cycle', r, 'V', -1.0, 'duration_s', 30, 'info', nfo)};
end

function seg = local_gibbs(label, problem, beta, sweeps, calRep)
switch problem
    case 'ferro2'
        J = [0 1; 1 0];
        h = [0 0];
    case 'anti2'
        J = [0 -1; -1 0];
        h = [0 0];
    otherwise   % and3: C = A AND B, ground states E = -3
        J = [0 -1 2; -1 0 2; 2 2 0];
        h = [1 1 -2];
end
p = struct('problem', problem, 'J', J, 'h', h, 'beta', beta, 'sweeps', sweeps, ...
    'cal_delta_mV', [-30 -15 -8 -4 0 4 8 15 30], 'cal_n_rep', calRep, ...
    'recal_every', 100, 'recal_n_rep', 8, 'pool_z', 3, 'dmax_mV', 60, 'w_min_mV', 0.5, 'w_max_mV', 40, ...
    'd0_max_mV', 40, 'n_ref', 4, 'n_test', 2, 'n_avg', 1, 'baseline', 'block', 'tau_B_s', 2, ...
    'settle_s', 3, 'chop', true);
seg = smtj_seg('gibbs', label, 'role', 'gibbs', 'tag', problem, 'cycle', 1, 'V', -1.0, ...
    'params', p, 'info', struct('V_ref', -1.0, 'problem', problem, 'beta', beta));
end

function t = local_vtag(v)
% -1.25 -> 'wm1p25', 0.75 -> 'wp0p75'
if v < 0; sg = 'm'; else; sg = 'p'; end
t = ['w' sg strrep(sprintf('%.2f', abs(v)), '.', 'p')];
end
