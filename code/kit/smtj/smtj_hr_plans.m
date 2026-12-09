function plan = smtj_hr_plans(name, opts)
%SMTJ_HR_PLANS  Named plans of the high-resistance spec table (018S R4C4 at about 0.3 MOhm).
%
%   plan  = SMTJ_HR_PLANS(name) returns the plan struct of one named plan.
%   plan  = SMTJ_HR_PLANS(name, opts) with any of
%       quick     false  shortened plan for simulator rehearsals only (holds
%                        x 0.1, at least 3 s; n_rep / 5, at least 3; sweeps
%                        / 10, at least 10); RUN_SMTJ refuses it in 'real'
%       biases_V  []     hr_native: hold biases (1-11 values, 0.05 <= |V| <=
%                        1.0 V, at least 20 mV apart)
%       a_star_V  []     hr_mlw_small / hr_mlw: the largest effective prep
%                        amplitude a* of H2, in [0.3, 1.5] V
%       V_ref     -1.0   hr_ising*: V_ref of the Gibbs segments, |V_ref| in
%                        [0.3, 1.0] V
%       prep_V    []     hr_prob: prep amplitude a in [0.3, 1.5] V before each
%                        curve (only if H2 found the cell programmable);
%                        [] = no preps
%   names = SMTJ_HR_PLANS('list') returns the plan names.
%
%   Plans (smtj_hr_spec_table, approved 2026-12-06 21:34):
%       hr_check        contact check at -50 mV / 10 uA, then a ladder
%                       -0.05/+0.05, -0.1/+0.1, -0.2/+0.2, -0.5/+0.5,
%                       -1.0/+1.0 V, 10 readings per point, compliance 3 x
%                       the expected current within 10-30 uA
%       hr_noise_small  holds at -0.2, +0.2, -1.0, +1.0 V, 20 s each
%       hr_noise        holds at -0.1, +0.1, -0.2, +0.2, -0.5, +0.5, -1.0,
%                       +1.0 V, 60 s each, then -1.0 and -0.2 V again (60 s)
%       hr_prep_small   ref read -0.2 V 30 s; +1.0 V prep 18 s and a -0.2 V
%                       read 30 s; -1.0 V prep 18 s and a read 30 s
%       hr_prep         ref read; 2 rounds of preps +1.0, -1.0, +1.25, -1.25,
%                       +1.5, -1.5 V (18 s each, rising amplitude), each
%                       followed by a -0.2 V read of 30 s
%       hr_native       holds at opts.biases_V, 60 s each, 2 passes in
%                       independent random orders
%       hr_prob_small   P(bit | delta) at V_ref -1 V, 30 repeats
%       hr_prob         2 rounds x V_ref -1.0, -0.7, -0.5 V, 40 repeats; with
%                       opts.prep_V = a: a -a prep before each curve, then a
%                       +a prep and an extra -1 V curve per round
%       hr_ising_small  Gibbs sampling: 2-spin ferromagnet 60 sweeps, AND
%                       gate (3 spins) 40 sweeps, spins time-multiplexed
%       hr_ising        AND 300 sweeps, ferromagnet 300, antiferromagnet 300,
%                       AND 300 again (repeatability); recal every 100
%       hr_ising_beta   ferromagnet at beta 0.5 and 1.5, 200 sweeps each
%       hr_mlw_small    multi-level write, 1 repeat: reset at -sign(w) a* 18 s,
%                       -0.2 V read 15 s, write w 18 s, -0.2 V read 30 s for
%                       w = +-round(a* [1/2 2/3 5/6 1], 2) in random order
%       hr_mlw          the same with 3 repeats (new random order each)
%   Every plan except hr_check starts with a lite check (contact, ladder
%   -0.05, -0.1, -0.2, -0.5, -1.0 V, 5 readings each).
%   Compliance: 10-30 uA on the ladder, 30 uA for reads, holds and p-bit
%   blocks, 50 uA for preps, resets and writes. Ceilings: the largest bias
%   + 50 mV (1.05 V; 1.07 V for Gibbs; 1.55 V for the 1.5 V preps).
%   Stop rules (plan.stop): |R| < 20 kOhm on 3 readings, |R| > 5 MOhm for
%   5 s, 3 compliance hits, 3 bad readings, R < 0 on 3 readings (all at |V|
%   >= 50 mV), |I| > 0.2 uA at 0 V on 3 readings, rule 7 (prep, reset and
%   write holds: |R| < 70 % of the median of the first 5 readings on 3
%   readings in a row).
%
%   See also SMTJ_PLANS, SMTJ_SEG, SMTJ_PLAN_CHECK, RUN_SMTJ_HR.

names = {'hr_check', 'hr_noise_small', 'hr_noise', 'hr_prep_small', 'hr_prep', 'hr_native', ...
         'hr_prob_small', 'hr_prob', 'hr_ising_small', 'hr_ising', 'hr_ising_beta', ...
         'hr_mlw_small', 'hr_mlw'};
if nargin < 1 || ~ischar(name)
    error('smtj_hr_plans:BadName', 'name must be a char plan name.');
end
if strcmp(name, 'list')
    plan = names;
    return;
end
if ~any(strcmp(name, names))
    error('smtj_hr_plans:UnknownPlan', 'Unknown plan "%s". Known: %s.', name, strjoin(names, ', '));
end
if nargin < 2 || isempty(opts); opts = struct(); end
o = local_opts(opts);

cRead = 30e-6;    % [A] reads, holds, p-bit blocks
cPrep = 50e-6;    % [A] preps, resets, writes
plan = struct('name', name, 'description', '', 'ceiling_V', 1.05, 'max_comp_A', cRead, ...
    'ramp_step_V', 0.1, 'dt_est_s', 0.085, 'set_overhead_s', 0.02, 'seed', 20261207, ...
    'dmax_mV', 60, 'quick', o.quick, ...
    'stop', struct('short_ohm', 2e4, 'short_n', 3, 'open_ohm', 5e6, 'open_s', 5, ...
                   'hit_n', 3, 'bad_n', 3, 'neg_n', 3, 'r_min_V', 0.05, 'zero_A', 2e-7, 'zero_n', 3, ...
                   'drop_rel', 0.3, 'drop_n', 3), ...
    'segs', [], 'est_s', NaN, 'budget_s', NaN);
rs = RandStream('mt19937ar', 'Seed', plan.seed);

s = {};
switch name
    case 'hr_check'
        plan.description = 'contact check (-50 mV, 10 uA) and ladder to -1 V / +1 V (alternating), 10 readings per point';
        s{end + 1} = local_check(true);

    case 'hr_noise_small'
        plan.description = 'noise holds at -0.2, +0.2, -1.0, +1.0 V, 20 s each';
        s = {local_check(false)};
        for v = [-0.2 0.2 -1.0 1.0]
            s{end + 1} = local_noise(v, 20, 1, '', cRead); %#ok<AGROW>
        end

    case 'hr_noise'
        plan.description = ['noise holds at +-0.1, +-0.2, +-0.5, +-1.0 V, 60 s each, then -1.0 and ' ...
                            '-0.2 V again (60 s)'];
        s = {local_check(false)};
        for v = [-0.1 0.1 -0.2 0.2 -0.5 0.5 -1.0 1.0]
            s{end + 1} = local_noise(v, 60, 1, '', cRead); %#ok<AGROW>
        end
        s{end + 1} = local_noise(-1.0, 60, 2, '_b', cRead);
        s{end + 1} = local_noise(-0.2, 60, 2, '_b', cRead);

    case 'hr_prep_small'
        plan.max_comp_A = cPrep;
        plan.description = 'prep test: ref read -0.2 V 30 s; +1.0 V 18 s, read 30 s; -1.0 V 18 s, read 30 s';
        s = {local_check(false), local_ref(cRead)};
        s = [s, local_prep_read(1.0, 1, cPrep, cRead), local_prep_read(-1.0, 1, cPrep, cRead)];

    case 'hr_prep'
        plan.ceiling_V = 1.55;
        plan.max_comp_A = cPrep;
        plan.description = ['prep test: ref read -0.2 V 30 s; 2 rounds of preps +1.0, -1.0, +1.25, ' ...
                            '-1.25, +1.5, -1.5 V (18 s each), each followed by a -0.2 V read of 30 s'];
        s = {local_check(false), local_ref(cRead)};
        for r = 1:2
            for a = [1.0 -1.0 1.25 -1.25 1.5 -1.5]
                s = [s, local_prep_read(a, r, cPrep, cRead)]; %#ok<AGROW>
            end
        end

    case 'hr_native'
        b = o.biases_V;
        if isempty(b)
            error('smtj_hr_plans:NeedBiases', 'hr_native needs opts.biases_V (the telegraph bias range of H1).');
        end
        bs = sort(b);
        if numel(b) > 11 || any(abs(b) < 0.05) || any(abs(b) > 1.0 + 1e-12) || any(diff(bs) < 0.02 - 1e-9)
            error('smtj_hr_plans:BadBiases', ['opts.biases_V must have 1-11 values with 0.05 <= |V| <= ' ...
                '1.0 V, at least 20 mV apart.']);
        end
        plan.description = sprintf('native p-bit holds at %s V, 60 s each, 2 passes in random order', ...
            mat2str(b, 4));
        s = {local_check(false)};
        for pass = 1:2
            order = b(randperm(rs, numel(b)));
            for v = order
                s{end + 1} = smtj_seg('hold', sprintf('native_%s_p%d', local_vt(v, 3), pass), 'role', 'native', ...
                    'tag', local_vt(v, 3), 'cycle', pass, 'V', v, 'duration_s', 60, 'compliance_A', cRead, ...
                    'rest_after_s', 5, 'info', struct('pass', pass)); %#ok<AGROW>
            end
        end

    case 'hr_prob_small'
        plan.description = 'P(bit | delta) at V_ref -1 V, delta 0, +-2, +-5, +-10, +-20, +-40 mV, 30 repeats';
        s = {local_check(false)};
        s{end + 1} = local_pcurve('pc_native_m1p00_r1', -1.0, 30, 'native', 1, cRead);

    case 'hr_prob'
        a = o.prep_V;
        if isempty(a)
            plan.description = 'P(bit | delta), 2 rounds x V_ref -1.0, -0.7, -0.5 V, 40 repeats each';
        else
            plan.ceiling_V = max(1.05, a + 0.05);
            plan.max_comp_A = cPrep;
            plan.description = sprintf(['P(bit | delta), 2 rounds x V_ref -1.0, -0.7, -0.5 V (40 repeats), ' ...
                'each after a -%.2f V prep, then a +%.2f V prep and a -1 V curve'], a, a);
        end
        s = {local_check(false)};
        for r = 1:2
            for vr = [-1.0 -0.7 -0.5]
                tg = 'native';
                if ~isempty(a)
                    tg = 'after_neg';
                    s{end + 1} = local_prep(-a, sprintf('prep_neg_%s_r%d', local_vt(vr, 2), r), r, cPrep); %#ok<AGROW>
                end
                s{end + 1} = local_pcurve(sprintf('pc_%s_%s_r%d', tg, local_vt(vr, 2), r), vr, 40, tg, r, ...
                    cRead); %#ok<AGROW>
            end
            if ~isempty(a)
                s{end + 1} = local_prep(a, sprintf('prep_pos_r%d', r), r, cPrep); %#ok<AGROW>
                s{end + 1} = local_pcurve(sprintf('pc_after_pos_m1p00_r%d', r), -1.0, 40, 'after_pos', r, ...
                    cRead); %#ok<AGROW>
            end
        end

    case 'hr_ising_small'
        plan.ceiling_V = 1.07;
        plan.description = sprintf(['Ising p-bits time-multiplexed on the cell at V_ref %+.2f V: ' ...
            '2-spin ferromagnet 60 sweeps, AND gate 40 sweeps'], o.V_ref);
        s = {local_check(false)};
        s{end + 1} = local_gibbs('gibbs_ferro2', 'ferro2', 1, 60, 12, o.V_ref, cRead);
        s{end + 1} = local_gibbs('gibbs_and3', 'and3', 1, 40, 12, o.V_ref, cRead);

    case 'hr_ising'
        plan.ceiling_V = 1.07;
        plan.description = sprintf(['Ising p-bits time-multiplexed on the cell at V_ref %+.2f V: AND 300 ' ...
            'sweeps, ferromagnet 300, antiferromagnet 300, AND 300 again (recal every 100)'], o.V_ref);
        s = {local_check(false)};
        s{end + 1} = local_gibbs('gibbs_and3_a', 'and3', 1, 300, 20, o.V_ref, cRead);
        s{end + 1} = local_gibbs('gibbs_ferro2', 'ferro2', 1, 300, 20, o.V_ref, cRead);
        s{end + 1} = local_gibbs('gibbs_anti2', 'anti2', 1, 300, 20, o.V_ref, cRead);
        s{end + 1} = local_gibbs('gibbs_and3_b', 'and3', 1, 300, 20, o.V_ref, cRead);

    case 'hr_ising_beta'
        plan.ceiling_V = 1.07;
        plan.description = sprintf(['programmable temperature at V_ref %+.2f V: 2-spin ferromagnet at ' ...
            'beta 0.5 and 1.5, 200 sweeps each'], o.V_ref);
        s = {local_check(false)};
        s{end + 1} = local_gibbs('gibbs_ferro2_b0p5', 'ferro2', 0.5, 200, 20, o.V_ref, cRead);
        s{end + 1} = local_gibbs('gibbs_ferro2_b1p5', 'ferro2', 1.5, 200, 20, o.V_ref, cRead);

    otherwise   % hr_mlw_small, hr_mlw
        a = o.a_star_V;
        if isempty(a)
            error('smtj_hr_plans:NeedAStar', '%s needs opts.a_star_V (the largest effective prep of H2).', name);
        end
        nRep = 1;
        if strcmp(name, 'hr_mlw'); nRep = 3; end
        w = round(a * [1/2 2/3 5/6 1], 2);
        amps = [-fliplr(w) w];
        plan.ceiling_V = a + 0.05;
        plan.max_comp_A = cPrep;
        plan.description = sprintf(['multi-level write, %d repeat(s): reset at the opposite %.2f V 18 s, ' ...
            '-0.2 V read 15 s, write 18 s at one of %s V (random order), -0.2 V read 30 s'], nRep, a, ...
            mat2str(amps, 3));
        s = {local_check(false)};
        for r = 1:nRep
            order = amps(randperm(rs, numel(amps)));
            for x = order
                s = [s, local_write(x, a, r, cPrep, cRead)]; %#ok<AGROW>
            end
        end
end

segs = [s{:}];
if o.quick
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
function o = local_opts(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('smtj_hr_plans:BadOpts', 'opts must be a scalar struct.');
end
o = struct('quick', false, 'biases_V', [], 'a_star_V', [], 'V_ref', -1.0, 'prep_V', []);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_hr_plans:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
o.quick = logical(o.quick);
if ~isempty(o.biases_V)
    if ~isnumeric(o.biases_V) || ~isvector(o.biases_V) || ~all(isfinite(o.biases_V))
        error('smtj_hr_plans:BadBiases', 'opts.biases_V must be a vector of finite numbers.');
    end
    o.biases_V = double(o.biases_V(:)');
end
if ~isempty(o.a_star_V) && ~(local_num(o.a_star_V) && o.a_star_V >= 0.3 - 1e-12 && o.a_star_V <= 1.5 + 1e-12)
    error('smtj_hr_plans:BadAStar', 'opts.a_star_V must be in [0.3, 1.5] V (the approved maximum is 1.5 V).');
end
if ~(local_num(o.V_ref) && abs(o.V_ref) >= 0.3 - 1e-12 && abs(o.V_ref) <= 1.0 + 1e-12)
    error('smtj_hr_plans:BadVref', 'opts.V_ref must satisfy 0.3 <= |V_ref| <= 1.0 V.');
end
if ~isempty(o.prep_V) && ~(local_num(o.prep_V) && o.prep_V >= 0.3 - 1e-12 && o.prep_V <= 1.5 + 1e-12)
    error('smtj_hr_plans:BadPrepV', 'opts.prep_V must be in [0.3, 1.5] V.');
end
end

function tf = local_num(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v);
end

function seg = local_check(full)
if full
    b = [-0.05 0.05 -0.1 0.1 -0.2 0.2 -0.5 0.5 -1.0 1.0];
    n = 10;
    lab = 'check_full';
else
    b = [-0.05 -0.1 -0.2 -0.5 -1.0];
    n = 5;
    lab = 'check_lite';
end
p = struct('biases_V', b, 'n_samples', n, 'contact_V', -0.05, 'comp_start_A', 1e-5, ...
    'comp_factor', 3, 'change_warn', 0.5, 'comp_max_A', 30e-6);
seg = smtj_seg('check', lab, 'role', 'check', 'V', 0, 'compliance_A', 1e-5, 'params', p);
end

function seg = local_noise(V, dur, cycle, suffix, comp)
seg = smtj_seg('hold', ['noise_' local_vt(V, 2) suffix], 'role', 'noise', 'tag', local_vt(V, 2), ...
    'cycle', cycle, 'V', V, 'duration_s', dur, 'compliance_A', comp, 'rest_after_s', 5);
end

function seg = local_ref(comp)
seg = smtj_seg('hold', 'read_ref', 'role', 'read', 'tag', 'ref', 'cycle', 0, 'V', -0.2, ...
    'duration_s', 30, 'compliance_A', comp, 'rest_after_s', 5, ...
    'info', struct('prep_V', 0, 'prep_s', 0, 'round', 0));
end

function seg = local_prep(V, label, r, comp)
if V > 0; tg = 'pos'; else; tg = 'neg'; end
seg = smtj_seg('hold', label, 'role', 'prep', 'tag', tg, 'cycle', r, 'V', V, 'duration_s', 18, ...
    'compliance_A', comp, 'info', struct('prep_V', V, 'prep_s', 18, 'round', r));
end

function s = local_prep_read(a, r, cPrep, cRead)
% Prep at a for 18 s, then a -0.2 V read of 30 s.
if a > 0; tg = 'pos'; else; tg = 'neg'; end
nfo = struct('prep_V', a, 'prep_s', 18, 'round', r);
s = {smtj_seg('hold', sprintf('prep_%s_r%d', local_vt(a, 2), r), 'role', 'prep', 'tag', tg, 'cycle', r, ...
         'V', a, 'duration_s', 18, 'compliance_A', cPrep, 'info', nfo), ...
     smtj_seg('hold', sprintf('read_%s_r%d', local_vt(a, 2), r), 'role', 'read', 'tag', ['after_' tg], ...
         'cycle', r, 'V', -0.2, 'duration_s', 30, 'compliance_A', cRead, 'rest_after_s', 5, 'info', nfo)};
end

function seg = local_pcurve(label, Vref, nRep, tag, cycle, comp)
p = struct('delta_mV', [-40 -20 -10 -5 -2 0 2 5 10 20 40], 'n_rep', nRep, 'n_ref', 4, ...
    'n_test', 2, 'n_avg', 1, 'baseline', 'block', 'tau_B_s', 2, 'settle_s', 3);
seg = smtj_seg('pcurve', label, 'role', 'pcurve', 'tag', tag, 'cycle', cycle, 'V', Vref, ...
    'compliance_A', comp, 'params', p, 'info', struct('V_ref', Vref));
end

function s = local_write(x, a, r, cPrep, cRead)
% Reset at the opposite a*, read, write x for 18 s, read.
resetV = -sign(x) * a;
tg = ['w' local_vt(x, 2)];
nfo = struct('write_V', x, 'write_s', 18, 'reset_V', resetV, 'repeat', r);
s = {smtj_seg('hold', sprintf('reset_%s_r%d', tg, r), 'role', 'reset', 'tag', tg, 'cycle', r, ...
         'V', resetV, 'duration_s', 18, 'compliance_A', cPrep, 'info', nfo), ...
     smtj_seg('hold', sprintf('read_reset_%s_r%d', tg, r), 'role', 'read_reset', 'tag', tg, ...
         'cycle', r, 'V', -0.2, 'duration_s', 15, 'compliance_A', cRead, 'info', nfo), ...
     smtj_seg('hold', sprintf('write_%s_r%d', tg, r), 'role', 'write', 'tag', tg, 'cycle', r, ...
         'V', x, 'duration_s', 18, 'compliance_A', cPrep, 'info', nfo), ...
     smtj_seg('hold', sprintf('read_write_%s_r%d', tg, r), 'role', 'read_write', 'tag', tg, ...
         'cycle', r, 'V', -0.2, 'duration_s', 30, 'compliance_A', cRead, 'rest_after_s', 5, 'info', nfo)};
end

function seg = local_gibbs(label, problem, beta, sweeps, calRep, Vref, comp)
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
seg = smtj_seg('gibbs', label, 'role', 'gibbs', 'tag', problem, 'cycle', 1, 'V', Vref, ...
    'compliance_A', comp, 'params', p, 'info', struct('V_ref', Vref, 'problem', problem, 'beta', beta));
end

function t = local_vt(v, nd)
% -0.1 -> 'm0p10' (nd 2), 0.125 -> 'p0p125' (nd 3)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.*f', nd, abs(v)), '.', 'p')];
end
