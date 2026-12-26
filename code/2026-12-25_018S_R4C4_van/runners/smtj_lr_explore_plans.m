function plan = smtj_lr_explore_plans(name, opts)
%SMTJ_LR_EXPLORE_PLANS  Safe incremental low-R sMTJ p-bit exploration plans (018S R4C4).
%
%   plan = SMTJ_LR_EXPLORE_PLANS(name, opts) builds a plan struct validated
%   by SMTJ_PLAN_CHECK for RUN_SMTJ(@device_018S_R4C4_smtj, mode, plan).
%
%   Plans (aligned with gemini.md FSM S1 -> S2 -> S3):
%       's1_baseline'    Low-bias baseline & noise floor (|V| <= 0.10 V,
%                        ceiling 0.50 V): check ladder [-0.01..-0.10, +0.05,
%                        +0.10] V, 20 s holds at -0.05, +0.05, -0.10, +0.10 V,
%                        final -0.05 V 15 s return check; 0 V rest after each.
%       's2a_sweep_low'  Incremental bias sweep 0.15 -> 0.50 V (ceiling 0.50 V,
%                        ramp_step 0.05 V): interleaved -a / +a holds (20 s),
%                        each followed by 0 V rest and a -0.05 V (5 s) baseline
%                        drift check.
%       's2b_sweep_high' Incremental bias sweep 0.60 -> 1.00 V (ceiling 1.05 V,
%                        ramp_step 0.05 V): interleaved -a / +a holds (20 s),
%                        each followed by 0 V rest and a -0.05 V (5 s) baseline
%                        drift check.
%       's3_matrix_eval' Multi-state p-bit dwell & transition-matrix sampling
%                        at opts.biases_V (2 randomized passes, default 60 s
%                        per hold, 0 V rest + -0.05 V 5 s check after each).
%
%   opts fields:
%       R0_ohm     measured R(-10 mV) from S0 [Ohm] (default 35)
%       quick      simulator rehearsal shortening (default false; refused in real)
%       hold_s     hold duration override [s]
%       biases_V   target bias vector for s3_matrix_eval [V]
%       comp_cap_A optional compliance ceiling <= 0.105 A (default 0.105)

if nargin < 2 || isempty(opts); opts = struct(); end
validNames = {'s1_baseline', 's2a_sweep_low', 's2b_sweep_high', 's3_matrix_eval'};
name = validatestring(name, validNames);
o = local_opts(opts);

R0 = o.R0_ohm;
shortOhm = max(12, round(0.40 * R0));
openOhm  = max(1000, round(20 * R0));
zeroLimA = min(1e-3, max(2e-5, 0.05 / R0));

plan = struct( ...
    'name',           name, ...
    'description',    '', ...
    'ceiling_V',      0.50, ...
    'max_comp_A',     o.comp_cap_A, ...
    'ramp_step_V',    0.05, ...
    'dt_est_s',       0.085, ...
    'set_overhead_s', 0.02, ...
    'seed',           20261225, ...
    'dmax_mV',        60, ...
    'quick',          o.quick, ...
    'stop',           struct('short_ohm', shortOhm, 'short_n', 3, ...
                             'open_ohm', openOhm, 'open_s', 5, ...
                             'hit_n', 1, 'bad_n', 3, 'neg_n', 3, ...
                             'r_min_V', 0.05, 'zero_A', zeroLimA, 'zero_n', 3), ...
    'segs',           [], ...
    'est_s',          NaN, ...
    'budget_s',       NaN);

rs = RandStream('mt19937ar', 'Seed', plan.seed);
cBase = local_comp(0.05, R0, o.comp_cap_A);
s = {};

switch name
    case 's1_baseline'
        dur = local_default(o.hold_s, 20);
        maxC = local_comp(0.10, R0, o.comp_cap_A);
        plan.ceiling_V  = 0.50;   % validate_config requires >= 0.50 V for cfg placeholders
        plan.max_comp_A = maxC;
        plan.description = sprintf(['S1 low-bias baseline (R0=%.1f Ohm): check to +-0.10 V, ' ...
            '%g s holds at +-0.05 and +-0.10 V, final -0.05 V check'], R0, dur);
        s{end + 1} = local_check_seg([-0.01 -0.02 -0.05 0.05 -0.10 0.10], 10, maxC);
        for v = [-0.05 0.05 -0.10 0.10]
            cSeg = local_comp(abs(v), R0, maxC);
            s{end + 1} = smtj_seg('hold', ['base_' local_vt(v)], 'role', 'noise', ...
                'tag', local_vt(v), 'cycle', 1, 'V', v, 'duration_s', dur, ...
                'compliance_A', cSeg, 'rest_after_s', 3); %#ok<AGROW>
        end
        s{end + 1} = smtj_seg('hold', 'base_return_m0p050', 'role', 'ref_base', ...
            'tag', 'return', 'cycle', 1, 'V', -0.05, 'duration_s', max(10, round(0.75 * dur)), ...
            'compliance_A', local_comp(0.05, R0, maxC), 'rest_after_s', 3);

    case 's2a_sweep_low'
        dur = local_default(o.hold_s, 20);
        amps = [0.15 0.20 0.25 0.30 0.40 0.50];
        maxC = local_comp(max(amps), R0, o.comp_cap_A);
        plan.ceiling_V  = 0.50;
        plan.max_comp_A = maxC;
        plan.description = sprintf(['S2a incremental sweep +-0.15..+-0.50 V (%g s holds, ' ...
            'R0=%.1f Ohm, 0 V rest + -0.05 V drift check after each step)'], dur, R0);
        s{end + 1} = local_check_seg([-0.01 -0.05 -0.10], 5, maxC);
        stepIdx = 0;
        for a = amps
            for sg = [-1 1]
                v = sg * a;
                stepIdx = stepIdx + 1;
                cSeg = local_comp(abs(v), R0, maxC);
                s{end + 1} = smtj_seg('hold', sprintf('swp_%02d_%s', stepIdx, local_vt(v)), ...
                    'role', 'noise', 'tag', local_vt(v), 'cycle', 1, 'V', v, ...
                    'duration_s', dur, 'compliance_A', cSeg, 'rest_after_s', 2); %#ok<AGROW>
                s{end + 1} = smtj_seg('hold', sprintf('ref_%02d_after_%s', stepIdx, local_vt(v)), ...
                    'role', 'ref_base', 'tag', local_vt(v), 'cycle', 1, 'V', -0.05, ...
                    'duration_s', 5, 'compliance_A', min(cBase, maxC), 'rest_after_s', 1); %#ok<AGROW>
            end
        end

    case 's2b_sweep_high'
        dur = local_default(o.hold_s, 20);
        amps = [0.60 0.70 0.80 0.90 1.00];
        maxC = local_comp(max(amps), R0, o.comp_cap_A);
        plan.ceiling_V  = 1.05;
        plan.max_comp_A = maxC;
        plan.description = sprintf(['S2b incremental sweep +-0.60..+-1.00 V (%g s holds, ' ...
            'R0=%.1f Ohm, 0 V rest + -0.05 V drift check after each step)'], dur, R0);
        s{end + 1} = local_check_seg([-0.01 -0.05 -0.10 -0.30 -0.50], 5, maxC);
        stepIdx = 0;
        for a = amps
            for sg = [-1 1]
                v = sg * a;
                stepIdx = stepIdx + 1;
                cSeg = local_comp(abs(v), R0, maxC);
                s{end + 1} = smtj_seg('hold', sprintf('swphi_%02d_%s', stepIdx, local_vt(v)), ...
                    'role', 'noise', 'tag', local_vt(v), 'cycle', 1, 'V', v, ...
                    'duration_s', dur, 'compliance_A', cSeg, 'rest_after_s', 2); %#ok<AGROW>
                s{end + 1} = smtj_seg('hold', sprintf('refhi_%02d_after_%s', stepIdx, local_vt(v)), ...
                    'role', 'ref_base', 'tag', local_vt(v), 'cycle', 1, 'V', -0.05, ...
                    'duration_s', 5, 'compliance_A', min(cBase, maxC), 'rest_after_s', 1); %#ok<AGROW>
            end
        end

    case 's3_matrix_eval'
        b = o.biases_V;
        assert(~isempty(b) && numel(b) <= 11 && all(abs(b) >= 0.05) && all(abs(b) <= 1.0 + 1e-12), ...
            'smtj_lr_explore_plans:BadBiases', ...
            's3_matrix_eval requires 1..11 biases with 0.05 <= |V| <= 1.00 V.');
        dur = local_default(o.hold_s, 60);
        vmax = max(abs(b));
        maxC = local_comp(vmax, R0, o.comp_cap_A);
        plan.ceiling_V  = max(0.50, min(1.05, vmax + 0.05));
        plan.max_comp_A = maxC;
        plan.description = sprintf(['S3 multi-state transition matrix eval at %s V (%g s x 2 ' ...
            'passes, R0=%.1f Ohm)'], mat2str(b, 3), dur, R0);
        s{end + 1} = local_check_seg([-0.01 -0.05 -0.10], 5, maxC);
        for pass = 1:2
            ord = b(randperm(rs, numel(b)));
            for idx = 1:numel(ord)
                v = ord(idx);
                cSeg = local_comp(abs(v), R0, maxC);
                s{end + 1} = smtj_seg('hold', sprintf('mat_p%d_%02d_%s', pass, idx, local_vt(v)), ...
                    'role', 'native', 'tag', local_vt(v), 'cycle', pass, 'V', v, ...
                    'duration_s', dur, 'compliance_A', cSeg, 'rest_after_s', 3, ...
                    'info', struct('pass', pass, 'target_V', v)); %#ok<AGROW>
                s{end + 1} = smtj_seg('hold', sprintf('matref_p%d_%02d_%s', pass, idx, local_vt(v)), ...
                    'role', 'ref_base', 'tag', local_vt(v), 'cycle', pass, 'V', -0.05, ...
                    'duration_s', 5, 'compliance_A', min(cBase, maxC), 'rest_after_s', 1); %#ok<AGROW>
            end
        end
end

segs = [s{:}];
if o.quick
    for k = 1:numel(segs)
        if strcmp(segs(k).kind, 'hold')
            segs(k).duration_s   = max(3, round(0.2 * segs(k).duration_s));
            segs(k).rest_after_s = min(1, segs(k).rest_after_s);
        end
    end
    plan.name = [name '_quick'];
    plan.description = [plan.description ' (QUICK: simulator rehearsal only)'];
end
plan.segs = segs;
end

% ------------------------------------------------------------------------
function o = local_opts(opts)
assert(isstruct(opts) && isscalar(opts), 'smtj_lr_explore_plans:BadOpts', 'opts must be a scalar struct.');
o = struct('R0_ohm', 35, 'quick', false, 'hold_s', [], 'biases_V', [], 'comp_cap_A', 0.105);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'smtj_lr_explore_plans:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end
assert(isnumeric(o.R0_ohm) && isscalar(o.R0_ohm) && isfinite(o.R0_ohm) && o.R0_ohm >= 8 && o.R0_ohm <= 2e4, ...
    'smtj_lr_explore_plans:BadR0', 'R0_ohm must be in [8, 20000] Ohm.');
assert(isnumeric(o.comp_cap_A) && isscalar(o.comp_cap_A) && o.comp_cap_A >= 1e-3 && o.comp_cap_A <= 0.105 + 1e-12, ...
    'smtj_lr_explore_plans:BadCompCap', 'comp_cap_A must be in [1e-3, 0.105] A.');
o.quick = logical(o.quick);
if ~isempty(o.biases_V)
    o.biases_V = double(o.biases_V(:)');
end
end

function c = local_comp(absV, R0, capA)
% 3.5x expected current (allows up to ~3x conductance nonlinear rise without false trip),
% floored at 1.5 mA (> check start 1 mA) and capped at capA (<= 105 mA).
iExp = max(absV, 0.05) / R0;
c = min(capA, max(1.5e-3, 3.5 * iExp));
end

function seg = local_check_seg(biasesV, nSamp, compMaxA)
startC = min(1e-3, compMaxA);
p = struct('biases_V', biasesV, 'n_samples', nSamp, 'contact_V', -0.01, ...
           'comp_start_A', startC, 'comp_factor', 3, 'change_warn', 0.5, ...
           'comp_max_A', max(startC, compMaxA));
seg = smtj_seg('check', 'check_init', 'role', 'check', 'V', 0, 'compliance_A', startC, 'params', p);
end

function v = local_default(x, d)
if isempty(x); v = d; else; v = double(x); end
end

function t = local_vt(v)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.3f', abs(v)), '.', 'p')];
end
