function plan = smtj_wide_1p5v_plan(opts)
%SMTJ_WIDE_1P5V_PLAN  Wide-dynamic-range (12 Ohm .. 5 MOhm) incremental sweep to +-1.50 V.
%
%   plan = SMTJ_WIDE_1P5V_PLAN(opts) builds a plan struct validated by
%   SMTJ_PLAN_CHECK for RUN_SMTJ(@device_018S_R4C4_smtj, mode, plan).
%
%   Designed for exploratory characterization when 018S R4C4 sits in an
%   unknown high-resistance state (~200 kOhm) and may either exhibit
%   high-R fluctuations/switching OR jump back out into an intermediate
%   (100-5000 Ohm) or low-R (20-50 Ohm) state as |V| steps up to 1.50 V:
%     - Keeps low-R safety floor: short_ohm = 12 Ohm (min_resistance = 8 Ohm)
%     - Removes artificial 1 kOhm / 20 kOhm walls: open_ohm = 5 MOhm (5 s)
%     - Relaxed low-R standard compliance scaling with |V| (30 mA at 0.5 V
%       up to 100 mA at 1.50 V, <= 105 mA ceiling; hit_n = 3)
%     - Incremental 0.10 V ramp steps; interleaved holds at +-0.40, +-0.60,
%       +-0.80, +-1.00, +-1.15, +-1.30, +-1.40, +-1.50 V (15 s each), each
%       followed by 0 V rest (2 s) and a non-disturbing -0.10 V (5 s, 5 mA)
%       reference read to track whether state jumps are volatile or persistent.

if nargin < 1 || isempty(opts); opts = struct(); end
o = local_opts(opts);

plan = struct( ...
    'name',           's2_wide_1p5v', ...
    'description',    sprintf('Wide-range (12 Ohm..5 MOhm) incremental exploration to +-%0.2f V (low-R standard compliance <= 100 mA)', max(o.amps_V)), ...
    'ceiling_V',      max(0.55, min(1.55, max(o.amps_V) + 0.05)), ...
    'max_comp_A',     0.100, ...
    'ramp_step_V',    0.10, ...
    'dt_est_s',       0.085, ...
    'set_overhead_s', 0.02, ...
    'seed',           20261225, ...
    'dmax_mV',        60, ...
    'quick',          o.quick, ...
    'stop',           struct('short_ohm', 12, 'short_n', 3, ...
                             'open_ohm', 5e6, 'open_s', 5, ...
                             'hit_n', 3, 'bad_n', 3, 'neg_n', 3, ...
                             'r_min_V', 0.05, 'zero_A', 1e-3, 'zero_n', 3), ...
    'segs',           [], ...
    'est_s',          NaN, ...
    'budget_s',       NaN);

s = {};
% 1. Wide-range initial check: contact -0.02 V at 1 mA, ladder -0.05/+0.05, -0.10/+0.10, -0.20/+0.20 V
pChk = struct('biases_V', [-0.05 0.05 -0.10 0.10 -0.20 0.20], 'n_samples', 8, ...
    'contact_V', -0.02, 'comp_start_A', 1e-3, 'comp_factor', 3, ...
    'change_warn', 0.5, 'comp_max_A', 0.020);
s{end + 1} = smtj_seg('check', 'check_wide_init', 'role', 'check', 'V', 0, ...
    'compliance_A', 1e-3, 'params', pChk);

% 2. Initial reference read at -0.10 V (5 s, 5 mA compliance)
s{end + 1} = smtj_seg('hold', 'ref_00_init', 'role', 'ref_base', 'tag', 'init', ...
    'cycle', 0, 'V', -0.10, 'duration_s', 5, 'compliance_A', 5e-3, 'rest_after_s', 2);

% 3. Incremental interleaved holds (-a then +a), each followed by 0 V rest
%    and -0.10 V (5 s, 5 mA) reference read
stepIdx = 0;
for a = o.amps_V
    cStep = min(0.100, max(0.020, round(1000 * (a / 15)) / 1000)); % 27 mA @ 0.4V -> 100 mA @ 1.5V
    for sg = [-1 1]
        v = sg * a;
        stepIdx = stepIdx + 1;
        vt = local_vt(v);
        s{end + 1} = smtj_seg('hold', sprintf('exp_%02d_%s', stepIdx, vt), ...
            'role', 'noise', 'tag', vt, 'cycle', 1, 'V', v, ...
            'duration_s', o.hold_s, 'compliance_A', cStep, 'rest_after_s', 2); %#ok<AGROW>
        s{end + 1} = smtj_seg('hold', sprintf('ref_%02d_after_%s', stepIdx, vt), ...
            'role', 'ref_base', 'tag', vt, 'cycle', 1, 'V', -0.10, ...
            'duration_s', 5, 'compliance_A', 5e-3, 'rest_after_s', 1); %#ok<AGROW>
    end
end

segs = [s{:}];
if o.quick
    for k = 1:numel(segs)
        if strcmp(segs(k).kind, 'hold')
            segs(k).duration_s   = max(3, round(0.25 * segs(k).duration_s));
            segs(k).rest_after_s = 1;
        end
    end
    plan.name = 's2_wide_1p5v_quick';
    plan.description = [plan.description ' (QUICK: simulator rehearsal only)'];
end
plan.segs = segs;
end

% ------------------------------------------------------------------------
function o = local_opts(opts)
assert(isstruct(opts) && isscalar(opts), 'smtj_wide_1p5v_plan:BadOpts', 'opts must be a scalar struct.');
o = struct('quick', false, 'hold_s', 15, 'amps_V', [0.40 0.60 0.80 1.00 1.15 1.30 1.40 1.50]);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'smtj_wide_1p5v_plan:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end
o.quick = logical(o.quick);
o.amps_V = double(o.amps_V(:)');
assert(~isempty(o.amps_V) && all(o.amps_V >= 0.30 & o.amps_V <= 1.50 + 1e-12), ...
    'smtj_wide_1p5v_plan:BadAmps', 'amps_V must be in [0.30, 1.50] V.');
assert(isnumeric(o.hold_s) && isscalar(o.hold_s) && o.hold_s >= 3 && o.hold_s <= 60, ...
    'smtj_wide_1p5v_plan:BadHold', 'hold_s must be in [3, 60] s.');
end

function t = local_vt(v)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.2f', abs(v)), '.', 'p')];
end
