function plan = smtj_hr_inc_plan(opts)
%SMTJ_HR_INC_PLAN  Incremental HR bias sweep up to +-1.50 V under 50 uA compliance (018S R4C4 HR).
%
%   plan = SMTJ_HR_INC_PLAN(opts) builds a plan struct validated by
%   SMTJ_PLAN_CHECK for RUN_SMTJ(@device_018S_R4C4_hr, mode, plan).
%   Tests whether 018S_R4C4_hr (~212 kOhm) stays in the HR regime or jumps
%   toward a lower-resistance state up to +-1.50 V while clamping any
%   transition safely at <= 50 uA (gemini.md Section 3.1-3.4).
%
%   opts fields:
%       quick   simulator rehearsal shortening (default false; refused in real)
%       hold_s  duration at each test bias [s] (default 15)
%       amps_V  positive amplitude ladder [V] (default [0.60 0.80 1.00 1.15 1.30 1.40 1.50])

if nargin < 1 || isempty(opts); opts = struct(); end
o = local_opts(opts);

cRead = 30e-6;   % [A] low-bias check & baseline reads
cPrep = 50e-6;   % [A] high-bias holds (<= 0.8 x 100 uA abort per gemini.md 3.1)

plan = struct( ...
    'name',           'hr_inc_1p5v', ...
    'description',    sprintf('Incremental HR stability/jump check up to +-%0.2f V (50 uA clamp, 0 V rest + -0.05/-0.20 V check each step)', max(o.amps_V)), ...
    'ceiling_V',      max(1.05, min(1.55, max(o.amps_V) + 0.05)), ...
    'max_comp_A',     cPrep, ...
    'ramp_step_V',    0.10, ...
    'dt_est_s',       0.085, ...
    'set_overhead_s', 0.02, ...
    'seed',           20261225, ...
    'dmax_mV',        60, ...
    'quick',          o.quick, ...
    'stop',           struct('short_ohm', 2e4, 'short_n', 3, ...
                             'open_ohm', 5e6, 'open_s', 5, ...
                             'hit_n', 1, 'bad_n', 3, 'neg_n', 3, ...
                             'r_min_V', 0.05, 'zero_A', 2e-7, 'zero_n', 3, ...
                             'drop_rel', 0.30, 'drop_n', 3), ...
    'segs',           [], ...
    'est_s',          NaN, ...
    'budget_s',       NaN);

s = {};
% 1. Initial lite check (-0.05, -0.10, -0.20, -0.50 V)
pChk = struct('biases_V', [-0.05 -0.10 -0.20 -0.50], 'n_samples', 5, ...
    'contact_V', -0.05, 'comp_start_A', 1e-5, 'comp_factor', 3, ...
    'change_warn', 0.5, 'comp_max_A', cRead);
s{end + 1} = smtj_seg('check', 'check_hr_lite', 'role', 'check', 'V', 0, ...
    'compliance_A', 1e-5, 'params', pChk);

% 2. Initial reference reads (-0.20 V 10 s and -0.05 V 5 s)
s{end + 1} = smtj_seg('hold', 'read_ref_init', 'role', 'read', 'tag', 'ref', ...
    'cycle', 0, 'V', -0.20, 'duration_s', 10, 'compliance_A', cRead, ...
    'rest_after_s', 2, 'info', struct('prep_V', 0, 'prep_s', 0, 'round', 0));
s{end + 1} = smtj_seg('hold', 'refbase_init', 'role', 'ref_base', 'tag', 'init', ...
    'cycle', 0, 'V', -0.05, 'duration_s', 5, 'compliance_A', cRead, 'rest_after_s', 2);

% 3. Incremental interleaved holds (-a then +a), each followed by 0 V rest,
%    -0.20 V read (8 s) and -0.05 V baseline check (5 s)
stepIdx = 0;
for a = o.amps_V
    for sg = [-1 1]
        v = sg * a;
        stepIdx = stepIdx + 1;
        if v > 0; tg = 'pos'; else; tg = 'neg'; end
        vt = local_vt(v);
        nfo = struct('prep_V', v, 'prep_s', o.hold_s, 'round', 1);
        s{end + 1} = smtj_seg('hold', sprintf('prep_%02d_%s', stepIdx, vt), ...
            'role', 'prep', 'tag', tg, 'cycle', 1, 'V', v, ...
            'duration_s', o.hold_s, 'compliance_A', cPrep, 'rest_after_s', 3, 'info', nfo); %#ok<AGROW>
        s{end + 1} = smtj_seg('hold', sprintf('read_%02d_%s', stepIdx, vt), ...
            'role', 'read', 'tag', ['after_' tg], 'cycle', 1, 'V', -0.20, ...
            'duration_s', 8, 'compliance_A', cRead, 'rest_after_s', 2, 'info', nfo); %#ok<AGROW>
        s{end + 1} = smtj_seg('hold', sprintf('ref_%02d_%s', stepIdx, vt), ...
            'role', 'ref_base', 'tag', vt, 'cycle', 1, 'V', -0.05, ...
            'duration_s', 5, 'compliance_A', cRead, 'rest_after_s', 1); %#ok<AGROW>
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
    plan.name = 'hr_inc_1p5v_quick';
    plan.description = [plan.description ' (QUICK: simulator rehearsal only)'];
end
plan.segs = segs;
end

% ------------------------------------------------------------------------
function o = local_opts(opts)
assert(isstruct(opts) && isscalar(opts), 'smtj_hr_inc_plan:BadOpts', 'opts must be a scalar struct.');
o = struct('quick', false, 'hold_s', 15, 'amps_V', [0.60 0.80 1.00 1.15 1.30 1.40 1.50]);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'smtj_hr_inc_plan:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end
o.quick = logical(o.quick);
o.amps_V = double(o.amps_V(:)');
assert(~isempty(o.amps_V) && all(o.amps_V >= 0.30 & o.amps_V <= 1.50 + 1e-12), ...
    'smtj_hr_inc_plan:BadAmps', 'amps_V must be in [0.30, 1.50] V.');
assert(isnumeric(o.hold_s) && isscalar(o.hold_s) && o.hold_s >= 3 && o.hold_s <= 60, ...
    'smtj_hr_inc_plan:BadHold', 'hold_s must be in [3, 60] s.');
end

function t = local_vt(v)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.2f', abs(v)), '.', 'p')];
end
