function plan = smtj_plan_check(plan, cfg)
%SMTJ_PLAN_CHECK  Refuse an sMTJ plan outside the approved envelope; estimate its duration.
%
%   plan = SMTJ_PLAN_CHECK(plan, cfg) throws smtj_plan_check:<id> on any
%   violation, otherwise sets
%       plan.seg_est_s   estimated duration of each segment [s]
%       plan.est_s       estimated duration of the plan [s]
%       plan.budget_s    1.5 x est_s + 120 s; RUN_SMTJ_TEST stops there
%
%   Envelope (user ceilings 2026-12-06: |V| 5 V, compliance 105 mA):
%       ceiling_V   <= 5 V and <= cfg.safety.max_abs_voltage; every bias of
%                   every segment (holds, check ladders, V_ref +- the largest
%                   delta) stays within it
%       max_comp_A  <= 0.105 A and <= 0.8 x cfg.safety.max_abs_current; every
%                   segment compliance <= max_comp_A
%       ramp_step_V <= 0.1 V; dmax_mV <= 100 mV; |delta| <= dmax_mV
%       allow_compliance only on 'prep' segments at |V| >= 1.9 V (+-2 V preps
%                   clamped at the compliance, as in the repo)
%       stop rules: all fields present; short_ohm >= cfg.safety.min_resistance;
%                   counts 1..5; zero_A (|I| allowed at 0 V) in (0, 10] mA;
%                   optional rule 7: drop_rel in (0, 1) together with
%                   drop_n in 1..5 (both or neither)
%       check:      comp_start_A <= 1 mA; optional comp_max_A in
%                   [comp_start_A, max_comp_A]
%       labels unique, letters / digits / '_'
%       Gibbs: J symmetric n x n with a zero diagonal (n <= 8), beta in
%                   (0, 10], pool_z in [0, 10], chop true or false
%       est_s < 0.9 x cfg.safety.max_test_duration
%
%   See also SMTJ_PLANS, SMTJ_PLAN_TEXT, RUN_SMTJ_TEST.

local_req(isstruct(plan) && isscalar(plan) && isfield(plan, 'segs'), 'BadPlan', 'plan must be a plan struct.');
local_req(local_pos(plan.ceiling_V) && plan.ceiling_V <= 5, 'Ceiling', ...
    'plan.ceiling_V = %g V must be in (0, 5] V.', plan.ceiling_V);
local_req(plan.ceiling_V <= cfg.safety.max_abs_voltage + 1e-12, 'Ceiling', ...
    'plan.ceiling_V = %g V is above cfg.safety.max_abs_voltage = %g V.', ...
    plan.ceiling_V, cfg.safety.max_abs_voltage);
local_req(local_pos(plan.max_comp_A) && plan.max_comp_A <= 0.105 + 1e-12, 'Compliance', ...
    'plan.max_comp_A = %g A must be in (0, 0.105] A.', plan.max_comp_A);
local_req(plan.max_comp_A <= 0.8 * cfg.safety.max_abs_current + 1e-12, 'Compliance', ...
    'plan.max_comp_A = %g A is above 0.8 x cfg.safety.max_abs_current = %g A.', ...
    plan.max_comp_A, 0.8 * cfg.safety.max_abs_current);
local_req(local_pos(plan.ramp_step_V) && plan.ramp_step_V <= 0.1 + 1e-12, 'Ramp', ...
    'plan.ramp_step_V = %g V must be in (0, 0.1] V.', plan.ramp_step_V);
local_req(local_pos(plan.dmax_mV) && plan.dmax_mV <= 100, 'Delta', ...
    'plan.dmax_mV = %g mV must be in (0, 100] mV.', plan.dmax_mV);
local_req(local_pos(plan.dt_est_s) && local_num(plan.set_overhead_s) && plan.set_overhead_s >= 0, ...
    'Timing', 'plan.dt_est_s must be > 0 and plan.set_overhead_s >= 0.');

st = plan.stop;
need = {'short_ohm', 'short_n', 'open_ohm', 'open_s', 'hit_n', 'bad_n', 'neg_n', 'r_min_V', 'zero_A', 'zero_n'};
local_req(isstruct(st) && isscalar(st) && all(isfield(st, need)), 'Stop', ...
    'plan.stop needs the fields %s.', strjoin(need, ', '));
local_req(local_pos(st.short_ohm) && st.short_ohm >= cfg.safety.min_resistance, 'Stop', ...
    'stop.short_ohm = %g Ohm must be >= cfg.safety.min_resistance = %g Ohm.', ...
    st.short_ohm, cfg.safety.min_resistance);
local_req(local_pos(st.open_ohm) && st.open_ohm > st.short_ohm && local_pos(st.open_s), 'Stop', ...
    'stop.open_ohm must exceed stop.short_ohm and stop.open_s must be > 0.');
cnt = [local_cnt(st.short_n), local_cnt(st.hit_n), local_cnt(st.bad_n), local_cnt(st.neg_n), local_cnt(st.zero_n)];
local_req(all(cnt >= 1 & cnt <= 5 & cnt == round(cnt)), 'Stop', ...
    'stop counts (short_n, hit_n, bad_n, neg_n, zero_n) must be integers in 1..5.');
local_req(local_pos(st.r_min_V) && st.r_min_V <= 0.1, 'Stop', 'stop.r_min_V must be in (0, 0.1] V.');
local_req(local_pos(st.zero_A) && st.zero_A <= 0.01, 'Stop', ...
    'stop.zero_A (|I| allowed at 0 V) must be in (0, 0.01] A.');
local_req(isfield(st, 'drop_rel') == isfield(st, 'drop_n'), 'Stop', ...
    'stop.drop_rel and stop.drop_n (rule 7) must be given together.');
if isfield(st, 'drop_rel')
    local_req(local_num(st.drop_rel) && st.drop_rel > 0 && st.drop_rel < 1, 'Stop', ...
        'stop.drop_rel = %g must be in (0, 1).', local_cnt(st.drop_rel));
    local_req(local_int(st.drop_n) && st.drop_n >= 1 && st.drop_n <= 5, 'Stop', ...
        'stop.drop_n must be an integer in 1..5.');
end

segs = plan.segs;
local_req(~isempty(segs), 'Empty', 'plan.segs is empty.');
labels = {segs.label};
local_req(numel(unique(labels)) == numel(labels), 'Labels', 'Segment labels must be unique.');

ceil_V = plan.ceiling_V + 1e-9;
est = zeros(1, numel(segs));
for k = 1:numel(segs)
    s = segs(k);
    id = sprintf('segment %d (%s)', k, s.label);
    local_req(any(strcmp(s.kind, {'check', 'hold', 'pcurve', 'gibbs'})), 'Kind', '%s: unknown kind.', id);
    local_req(~isempty(regexp(s.label, '^[A-Za-z][A-Za-z0-9_]*$', 'once')), 'Labels', ...
        '%s: label must use letters, digits and _ only.', id);
    local_req(ischar(s.role) && ischar(s.tag) && isempty(regexp([s.role s.tag], '[^A-Za-z0-9_.+-]', 'once')), ...
        'Labels', '%s: role and tag must use letters, digits and _ . + - only.', id);
    local_req(local_num(s.V) && abs(s.V) <= ceil_V, 'Voltage', ...
        '%s: |V| = %g V is above the plan ceiling %g V.', id, abs(s.V), plan.ceiling_V);
    local_req(local_pos(s.compliance_A) && s.compliance_A <= plan.max_comp_A + 1e-12, 'Compliance', ...
        '%s: compliance %g A must be in (0, %g] A.', id, s.compliance_A, plan.max_comp_A);
    local_req(islogical(s.allow_compliance) && isscalar(s.allow_compliance), 'Compliance', ...
        '%s: allow_compliance must be a logical scalar.', id);
    if s.allow_compliance
        local_req(strcmp(s.kind, 'hold') && strcmp(s.role, 'prep') && abs(s.V) >= 1.9, 'Compliance', ...
            '%s: allow_compliance is only allowed on +-2 V prep holds.', id);
    end
    local_req(local_num(s.rest_after_s) && s.rest_after_s >= 0 && s.rest_after_s <= 600, 'Timing', ...
        '%s: rest_after_s must be in [0, 600] s.', id);
    local_req(local_num(s.sample_period_s) && s.sample_period_s >= 0 && s.sample_period_s <= 10, 'Timing', ...
        '%s: sample_period_s must be in [0, 10] s.', id);
    p = s.params;
    switch s.kind
        case 'hold'
            local_req(local_pos(s.duration_s) && s.duration_s <= 3600, 'Timing', ...
                '%s: duration_s must be in (0, 3600] s.', id);
            local_req(abs(s.V) >= 0.05, 'Voltage', '%s: a hold needs |V| >= 0.05 V.', id);
            est(k) = local_ramp_t(s.V, plan) + s.duration_s + plan.set_overhead_s;
        case 'check'
            b = p.biases_V;
            local_req(isnumeric(b) && ~isempty(b) && all(isfinite(b)) && all(b ~= 0), 'Check', ...
                '%s: biases_V must be nonzero finite numbers.', id);
            local_req(all(abs(b) <= ceil_V), 'Voltage', '%s: a ladder bias is above the ceiling %g V.', ...
                id, plan.ceiling_V);
            local_req(local_int(p.n_samples) && p.n_samples >= 1 && p.n_samples <= 100, 'Check', ...
                '%s: n_samples must be an integer in 1..100.', id);
            local_req(local_num(p.contact_V) && p.contact_V ~= 0 && abs(p.contact_V) <= 0.05, 'Check', ...
                '%s: contact_V must be nonzero and within +-0.05 V.', id);
            local_req(local_pos(p.comp_start_A) && p.comp_start_A <= 1e-3, 'Compliance', ...
                '%s: comp_start_A must be in (0, 1e-3] A.', id);
            local_req(local_num(p.comp_factor) && p.comp_factor >= 1.5 && p.comp_factor <= 10, 'Check', ...
                '%s: comp_factor must be in [1.5, 10].', id);
            local_req(local_pos(p.change_warn), 'Check', '%s: change_warn must be > 0.', id);
            if isfield(p, 'comp_max_A')
                local_req(local_pos(p.comp_max_A) && p.comp_max_A >= p.comp_start_A && ...
                    p.comp_max_A <= plan.max_comp_A + 1e-12, 'Compliance', ...
                    '%s: comp_max_A must be in [comp_start_A, plan.max_comp_A].', id);
            end
            t = 1;
            for v = b
                t = t + local_ramp_t(v, plan) + p.n_samples * plan.dt_est_s + plan.set_overhead_s + 0.2;
            end
            est(k) = t;
        case 'pcurve'
            local_blockpars(p, id, plan, s.V);
            d = p.delta_mV;
            local_req(isnumeric(d) && numel(d) >= 3 && all(isfinite(d)) && all(abs(d) <= plan.dmax_mV), ...
                'Delta', '%s: delta_mV needs >= 3 finite values within +-%g mV.', id, plan.dmax_mV);
            local_req(abs(s.V) + max(abs(d)) / 1000 <= ceil_V, 'Voltage', ...
                '%s: V_ref + delta reaches %g V, above the ceiling %g V.', id, ...
                abs(s.V) + max(abs(d)) / 1000, plan.ceiling_V);
            local_req(local_int(p.n_rep) && p.n_rep >= 1 && p.n_rep <= 1000, 'Pcurve', ...
                '%s: n_rep must be an integer in 1..1000.', id);
            est(k) = local_ramp_t(s.V, plan) + p.settle_s + numel(d) * p.n_rep * local_block_t(p, plan);
        case 'gibbs'
            local_blockpars(p, id, plan, s.V);
            J = p.J;
            h = p.h(:)';
            n = numel(h);
            local_req(n >= 1 && n <= 8 && isequal(size(J), [n n]) && all(isfinite(J(:))) && ...
                all(isfinite(h)), 'Gibbs', '%s: J must be n x n and h of length n (1 <= n <= 8).', id);
            local_req(max(max(abs(J - J'))) < 1e-12 && all(diag(J) == 0), 'Gibbs', ...
                '%s: J must be symmetric with a zero diagonal.', id);
            local_req(local_pos(p.beta) && p.beta <= 10, 'Gibbs', '%s: beta must be in (0, 10].', id);
            local_req(local_int(p.sweeps) && p.sweeps >= 1 && p.sweeps <= 100000, 'Gibbs', ...
                '%s: sweeps must be a positive integer.', id);
            c = p.cal_delta_mV;
            local_req(isnumeric(c) && numel(unique(c)) >= 3 && all(abs(c) <= plan.dmax_mV), 'Delta', ...
                '%s: cal_delta_mV needs >= 3 distinct values within +-%g mV.', id, plan.dmax_mV);
            local_req(local_int(p.cal_n_rep) && p.cal_n_rep >= 1 && local_int(p.recal_n_rep) && ...
                p.recal_n_rep >= 1 && local_int(p.recal_every) && p.recal_every >= 0, 'Gibbs', ...
                '%s: cal_n_rep, recal_n_rep >= 1 and recal_every >= 0 must be integers.', id);
            local_req(local_pos(p.dmax_mV) && p.dmax_mV <= plan.dmax_mV, 'Delta', ...
                '%s: dmax_mV must be in (0, %g] mV.', id, plan.dmax_mV);
            local_req(abs(s.V) + max(p.dmax_mV, max(abs(c))) / 1000 <= ceil_V, 'Voltage', ...
                '%s: V_ref + dmax is above the ceiling %g V.', id, plan.ceiling_V);
            local_req(local_pos(p.w_min_mV) && p.w_max_mV > p.w_min_mV && p.d0_max_mV >= 0, 'Gibbs', ...
                '%s: need 0 < w_min_mV < w_max_mV and d0_max_mV >= 0.', id);
            local_req(isfield(p, 'pool_z') && local_num(p.pool_z) && p.pool_z >= 0 && p.pool_z <= 10, 'Gibbs', ...
                '%s: pool_z (recalibration pooling threshold) must be in [0, 10].', id);
            local_req(isfield(p, 'chop') && isscalar(p.chop) && (islogical(p.chop) || isnumeric(p.chop)) && ...
                any(p.chop == [0 1]), 'Gibbs', '%s: chop (random chopping) must be true or false.', id);
            nRecal = 0;
            if p.recal_every > 0; nRecal = floor((p.sweeps - 1) / p.recal_every); end
            nb = numel(c) * p.cal_n_rep + p.sweeps * n + nRecal * numel(c) * p.recal_n_rep;
            est(k) = local_ramp_t(s.V, plan) + p.settle_s + nb * local_block_t(p, plan);
    end
    est(k) = est(k) + 0.3 + s.rest_after_s * 1.1;    % configure, step down, rest
end

plan.seg_est_s = est;
plan.est_s = sum(est);
plan.budget_s = 1.5 * plan.est_s + 120;
local_req(plan.est_s < 0.9 * cfg.safety.max_test_duration, 'Duration', ...
    'Estimated %.0f s is above 0.9 x cfg.safety.max_test_duration = %.0f s.', ...
    plan.est_s, 0.9 * cfg.safety.max_test_duration);
end

% ------------------------------------------------------------------------
function local_blockpars(p, id, plan, V)
local_req(abs(V) >= 0.1, 'Voltage', '%s: |V_ref| must be >= 0.1 V.', id);
local_req(local_int(p.n_ref) && p.n_ref >= 1 && p.n_ref <= 50 && local_int(p.n_test) && ...
    p.n_test >= 1 && p.n_test <= 50, 'Block', '%s: n_ref and n_test must be integers in 1..50.', id);
local_req(local_int(p.n_avg) && p.n_avg >= 1 && p.n_avg <= p.n_test, 'Block', ...
    '%s: n_avg must be an integer in 1..n_test.', id);
local_req(ischar(p.baseline) && any(strcmp(p.baseline, {'block', 'ema'})), 'Block', ...
    '%s: baseline must be block or ema.', id);
local_req(local_pos(p.tau_B_s) && local_num(p.settle_s) && p.settle_s >= 0 && p.settle_s <= 60, 'Block', ...
    '%s: tau_B_s must be > 0 and settle_s in [0, 60] s.', id);
local_req(plan.dmax_mV <= 100, 'Delta', '%s: dmax above 100 mV.', id);
end

function t = local_block_t(p, plan)
t = (p.n_ref + p.n_test) * plan.dt_est_s + 2 * plan.set_overhead_s;
end

function t = local_ramp_t(V, plan)
t = ceil(abs(V) / plan.ramp_step_V - 1e-9) * (plan.dt_est_s + plan.set_overhead_s);
end

function local_req(tf, id, fmt, varargin)
if ~tf
    error(['smtj_plan_check:' id], fmt, varargin{:});
end
end

function tf = local_num(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v);
end

function tf = local_pos(v)
tf = local_num(v) && v > 0;
end

function tf = local_int(v)
tf = local_num(v) && v == round(v);
end

function v = local_cnt(v)
% a stop count as a number (NaN unless a finite numeric scalar)
if ~local_num(v); v = NaN; end
end
