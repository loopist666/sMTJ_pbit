function lines = smtj_plan_text(plan)
%SMTJ_PLAN_TEXT  Human-readable table of an sMTJ plan, one char row per cell.
%
%   lines = SMTJ_PLAN_TEXT(plan) lists the envelope, the stop rules and every
%   segment (kind, label, role, tag, bias, duration, compliance, details and,
%   after SMTJ_PLAN_CHECK, the estimated time). Currents are printed in mA,
%   uA or nA, whichever reads best.
%
%   See also SMTJ_PLANS, SMTJ_HR_PLANS, SMTJ_PLAN_CHECK.

lines = {};
lines{end + 1} = sprintf('Plan %s: %s', plan.name, plan.description);
est = NaN;
if isfield(plan, 'est_s'); est = plan.est_s; end
bud = NaN;
if isfield(plan, 'budget_s'); bud = plan.budget_s; end
lines{end + 1} = sprintf(['ceiling %.2f V | max compliance %s | ramp %.2f V per step (one reading ' ...
    'per step), step down to 0 V | est %.1f min | budget %.1f min'], plan.ceiling_V, ...
    local_amp(plan.max_comp_A), plan.ramp_step_V, est / 60, bud / 60);
st = plan.stop;
lines{end + 1} = sprintf(['stop rules (|V| >= %g V): |R| < %g Ohm on %d readings | R < 0 on %d | ' ...
    'R > %g Ohm for %g s | %d compliance hits in a row | %d bad status in a row | ' ...
    '|I| > %s at 0 V on %d readings in a row | kit abort | budget'], ...
    st.r_min_V, st.short_ohm, st.short_n, st.neg_n, st.open_ohm, st.open_s, st.hit_n, st.bad_n, ...
    local_amp(st.zero_A), st.zero_n);
if isfield(st, 'drop_rel')
    lines{end + 1} = sprintf(['rule 7 (prep / write / reset holds): |R| < %.0f %% of the median of the ' ...
        'first 5 hold readings on %d readings in a row'], 100 * (1 - st.drop_rel), st.drop_n);
end
lines{end + 1} = sprintf('%3s %-6s %-26s %-10s %-9s %7s %6s %9s  %s', '#', 'kind', 'label', 'role', ...
    'tag', 'V', 'dur_s', 'comp', 'details');
for k = 1:numel(plan.segs)
    s = plan.segs(k);
    p = s.params;
    dur = NaN;
    switch s.kind
        case 'check'
            capTxt = '';
            if isfield(p, 'comp_max_A'); capTxt = sprintf(' (at most %s)', local_amp(p.comp_max_A)); end
            d = sprintf(['contact %+.3f V at %s, then ladder %s V, %d readings each, compliance %g x ' ...
                'I_expected%s'], p.contact_V, local_amp(p.comp_start_A), mat2str(p.biases_V), p.n_samples, ...
                p.comp_factor, capTxt);
        case 'hold'
            dur = s.duration_s;
            d = 'hold';
            if s.allow_compliance; d = 'hold, clamped at the compliance (allowed)'; end
        case 'pcurve'
            d = sprintf('delta %s mV x %d rep (random order), ref %d / test %d readings, %s baseline', ...
                mat2str(p.delta_mV), p.n_rep, p.n_ref, p.n_test, p.baseline);
        otherwise
            chopTxt = '';
            if isfield(p, 'chop') && p.chop; chopTxt = ', random chopping'; end
            d = sprintf(['%s beta %.2g, %d sweeps, cal %d deltas x %d rep, recal every %d (x %d rep, pooled ' ...
                'unless z > %g), |delta| <= %g mV%s'], p.problem, p.beta, p.sweeps, numel(p.cal_delta_mV), ...
                p.cal_n_rep, p.recal_every, p.recal_n_rep, p.pool_z, p.dmax_mV, chopTxt);
    end
    if isfield(plan, 'seg_est_s') && numel(plan.seg_est_s) >= k
        d = sprintf('%s (~%.0f s)', d, plan.seg_est_s(k));
    end
    lines{end + 1} = sprintf('%3d %-6s %-26s %-10s %-9s %+7.3f %6.0f %9s  %s', k, s.kind, s.label, ...
        s.role, s.tag, s.V, dur, local_amp(s.compliance_A), d); %#ok<AGROW>
end
end

% ------------------------------------------------------------------------
function s = local_amp(x)
% Current with a readable unit (mA, uA or nA).
a = abs(x);
if ~isfinite(a)
    s = sprintf('%g A', x);
elseif a >= 1e-3
    s = sprintf('%.4g mA', 1e3 * x);
elseif a >= 1e-6
    s = sprintf('%.4g uA', 1e6 * x);
else
    s = sprintf('%.4g nA', 1e9 * x);
end
end
