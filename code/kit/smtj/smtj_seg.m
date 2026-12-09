function seg = smtj_seg(kind, label, varargin)
%SMTJ_SEG  One segment of an sMTJ plan (see SMTJ_PLANS and RUN_SMTJ_TEST).
%
%   seg = SMTJ_SEG(kind, label, name, value, ...) returns a segment struct.
%
%   kind:
%       'check'   kit contact check, then a resistance ladder (params:
%                 biases_V, n_samples, contact_V, comp_start_A)
%       'hold'    constant bias V for duration_s (a prep, a reset, a write or
%                 a read)
%       'pcurve'  probability curve at V_ref = V (params: delta_mV, n_rep,
%                 n_ref, n_test, n_avg, baseline, tau_B_s)
%       'gibbs'   Ising p-bit Gibbs sampling at V_ref = V (params: problem,
%                 J, h, beta, sweeps, cal_delta_mV, cal_n_rep, recal_every,
%                 recal_n_rep, dmax_mV, w_min_mV, w_max_mV, d0_max_mV,
%                 n_ref, n_test, n_avg, baseline, tau_B_s)
%   label: unique name, letters, digits and '_' only.
%
%   Name-value fields (defaults):
%       role             char, '' (set from kind: check, hold, pcurve, gibbs)
%       tag              char, '' (e.g. after_pos, after_neg, w_m1p25)
%       cycle            0
%       V                0     [V] hold bias, or V_ref of pcurve / gibbs
%       duration_s       0     [s] hold duration
%       compliance_A     0.105 [A] SMU compliance of the segment
%       allow_compliance false true only for the clamped +-2 V preps
%       sample_period_s  0     [s] 0 = back to back (about 80 ms per reading)
%       rest_after_s     2     [s] 0 V rest after the segment
%       params           struct()
%       info             struct() free annotations (write_V, prep_V, ...)
%
%   An unknown name is an error.
%
%   See also SMTJ_PLANS, SMTJ_PLAN_CHECK, RUN_SMTJ_TEST.

kinds = {'check', 'hold', 'pcurve', 'gibbs'};
if ~ischar(kind) || ~any(strcmp(kind, kinds))
    error('smtj_seg:BadKind', 'kind must be check, hold, pcurve or gibbs.');
end
if ~ischar(label) || isempty(regexp(label, '^[A-Za-z][A-Za-z0-9_]*$', 'once'))
    error('smtj_seg:BadLabel', 'label "%s" must start with a letter and use letters, digits and _ only.', ...
        char(string(label)));
end
if mod(numel(varargin), 2) ~= 0
    error('smtj_seg:BadArgs', 'Name-value arguments must come in pairs.');
end

seg = struct('kind', kind, 'label', label, 'role', kind, 'tag', '', 'cycle', 0, ...
    'V', 0, 'duration_s', 0, 'compliance_A', 0.105, 'allow_compliance', false, ...
    'sample_period_s', 0, 'rest_after_s', 2, 'params', struct(), 'info', struct());

for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~ischar(name) || ~isfield(seg, name) || any(strcmp(name, {'kind', 'label'}))
        error('smtj_seg:UnknownField', 'Unknown segment field "%s".', char(string(name)));
    end
    seg.(name) = varargin{k + 1};
end
end
