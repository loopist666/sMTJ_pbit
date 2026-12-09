function out = run_smtj_hr(runMode, planName, simOverrides, opts)
%RUN_SMTJ_HR  One run of the high-resistance (HR) plans on 018S R4C4 (simulator or 4200A).
%
%   out = RUN_SMTJ_HR(runMode, planName)
%   out = RUN_SMTJ_HR('sim', planName, simOverrides)
%   out = RUN_SMTJ_HR(runMode, planName, simOverrides, opts)
%
%   Inputs:
%       runMode      'sim'  rehearsal on SMTJSIMDEVICE with SMTJ_HR_SIM_DEFAULTS
%                    'real' the 4200A; only after the user approved
%                           smtj_hr_spec_table and the gates of
%                           device_018S_R4C4_hr were opened
%       planName     a plan of SMTJ_HR_PLANS, e.g. 'hr_check'
%       simOverrides SMTJSIMDEVICE parameters on top of SMTJ_HR_SIM_DEFAULTS
%                    ('sim' only; default struct())
%       opts         struct, any of:
%                    quick    false  shortened plan (simulator only)
%                    analyze  true   SMTJ_HR_ANALYZE on the run
%                    file     true   file the run with FILE_DATASET
%                    biases_V []     hr_native hold biases
%                    a_star_V []     hr_mlw_small / hr_mlw prep amplitude a*
%                    V_ref    -1.0   hr_ising* reference bias
%                    prep_V   []     hr_prob prep amplitude
%
%   The run goes through RUN_SMTJ with device_018S_R4C4_hr (plan check,
%   RUN_SMTJ_TEST, filing as NN_SMTJ-<plan>_<V>V under
%   analysis/<date>_018S_R4C4_hr_smtj_hr, then SMTJ_HR_ANALYZE). The plan
%   ceiling (1.05-1.55 V) becomes the run's voltage ceiling; the device file
%   keeps 5 V and the 100 uA abort; segment compliances are 10-50 uA.
%
%   Output: the RUN_SMTJ struct (status, verdict, reason, stop_kind, run_dir,
%   dataset_dir, plan, summary, analysis, sim_dir).
%
%   Usage (MATLAB -batch from the kit root):
%       setup_paths('zhengliang_lin'); run_smtj_hr('sim', 'hr_check')
%       setup_paths('zhengliang_lin'); run_smtj_hr('real', 'hr_check')
%       setup_paths('zhengliang_lin'); run_smtj_hr('real', 'hr_native', struct(), ...
%           struct('biases_V', [-0.3 -0.2 -0.1]))
%
%   See also SMTJ_HR_PLANS, SMTJ_HR_SIM_DEFAULTS, RUN_SMTJ, SMTJ_HR_ANALYZE,
%   SMTJ_HR_SELFTEST.

narginchk(2, 4);
if nargin < 3 || isempty(simOverrides); simOverrides = struct(); end
if nargin < 4 || isempty(opts); opts = struct(); end
runMode = validatestring(runMode, {'sim', 'real'});
if isstring(planName) && isscalar(planName); planName = char(planName); end
if ~ischar(planName) || isempty(planName)
    error('run_smtj_hr:BadPlan', 'planName must be a plan name of smtj_hr_plans.');
end
if ~isstruct(simOverrides) || ~isscalar(simOverrides)
    error('run_smtj_hr:BadOverrides', 'simOverrides must be a scalar struct.');
end
f = fieldnames(simOverrides);
if strcmp(runMode, 'real') && ~isempty(f)
    error('run_smtj_hr:BadOverrides', 'simOverrides is for the simulator only.');
end
bad = setdiff(f, fieldnames(SmtjSimDevice.defaults()));
if ~isempty(bad)
    error('run_smtj_hr:BadOverrides', 'Unknown simulator parameter(s): %s.', strjoin(bad(:)', ', '));
end
o = local_opts(opts);
plan = smtj_hr_plans(planName, struct('quick', o.quick, 'biases_V', o.biases_V, ...
    'a_star_V', o.a_star_V, 'V_ref', o.V_ref, 'prep_V', o.prep_V));

over = struct();
if strcmp(runMode, 'sim')
    over = smtj_hr_sim_defaults();
    for k = 1:numel(f)
        over.(f{k}) = simOverrides.(f{k});
    end
end
out = run_smtj(@device_018S_R4C4_hr, runMode, plan, over, struct('analyze', o.analyze, ...
    'file', o.file, 'label', 'smtj_hr', 'analyzer', 'smtj_hr_analyze'));
end

% ------------------------------------------------------------------------
function o = local_opts(opts)
if ~isstruct(opts) || ~isscalar(opts)
    error('run_smtj_hr:BadOpts', 'opts must be a scalar struct.');
end
o = struct('quick', false, 'analyze', true, 'file', true, 'biases_V', [], 'a_star_V', [], ...
    'V_ref', -1.0, 'prep_V', []);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('run_smtj_hr:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
o.quick = logical(o.quick);
o.analyze = logical(o.analyze);
o.file = logical(o.file);
end
