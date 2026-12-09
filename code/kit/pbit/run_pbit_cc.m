function out = run_pbit_cc(cfgFcn, runMode, plan, simOverrides)
%RUN_PBIT_CC  One constant-current p-bit run from a plan: checks, RUN_PBIT_CC_TEST, filing.
%
%   out = RUN_PBIT_CC(cfgFcn, runMode, plan)
%   out = RUN_PBIT_CC(cfgFcn, 'sim', plan, simOverrides)
%
%   Inputs:
%       cfgFcn       device configuration function (handle or name), e.g.
%                    @device_052s_R2C2_pbit. It must opt in to current
%                    sourcing (cfg.safety.max_source_current > 0)
%       runMode      'sim'  rehearsal on PBITSIMDEVICE, data in a temporary folder
%                    'real' the real 4200A; refused (error GatesClosed, before
%                           any bias) unless the device file itself sets
%                           cfg.safety.compliance_confirmed and limits_confirmed
%                           to true, i.e. after the run's specification table
%                           was approved
%       plan         struct (an unknown field is an error):
%           ceiling_V     [V] highest |V| of this run (required), at or below
%                         the device file's cfg.safety.max_abs_voltage
%           vcomp_V       [V] voltage compliance of the current source
%                         (required), at most 0.9 x ceiling_V
%           i_max_A       [A] largest current (required), at most the device
%                         file's cfg.safety.max_source_current and 0.8 x its
%                         cfg.safety.max_abs_current
%           compliance_A  [A] current compliance of the contact check and the
%                         reads (required), at most 0.8 x max_abs_current
%           phases        cell of RUN_PBIT_CC_TEST phase structs (required)
%           label         analysis folder label (default 'cc')
%           stop_after_hits, short_ohm, short_points, open_ohm, ti_every,
%           ti_tol, ti_bad_max, headroom_frac, headroom_n, sample_interval_s,
%           detector, ref_levels_Ohm, budget_s, final_read, ramp_down_step_A,
%           ramp_down_dwell_s
%                         passed to cfg.pbit_cc (defaults: RUN_PBIT_CC_TEST)
%       simOverrides PBITSIMDEVICE parameters ('sim' only, default struct())
%
%   Output out: status ('completed' | 'aborted' | 'failed' | 'refused' | ...),
%   reason, run_dir, dataset_dir, summary, phases, steps, sim_dir ('' in 'real').
%
%   The run directory stays in data/raw (the master copy, never changed). One
%   dataset folder NN_PBITCC_<V>V (FILE_DATASET, V = the largest |V| seen) is
%   made in users/<user>/analysis/<date>_<device>_<label>/ (<temporary
%   folder>/analysis in 'sim'), with the run's pbit_cc_*.png and pbit_cc_*.csv
%   copied to its top level. Verdict STOP for a safety stop, a kit abort, a
%   failed di_check or a failed run; a phase that ends without its goal
%   (not_found, headroom) is data and passes. A run refused before any bias
%   leaves no dataset. Log lines start with PBITCC.
%
%   See also RUN_PBIT_CC_TEST, SET_CURRENT, FILE_DATASET, PBIT_CC_SELFTEST.

narginchk(3, 4);
if nargin < 4; simOverrides = struct(); end
if ischar(cfgFcn) || isstring(cfgFcn); cfgFcn = str2func(char(cfgFcn)); end
assert(isa(cfgFcn, 'function_handle'), 'run_pbit_cc:BadCfgFcn', ...
       'cfgFcn must be a function handle or the name of a configuration function.');
runMode = validatestring(runMode, {'sim', 'real'});
isSim = strcmp(runMode, 'sim');
assert(isstruct(simOverrides) && isscalar(simOverrides) && ...
       (isSim || isempty(fieldnames(simOverrides))), 'run_pbit_cc:BadOverrides', ...
       'simOverrides is for the simulator only.');
p = local_plan(plan);

dev = cfgFcn();                         % the device file as written
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && isequal(dev.safety.limits_confirmed, true))
    error('run_pbit_cc:GatesClosed', ['The confirmation gates of %s are closed. A real run needs the ' ...
           'spec table approved in chat; only then are cfg.safety.compliance_confirmed and ' ...
           'limits_confirmed set to true in the device file.'], func2str(cfgFcn));
end
iAbort = dev.safety.max_abs_current;    % its emergency abort limit
iSrc = 0;
if isfield(dev.safety, 'max_source_current'); iSrc = dev.safety.max_source_current; end
assert(p.compliance_A <= 0.8 * iAbort * (1 + 1e-9), 'run_pbit_cc:BigCompliance', ...
       'plan.compliance_A %.3g A is above 0.8 x the %.3g A abort limit of %s.', ...
       p.compliance_A, iAbort, func2str(cfgFcn));
assert(p.ceiling_V <= dev.safety.max_abs_voltage + 1e-9, 'run_pbit_cc:AboveDeviceCeiling', ...
       'plan.ceiling_V %.3f V is above the %.3f V ceiling of %s.', ...
       p.ceiling_V, dev.safety.max_abs_voltage, func2str(cfgFcn));
assert(p.vcomp_V <= 0.9 * p.ceiling_V + 1e-12, 'run_pbit_cc:BigVcomp', ...
       'plan.vcomp_V %.3f V is above 0.9 x plan.ceiling_V = %.3f V.', p.vcomp_V, 0.9 * p.ceiling_V);
assert(iSrc > 0, 'run_pbit_cc:NoCurrentSource', ...
       '%s has not opted in to current sourcing (cfg.safety.max_source_current is 0).', func2str(cfgFcn));
assert(p.i_max_A <= iSrc * (1 + 1e-9) && p.i_max_A <= 0.8 * iAbort * (1 + 1e-9), ...
       'run_pbit_cc:BigCurrent', ...
       'plan.i_max_A %.4g A is above max_source_current %.4g A or 0.8 x the %.3g A abort limit.', ...
       p.i_max_A, iSrc, iAbort);

[c, simDir] = local_base_cfg(dev, isSim, p.compliance_A, p.ceiling_V);
c.pbit_cc = local_pbitcc(p);
if isSim; c.pbit_cc.sim = simOverrides; end
devId = c.device.device_id;
if isSim
    outDir = fullfile(c.data_root, 'analysis');
else
    outDir = fullfile(c.project_root, 'users', c.user, 'analysis', ...
        [char(datetime('now', 'Format', 'yyyy-MM-dd')) '_' devId '_' p.label]);
end
out = struct('status', 'refused', 'reason', '', 'run_dir', '', 'dataset_dir', '', ...
             'summary', struct(), 'phases', struct([]), 'steps', struct([]), 'sim_dir', simDir);
types = cellfun(@(q) char(q.type), p.phases, 'UniformOutput', false);
fprintf(['PBITCC device=%s mode=%s ceiling=%.3f V vcomp=%.3f V i_max=%.4g A (source limit %.4g A) ' ...
         'compliance=%.3g A (abort %.3g A) phases=%s started %s\n'], devId, runMode, p.ceiling_V, ...
        p.vcomp_V, p.i_max_A, iSrc, p.compliance_A, iAbort, strjoin(types, ' -> '), char(datetime('now')));
fprintf('PBITCC options: %s\n', jsonencode(rmfield(c.pbit_cc, 'phases')));
for k = 1:numel(p.phases)
    fprintf('PBITCC phase %d spec: %s\n', k, jsonencode(p.phases{k}));
end
fprintf('PBITCC output: %s\n', outDir);

try
    validate_config(c);
catch ex
    out.reason = ['configuration refused: ' ex.message];
    fprintf('PBITCC STOP before any bias: %s\n', out.reason);
    return;
end

% ---- the run ------------------------------------------------------------
t1 = datetime('now');
try
    r = run_pbit_cc_test(c);
catch ex
    why = sprintf('run_pbit_cc_test error %s: %s', ex.identifier, ex.message);
    rd = local_newest_run(c.raw_root, devId, 'pbit_cc_test', t1);
    out.reason = why;
    if isempty(rd)
        fprintf('PBITCC STOP before any bias: %s\n', why);
        return;
    end
    out.status = 'failed';
    out.run_dir = rd;
    fprintf('PBITCC run (ended by the error): %s\n', rd);
    fprintf('PBITCC error report:\n%s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    out.dataset_dir = local_file(outDir, local_vmax(rd), rd, 'STOP', why, ...
                                 local_desc(p, c, 'ended by an error', why));
    fprintf('PBITCC STOP: %s (finished %s)\n', why, char(datetime('now')));
    if isSim; fprintf('PBITCC sim data in %s\n', simDir); end
    return;
end

out.status = char(string(r.status));
out.run_dir = r.run_dir;
out.summary = r.summary;
out.phases = r.phases;
out.steps = r.steps;
for k = 1:numel(r.phases)
    q = r.phases(k);
    fprintf('PBITCC phase %d %s: %s (%s)\n', q.index, q.type, q.outcome, q.note);
end
fprintf('PBITCC run: %s\n', r.run_dir);
s = r.summary;
stopKind = char(string(local_field(s, 'stop_kind', '')));
stopWhy = char(string(local_field(s, 'stop_reason', '')));
phTxt = char(string(local_field(s, 'phases', '')));
if ~isempty(fieldnames(s))
    fprintf(['PBITCC summary: %s | contact R %.4g Ohm, read R %.4g -> %.4g Ohm | di %g: V/I %.4g Ohm ' ...
             '(ref %.4g Ohm) | %d switching step(s) %.4g-%.4g mA, I_best %.4g mA (P_hiR %.3f) | ' ...
             'hold %.4g mA %.0f s: P_hiR %.3f, %g transitions, %g/%g windows switching, ' ...
             'V %.4f -> %.4f V | vmax %.4f V, imax %.4g mA | %d points, %.0f s (planned %.0f s) | ' ...
             'stop %s %s\n'], phTxt, s.R_contact_Ohm, s.R_read_first_Ohm, s.R_read_final_Ohm, ...
            s.di_pass, s.di_R_Ohm, s.di_R_ref_Ohm, s.n_switch_steps, 1e3 * s.I_switch_first_A, ...
            1e3 * s.I_switch_last_A, 1e3 * s.I_best_A, s.best_p_hiR, 1e3 * s.hold_I_A, s.hold_s, ...
            s.hold_p_hiR, s.hold_n_trans, s.hold_switch_windows, s.hold_windows, s.hold_V_first_V, ...
            s.hold_V_last_V, s.vmax_V, 1e3 * s.imax_A, s.n_points, s.duration_s, s.est_s, ...
            stopKind, stopWhy);
    if isSim; fprintf('PBITCC sim device at the end: Rb %.4g Ohm\n', s.sim_Rb_end_Ohm); end
end

% ---- verdict and filing (instrument idle) --------------------------------
bad = any(strcmp(stopKind, {'safety', 'aborted', 'di_fail'})) || ...
      any(strcmp(out.status, {'failed', 'aborted', 'stopped_by_user'}));
goals = {'ok', 'found', 'done'};
if ~isempty(stopKind)
    endNote = sprintf('%s: %s', stopKind, stopWhy);
elseif isempty(r.phases)
    endNote = sprintf('no phase ran (status %s)', out.status);
elseif ~any(strcmp(r.phases(end).outcome, goals))
    q = r.phases(end);
    endNote = sprintf('phase %d %s ended %s: %s', q.index, q.type, q.outcome, q.note);
else
    endNote = 'every phase reached its goal';
end
out.reason = endNote;
reason = '';
verdict = 'pass';
if bad
    verdict = 'STOP';
    if any(strcmp(stopKind, {'safety', 'aborted', 'di_fail'}))
        reason = ['stop criterion: ' stopWhy];
    else
        reason = sprintf('run status %s (%s)', out.status, endNote);
    end
    out.reason = reason;
end
vmax = local_field(s, 'vmax_V', 0);
if ~isfinite(vmax); vmax = 0; end
out.dataset_dir = local_file(outDir, vmax, r.run_dir, verdict, reason, local_desc(p, c, phTxt, endNote));
if bad
    fprintf('PBITCC STOP: %s (finished %s)\n', reason, char(datetime('now')));
else
    fprintf('PBITCC DONE: %s (finished %s)\n', endNote, char(datetime('now')));
end
if isSim; fprintf('PBITCC sim data in %s\n', simDir); end
end

% ------------------------------------------------------------------------
function p = local_plan(plan)
assert(isstruct(plan) && isscalar(plan), 'run_pbit_cc:BadPlan', 'plan must be a scalar struct.');
need = {'ceiling_V', 'vcomp_V', 'i_max_A', 'compliance_A', 'phases'};
known = [need, {'label'}, local_pass()];
f = fieldnames(plan);
for k = 1:numel(f)
    assert(any(strcmp(f{k}, known)), 'run_pbit_cc:UnknownField', 'Unknown plan field "%s".', f{k});
end
for k = 1:numel(need)
    assert(isfield(plan, need{k}), 'run_pbit_cc:MissingField', 'plan.%s is required.', need{k});
end
p = plan;
if ~isfield(p, 'label'); p.label = 'cc'; end
validateattributes(p.ceiling_V, {'numeric'}, {'scalar', 'positive', 'finite'});
validateattributes(p.vcomp_V, {'numeric'}, {'scalar', 'positive', 'finite'});
validateattributes(p.i_max_A, {'numeric'}, {'scalar', 'positive', 'finite'});
validateattributes(p.compliance_A, {'numeric'}, {'scalar', 'positive', 'finite'});
assert(ischar(p.label) && ~isempty(regexp(p.label, '^[A-Za-z0-9_]+$', 'once')), ...
       'run_pbit_cc:BadLabel', 'plan.label must be letters, digits and underscores.');
ph = p.phases;
if isstruct(ph); ph = num2cell(ph); end
assert(iscell(ph) && ~isempty(ph) && ...
       all(cellfun(@(q) isstruct(q) && isscalar(q) && isfield(q, 'type'), ph)), ...
       'run_pbit_cc:BadPhases', 'plan.phases must be a non-empty cell of phase structs with a type field.');
p.phases = ph(:).';
end

function f = local_pass()
% Plan fields handed to cfg.pbit_cc unchanged.
f = {'stop_after_hits', 'short_ohm', 'short_points', 'open_ohm', 'ti_every', 'ti_tol', ...
     'ti_bad_max', 'headroom_frac', 'headroom_n', 'sample_interval_s', 'detector', ...
     'ref_levels_Ohm', 'budget_s', 'final_read', 'ramp_down_step_A', 'ramp_down_dwell_s'};
end

function s = local_pbitcc(p)
s = struct();
s.phases = p.phases;                    % a cell: assigned, never through struct(...)
s.vcomp_V = p.vcomp_V;
s.i_max_A = p.i_max_A;
s.compliance_A = p.compliance_A;
s.label = p.label;
f = local_pass();
for k = 1:numel(f)
    if isfield(p, f{k}); s.(f{k}) = p.(f{k}); end
end
end

function v = local_field(s, f, default)
v = default;
if isstruct(s) && isfield(s, f); v = s.(f); end
end

function [c, simDir] = local_base_cfg(dev, isSim, compliance_A, ceiling_V)
c = dev;
c.safety.max_abs_voltage = ceiling_V;
c.dc.compliance = compliance_A;
c.read.compliance = compliance_A;
c.pulse.compliance = compliance_A;          % no pulses here; kept at the approved value
c.mode.require_user_confirmation = false;   % -batch cannot answer prompts
simDir = '';
if isSim
    c.mode.simulate_instrument = true;
    c.mode.dry_run = true;
    simDir = tempname;
    c.data_root = simDir;
    c.raw_root = fullfile(simDir, 'raw');
    c.metadata_root = fullfile(simDir, 'metadata');
    c.log_root = fullfile(simDir, 'logs');
    c.sim.G_hrs = 1e-9;                     % the kit's simulator, replaced by
    c.sim.G_lrs = 2e-9;                     % PBITSIMDEVICE inside RUN_PBIT_CC_TEST
    c.sim.v_set = 50;
    c.sim.v_reset = -50;
    c.sim.sigma_read = 0.02;
    c.safety.compliance_confirmed = true;   % the simulator only; a real run keeps
    c.safety.limits_confirmed = true;       % the device file's gates (checked above)
    fprintf('PBITCC sim data in %s\n', simDir);
else
    c.mode.simulate_instrument = false;
    c.mode.dry_run = false;
end
end

function s = local_desc(p, c, phTxt, endNote)
types = cellfun(@(q) char(q.type), p.phases, 'UniformOutput', false);
s = sprintf(['p-bit constant-current test (run_pbit_cc_test): phases %s, ceiling %.3f V, ' ...
             'vcomp %.3f V, i_max %.4g A, compliance %.3g A, read %+.2f V; outcome %s; %s'], ...
            strjoin(types, ' -> '), p.ceiling_V, p.vcomp_V, p.i_max_A, p.compliance_A, ...
            c.read.voltage, phTxt, endNote);
end

function d = local_file(outDir, V, runDir, verdict, reason, desc)
% FILE_DATASET, then the run's pbit_cc plots and tables at the top level.
d = '';
try
    d = file_dataset(outDir, 'PBITCC', V, runDir, verdict, reason, desc);
    fprintf('PBITCC dataset: %s\n', d);
catch ex
    fprintf('PBITCC filing failed (the data are kept in data/raw): %s\n', ex.message);
    return;
end
L = [dir(fullfile(runDir, 'pbit_cc_*.png')); dir(fullfile(runDir, 'pbit_cc_*.csv'))];
for k = 1:numel(L)
    try
        copyfile(fullfile(runDir, L(k).name), fullfile(d, L(k).name));
    catch ex
        fprintf('PBITCC could not copy %s: %s\n', L(k).name, ex.message);
    end
end
end

function v = local_vmax(rd)
% Largest |V| in a run directory (0 when it has no data).
v = 0;
try
    T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    a = abs(T.applied_voltage_V);
    a = a(isfinite(a));
    if ~isempty(a); v = max(a); end
catch
end
if ~isfinite(v); v = 0; end
end

function d = local_newest_run(rawRoot, deviceId, testName, tMin)
% Newest run directory of this test named as started at tMin or later.
d = '';
L = dir(fullfile(rawRoot, ['*_device_' deviceId '_' testName]));
L = L([L.isdir]);
if isempty(L); return; end
nm = {L.name};
L = L(~cellfun(@isempty, regexp(nm, '^\d{4}-\d{2}-\d{2}_\d{6}_', 'once')));
if isempty(L); return; end
tRun = datetime(cellfun(@(x) x(1:17), {L.name}, 'UniformOutput', false), ...
                'InputFormat', 'yyyy-MM-dd_HHmmss');
L = L(tRun >= tMin - seconds(1));
if isempty(L); return; end
[~, kk] = max([L.datenum]);
d = fullfile(rawRoot, L(kk).name);
end
