function out = run_pbit_plan(cfgFcn, runMode, plan, compliance_A, simOverrides)
%RUN_PBIT_PLAN  One p-bit test run from a plan: checks, RUN_PBIT_TEST, filing, PBIT_REPORT.
%
%   out = RUN_PBIT_PLAN(cfgFcn, runMode, plan, compliance_A)
%   out = RUN_PBIT_PLAN(cfgFcn, 'sim', plan, compliance_A, simOverrides)
%
%   Inputs:
%       cfgFcn       device configuration function (handle or name), e.g.
%                    @device_052s_R2C2_pbit
%       runMode      'sim'  rehearsal on PBITSIMDEVICE, data in a temporary folder
%                    'real' the real 4200A; refused (error GatesClosed, before
%                           any bias) unless the device file itself sets
%                           cfg.safety.compliance_confirmed and limits_confirmed
%                           to true, i.e. after the run's specification table
%                           was approved
%       plan         struct (an unknown field is an error):
%           ceiling_V   [V] highest |V| of this run (required), at or below the
%                       device file's cfg.safety.max_abs_voltage; every explicit
%                       bias of the phases must be at or below it
%           phases      cell of RUN_PBIT_TEST phase structs (required)
%           label       analysis folder label (default 'telegraph')
%           stop_after_hits, short_ohm, short_points, open_ohm, open_s,
%           sample_interval_s, detector, budget_s, seed, final_read,
%           ref_levels_Ohm, slope_sign
%                       passed to cfg.pbit (defaults: RUN_PBIT_TEST)
%       compliance_A SMU compliance [A], at most 0.8 x the device file's
%                    cfg.safety.max_abs_current (its emergency abort limit)
%       simOverrides PBITSIMDEVICE parameters ('sim' only, default struct())
%
%   Output out: status ('completed' | 'aborted' | 'failed' | 'refused' | ...),
%   reason, run_dir, dataset_dir, summary, phases, sim_dir ('' in 'real').
%
%   The run directory stays in data/raw (the master copy, never changed). One
%   dataset folder NN_PBIT_<V>V (FILE_DATASET, V = the largest |V| applied) is
%   made in users/<user>/analysis/<date>_<device>_<label>/ (<temporary
%   folder>/analysis in 'sim') with the PBIT_REPORT plots and tables. Verdict
%   STOP only for a safety stop, a kit abort or a failed run; a phase that ends
%   without its goal (not_found, jumped, lost, ...) is data and passes. A run
%   refused before any bias leaves no dataset. Log lines start with PBIT.
%
%   See also RUN_PBIT_TEST, PBIT_REPORT, FILE_DATASET, PBIT_SELFTEST.

narginchk(4, 5);
if nargin < 5; simOverrides = struct(); end
if ischar(cfgFcn) || isstring(cfgFcn); cfgFcn = str2func(char(cfgFcn)); end
assert(isa(cfgFcn, 'function_handle'), 'run_pbit_plan:BadCfgFcn', ...
       'cfgFcn must be a function handle or the name of a configuration function.');
runMode = validatestring(runMode, {'sim', 'real'});
isSim = strcmp(runMode, 'sim');
assert(isstruct(simOverrides) && isscalar(simOverrides) && ...
       (isSim || isempty(fieldnames(simOverrides))), 'run_pbit_plan:BadOverrides', ...
       'simOverrides is for the simulator only.');
validateattributes(compliance_A, {'numeric'}, {'scalar', 'positive', 'finite'});
p = local_plan(plan);

dev = cfgFcn();                         % the device file as written
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && isequal(dev.safety.limits_confirmed, true))
    error('run_pbit_plan:GatesClosed', ['The confirmation gates of %s are closed. A real run needs the ' ...
           'spec table approved in chat; only then are cfg.safety.compliance_confirmed and ' ...
           'limits_confirmed set to true in the device file.'], func2str(cfgFcn));
end
iAbort = dev.safety.max_abs_current;    % its emergency abort limit
assert(compliance_A <= 0.8 * iAbort * (1 + 1e-9), 'run_pbit_plan:BigCompliance', ...
       'The compliance %.3g A is above 0.8 x the %.3g A abort limit of %s.', ...
       compliance_A, iAbort, func2str(cfgFcn));
assert(p.ceiling_V <= dev.safety.max_abs_voltage + 1e-9, 'run_pbit_plan:AboveDeviceCeiling', ...
       'plan.ceiling_V %.3f V is above the %.3f V ceiling of %s.', ...
       p.ceiling_V, dev.safety.max_abs_voltage, func2str(cfgFcn));
vols = local_volts(p.phases);
assert(all(abs(vols) <= p.ceiling_V + 1e-12), 'run_pbit_plan:AboveCeiling', ...
       'Every explicit bias of the phases must be at or below plan.ceiling_V = %.3f V (largest %.3f V).', ...
       p.ceiling_V, max(abs([vols, 0])));

[c, simDir] = local_base_cfg(dev, isSim, compliance_A, p.ceiling_V);
c.pbit = local_pbit(p, compliance_A);
if isSim; c.pbit.sim = simOverrides; end
devId = c.device.device_id;
if isSim
    outDir = fullfile(c.data_root, 'analysis');
else
    outDir = fullfile(c.project_root, 'users', c.user, 'analysis', ...
        [char(datetime('now', 'Format', 'yyyy-MM-dd')) '_' devId '_' p.label]);
end
out = struct('status', 'refused', 'reason', '', 'run_dir', '', 'dataset_dir', '', ...
             'summary', struct(), 'phases', struct([]), 'sim_dir', simDir);
types = cellfun(@(q) char(q.type), p.phases, 'UniformOutput', false);
fprintf('PBIT device=%s mode=%s ceiling=%.3f V compliance=%.3g A (abort %.3g A) phases=%s started %s\n', ...
        devId, runMode, p.ceiling_V, compliance_A, iAbort, strjoin(types, ' -> '), char(datetime('now')));
fprintf('PBIT options: %s\n', jsonencode(rmfield(c.pbit, 'phases')));
for k = 1:numel(p.phases)
    fprintf('PBIT phase %d spec: %s\n', k, jsonencode(p.phases{k}));
end
fprintf('PBIT output: %s\n', outDir);

try
    validate_config(c);
catch ex
    out.reason = ['configuration refused: ' ex.message];
    fprintf('PBIT STOP before any bias: %s\n', out.reason);
    return;
end

% ---- the run ------------------------------------------------------------
t1 = datetime('now');
try
    r = run_pbit_test(c);
catch ex
    why = sprintf('run_pbit_test error %s: %s', ex.identifier, ex.message);
    rd = local_newest_run(c.raw_root, devId, 'pbit_test', t1);
    out.reason = why;
    if isempty(rd)
        fprintf('PBIT STOP before any bias: %s\n', why);
        return;
    end
    out.status = 'failed';
    out.run_dir = rd;
    fprintf('PBIT run (ended by the error): %s\n', rd);
    fprintf('PBIT error report:\n%s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    out.dataset_dir = local_file(outDir, local_vmax(rd), rd, 'STOP', why, ...
                                 local_desc(p, compliance_A, c, 'ended by an error', why));
    if ~isempty(out.dataset_dir); local_report(rd, out.dataset_dir, c.pbit); end
    fprintf('PBIT STOP: %s (finished %s)\n', why, char(datetime('now')));
    if isSim; fprintf('PBIT sim data in %s\n', simDir); end
    return;
end

out.status = char(string(r.status));
out.run_dir = r.run_dir;
out.summary = r.summary;
out.phases = r.phases;
for k = 1:numel(r.phases)
    q = r.phases(k);
    fprintf('PBIT phase %d %s: %s (%s)\n', q.index, q.type, q.outcome, q.note);
end
fprintf('PBIT run: %s\n', r.run_dir);
s = r.summary;
stopKind = char(string(local_field(s, 'stop_kind', '')));
stopWhy = char(string(local_field(s, 'stop_reason', '')));
phTxt = char(string(local_field(s, 'phases', '')));
if ~isempty(fieldnames(s))
    fprintf(['PBIT summary: %s | V_found %.4f V, V50 %.4f V, w %.3g V, track end %.4f V | ' ...
             '%d points, %d holds, %.0f s (planned %.0f s) | read R %.4g -> %.4g Ohm | ' ...
             'levels %.4g / %.4g Ohm | vmax %.4f V | stop %s %s\n'], phTxt, s.V_found_V, ...
            s.V50_V, s.w_V, s.V_track_end_V, s.n_points, s.n_holds, s.duration_s, s.est_s, ...
            s.R_read_first_Ohm, s.R_read_final_Ohm, s.ref_low_Ohm, s.ref_high_Ohm, s.vmax_V, ...
            stopKind, stopWhy);
    if isSim
        fprintf('PBIT sim device at the end: V50 %.4f V, Rb %.4g Ohm, %g jump(s)\n', ...
                s.sim_V50_end_V, s.sim_Rb_end_Ohm, s.sim_jumps);
    end
end

% ---- verdict, filing and analysis (instrument idle) -----------------------
bad = any(strcmp(stopKind, {'safety', 'aborted'})) || ...
      any(strcmp(out.status, {'failed', 'aborted', 'stopped_by_user'}));
goals = {'ok', 'ready', 'found', 'done'};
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
    if any(strcmp(stopKind, {'safety', 'aborted'}))
        reason = ['stop criterion: ' stopWhy];
    else
        reason = sprintf('run status %s (%s)', out.status, endNote);
    end
    out.reason = reason;
end
vmax = local_field(s, 'vmax_V', 0);
if ~isfinite(vmax); vmax = 0; end
out.dataset_dir = local_file(outDir, vmax, r.run_dir, verdict, reason, ...
                             local_desc(p, compliance_A, c, phTxt, endNote));
if ~isempty(out.dataset_dir); local_report(r.run_dir, out.dataset_dir, c.pbit); end
if bad
    fprintf('PBIT STOP: %s (finished %s)\n', reason, char(datetime('now')));
else
    fprintf('PBIT DONE: %s (finished %s)\n', endNote, char(datetime('now')));
end
if isSim; fprintf('PBIT sim data in %s\n', simDir); end
end

% ------------------------------------------------------------------------
function p = local_plan(plan)
assert(isstruct(plan) && isscalar(plan), 'run_pbit_plan:BadPlan', 'plan must be a scalar struct.');
need = {'ceiling_V', 'phases'};
known = [need, {'label'}, local_pass()];
f = fieldnames(plan);
for k = 1:numel(f)
    assert(any(strcmp(f{k}, known)), 'run_pbit_plan:UnknownField', 'Unknown plan field "%s".', f{k});
end
for k = 1:numel(need)
    assert(isfield(plan, need{k}), 'run_pbit_plan:MissingField', 'plan.%s is required.', need{k});
end
p = plan;
if ~isfield(p, 'label'); p.label = 'telegraph'; end
validateattributes(p.ceiling_V, {'numeric'}, {'scalar', 'positive', 'finite'});
assert(ischar(p.label) && ~isempty(regexp(p.label, '^[A-Za-z0-9_]+$', 'once')), ...
       'run_pbit_plan:BadLabel', 'plan.label must be letters, digits and underscores.');
ph = p.phases;
if isstruct(ph); ph = num2cell(ph); end
assert(iscell(ph) && ~isempty(ph) && ...
       all(cellfun(@(q) isstruct(q) && isscalar(q) && isfield(q, 'type'), ph)), ...
       'run_pbit_plan:BadPhases', 'plan.phases must be a non-empty cell of phase structs with a type field.');
p.phases = ph(:).';
end

function f = local_pass()
% Plan fields handed to cfg.pbit unchanged.
f = {'stop_after_hits', 'short_ohm', 'short_points', 'open_ohm', 'open_s', ...
     'sample_interval_s', 'detector', 'budget_s', 'seed', 'final_read', ...
     'ref_levels_Ohm', 'slope_sign'};
end

function s = local_pbit(p, compliance_A)
s = struct();
s.phases = p.phases;                    % a cell: assigned, never through struct(...)
s.compliance_A = compliance_A;
s.label = p.label;
f = local_pass();
for k = 1:numel(f)
    if isfield(p, f{k}); s.(f{k}) = p.(f{k}); end
end
end

function v = local_volts(phases)
% Every explicit voltage of the phases (biases relative to a found V are checked
% by RUN_PBIT_TEST while it runs). A gibbs phase adds its set_V, its pre_V
% (when set) and its attempt range reset_sign * [v_lo, v_hi] (reset_sign
% defaults to -1).
v = zeros(1, 0);
for k = 1:numel(phases)
    q = phases{k};
    v = [v, local_get(q, 'biases_V'), local_get(q, 'v_start'), local_get(q, 'v_stop'), ...
         local_get(q, 'V_V'), local_get(q, 'set_V'), local_get(q, 'pre_V')]; %#ok<AGROW>
    lo = local_get(q, 'v_lo');
    hi = local_get(q, 'v_hi');
    if isscalar(lo) && isscalar(hi)
        sg = local_get(q, 'reset_sign');
        if ~isscalar(sg); sg = -1; end
        v = [v, sg * [lo, hi]]; %#ok<AGROW>
    end
    c = local_get(q, 'center_V');
    if isscalar(c) && isfinite(c)
        o = local_get(q, 'offsets_V');
        if isempty(o); o = [-0.01 0.01]; end        % RUN_PBIT_TEST default offsets
        v = [v, c, c + o]; %#ok<AGROW>
    end
    s0 = local_get(q, 'start_V');
    if isscalar(s0) && isfinite(s0)
        rg = local_get(q, 'range_V');
        if isempty(rg); rg = 0.015; end             % RUN_PBIT_TEST default range
        v = [v, s0 + [-1 1] * rg(1)]; %#ok<AGROW>
    end
end
v = v(isfinite(v));
end

function x = local_get(q, f)
x = zeros(1, 0);
if isfield(q, f) && isnumeric(q.(f)); x = double(reshape(q.(f), 1, [])); end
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
    c.sim.G_lrs = 2e-9;                     % PBITSIMDEVICE inside RUN_PBIT_TEST
    c.sim.v_set = 50;
    c.sim.v_reset = -50;
    c.sim.sigma_read = 0.02;
    c.safety.compliance_confirmed = true;   % the simulator only; a real run keeps
    c.safety.limits_confirmed = true;       % the device file's gates (checked above)
    fprintf('PBIT sim data in %s\n', simDir);
else
    c.mode.simulate_instrument = false;
    c.mode.dry_run = false;
end
end

function s = local_desc(p, compliance_A, c, phTxt, endNote)
types = cellfun(@(q) char(q.type), p.phases, 'UniformOutput', false);
s = sprintf(['p-bit test (run_pbit_test): phases %s, ceiling %.3f V, compliance %.3g A, ' ...
             'read %+.2f V; outcome %s; %s'], strjoin(types, ' -> '), p.ceiling_V, ...
            compliance_A, c.read.voltage, phTxt, endNote);
end

function d = local_file(outDir, V, runDir, verdict, reason, desc)
d = '';
try
    d = file_dataset(outDir, 'PBIT', V, runDir, verdict, reason, desc);
    fprintf('PBIT dataset: %s\n', d);
catch ex
    fprintf('PBIT filing failed (the data are kept in data/raw): %s\n', ex.message);
end
end

function local_report(runDir, d, pb)
% The report analyses the holds with the same PBIT_LEVELS settings as the
% run's decisions (plan.detector, e.g. min_rel_step for a small step).
try
    det = struct();
    if isfield(pb, 'detector') && isstruct(pb.detector); det = pb.detector; end
    rep = pbit_report(runDir, d, struct('detector', det));
    for k = 1:numel(rep.lines)
        fprintf('PBIT report %s\n', rep.lines{k});
    end
catch ex
    fprintf('PBIT report failed (the data are kept): %s\n', ex.message);
end
end

function v = local_vmax(rd)
% Largest |V| at bias in a run directory (0 when it has no data).
v = 0;
try
    T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    b = T.sample_kind == "bias";
    if any(b); v = max(abs(T.applied_voltage_V(b))); end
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
