function out = run_smtj(cfgFcn, runMode, plan, simOverrides, opts)
%RUN_SMTJ  One sMTJ p-bit run: plan check, RUN_SMTJ_TEST, filing, SMTJ_ANALYZE.
%
%   out = RUN_SMTJ(cfgFcn, runMode, plan)
%   out = RUN_SMTJ(cfgFcn, 'sim', plan, simOverrides)
%   out = RUN_SMTJ(cfgFcn, runMode, plan, simOverrides, opts)
%
%   Inputs:
%       cfgFcn       device configuration function (handle or name), e.g.
%                    @device_018S_R4C4_smtj
%       runMode      'sim'  rehearsal on SMTJSIMDEVICE, data in a temporary folder
%                    'real' the 4200A; only after the spec table was approved
%       plan         plan name of SMTJ_PLANS (e.g. 'conform_small') or a plan struct
%       simOverrides SMTJSIMDEVICE parameters ('sim' only, default struct())
%       opts         struct, any of:
%                    quick    false   shortened named plan (simulator only)
%                    analyze  true    run the analysis on the run
%                    file     true    file the run with FILE_DATASET
%                    label    'smtj'  analysis series <date>_<device>_<label>
%                    analyzer 'smtj_analyze'  analysis function on the path,
%                                     called as ana = f(runDir, struct('out_dir', d))
%                                     and expected to return ana.lines
%
%   The device file's ceilings stay in force (|V| <= cfg.safety.max_abs_voltage,
%   plan.max_comp_A <= 0.8 x cfg.safety.max_abs_current); the run itself uses
%   the plan ceiling as cfg.safety.max_abs_voltage and starts at a compliance
%   of min(1 mA, the device file's read compliance) (each segment sets its
%   own, see RUN_SMTJ_TEST). In 'real' mode
%   the device file's confirmation gates (cfg.safety.compliance_confirmed,
%   limits_confirmed) must already be true; RUN_SMTJ opens them only for the
%   simulator, so VALIDATE_CONFIG refuses a real run while they are closed.
%
%   Output out: status ('completed' | 'aborted' | 'failed' | 'refused' |
%   'stopped_by_user'), verdict ('pass' | 'STOP'), reason, stop_kind,
%   run_dir, dataset_dir, plan (as checked), summary, analysis (SMTJ_ANALYZE
%   output or []), sim_dir ('' in 'real').
%
%   Verdict STOP for a safety stop, a kit abort, the time budget, an error or
%   a refused plan; a skipped Gibbs segment (calibration out of range) is
%   data. The run directory stays in data/raw (master copy, never changed);
%   the dataset folder NN_SMTJ-<plan>_<V>V (FILE_DATASET, V = the largest |V|
%   applied) holds copies and the SMTJ_ANALYZE output. Console lines start
%   with "SMTJ RUN".
%
%   See also RUN_SMTJ_TEST, SMTJ_PLANS, SMTJ_PLAN_CHECK, SMTJ_ANALYZE, SMTJ_SELFTEST.

narginchk(3, 5);
if nargin < 4 || isempty(simOverrides); simOverrides = struct(); end
if nargin < 5 || isempty(opts); opts = struct(); end
o = local_opts(opts);
if ischar(cfgFcn) || isstring(cfgFcn); cfgFcn = str2func(char(cfgFcn)); end
assert(isa(cfgFcn, 'function_handle'), 'run_smtj:BadCfgFcn', ...
       'cfgFcn must be a function handle or the name of a configuration function.');
runMode = validatestring(runMode, {'sim', 'real'});
isSim = strcmp(runMode, 'sim');
assert(isstruct(simOverrides) && isscalar(simOverrides) && ...
       (isSim || isempty(fieldnames(simOverrides))), 'run_smtj:BadOverrides', ...
       'simOverrides is for the simulator only.');
if ischar(plan) || isstring(plan)
    plan = smtj_plans(char(plan), struct('quick', o.quick));
elseif o.quick
    error('run_smtj:QuickStruct', 'opts.quick applies to named plans only.');
end
assert(isstruct(plan) && isscalar(plan) && isfield(plan, 'segs') && isfield(plan, 'quick'), ...
       'run_smtj:BadPlan', 'plan must be a plan name or a SMTJ_PLANS struct.');
if ~isSim && plan.quick
    error('run_smtj:QuickReal', 'Plan %s is a quick simulator rehearsal; it never runs on the 4200A.', plan.name);
end

dev = cfgFcn();                         % the device file as written
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && isequal(dev.safety.limits_confirmed, true))
    error('run_smtj:GatesClosed', ['The confirmation gates of %s are closed. A real run needs the spec ' ...
           'table approved in chat; only then are cfg.safety.compliance_confirmed and limits_confirmed ' ...
           'set to true in the device file.'], func2str(cfgFcn));
end
assert(plan.ceiling_V <= dev.safety.max_abs_voltage + 1e-9, 'run_smtj:AboveDeviceCeiling', ...
       'plan.ceiling_V %.3f V is above the %.3f V ceiling of %s.', plan.ceiling_V, ...
       dev.safety.max_abs_voltage, func2str(cfgFcn));
assert(plan.max_comp_A <= 0.8 * dev.safety.max_abs_current * (1 + 1e-9), 'run_smtj:BigCompliance', ...
       'plan.max_comp_A %.3g A is above 0.8 x the %.3g A abort limit of %s.', plan.max_comp_A, ...
       dev.safety.max_abs_current, func2str(cfgFcn));
[c, simDir] = local_cfg(dev, isSim, plan.ceiling_V);
devId = c.device.device_id;
out = struct('status', 'refused', 'verdict', 'STOP', 'reason', '', 'stop_kind', '', 'run_dir', '', ...
             'dataset_dir', '', 'plan', plan, 'summary', struct(), 'analysis', [], 'sim_dir', simDir);

try
    validate_config(c);
    plan = smtj_plan_check(plan, c);
catch ex
    out.reason = sprintf('refused before any bias: %s', ex.message);
    out.stop_kind = 'refused';
    fprintf('SMTJ RUN STOP before any bias (%s): %s\n', ex.identifier, ex.message);
    return;
end
out.plan = plan;

if isSim
    outDir = fullfile(c.data_root, 'analysis');
else
    outDir = fullfile(c.project_root, 'users', c.user, 'analysis', ...
        [char(datetime('now', 'Format', 'yyyy-MM-dd')) '_' devId '_' o.label]);
end
fprintf(['SMTJ RUN device=%s mode=%s plan=%s ceiling=%.3f V max compliance=%s (abort %s) ' ...
         'est %.1f min budget %.1f min started %s\n'], devId, runMode, plan.name, plan.ceiling_V, ...
        local_amp(plan.max_comp_A), local_amp(c.safety.max_abs_current), plan.est_s / 60, plan.budget_s / 60, ...
        char(datetime('now')));
L = smtj_plan_text(plan);
for k = 1:numel(L)
    fprintf('SMTJ RUN plan %s\n', L{k});
end
if isSim && ~isempty(fieldnames(simOverrides))
    fprintf('SMTJ RUN sim overrides: %s\n', jsonencode(simOverrides));
end
fprintf('SMTJ RUN output: %s\n', outDir);

% ---- the run ------------------------------------------------------------
t1 = datetime('now');
try
    r = run_smtj_test(c, plan, [], simOverrides);
catch ex
    why = sprintf('run_smtj_test error %s: %s', ex.identifier, ex.message);
    out.reason = why;
    out.stop_kind = 'error';
    rd = local_newest_run(c.raw_root, devId, ['smtj_' plan.name], t1);
    if isempty(rd)
        out.status = 'refused';
        fprintf('SMTJ RUN STOP before any bias: %s\n', why);
        return;
    end
    out.status = 'failed';
    out.run_dir = rd;
    fprintf('SMTJ RUN run (ended by the error): %s\n', rd);
    fprintf('SMTJ RUN error report:\n%s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    out = local_post(out, o, outDir, plan, rd, local_vmax(rd), 'STOP', why);
    fprintf('SMTJ RUN STOP: %s (finished %s)\n', why, char(datetime('now')));
    if isSim; fprintf('SMTJ RUN sim data in %s\n', simDir); end
    return;
end

out.status = char(string(r.status));
out.run_dir = r.run_dir;
out.summary = r.summary;
s = r.summary;
stopKind = char(string(local_field(s, 'stop_kind', '')));
stopWhy = char(string(local_field(s, 'stop_reason', '')));
out.stop_kind = stopKind;
fprintf(['SMTJ RUN summary: status %s | %d/%d segments | %d readings | %d decisions | max |V| %.3f V | ' ...
         'stop %s %s\n'], out.status, local_field(s, 'n_segments_done', 0), ...
        local_field(s, 'n_segments_planned', 0), local_field(s, 'n_readings', 0), ...
        local_field(s, 'n_decisions', 0), local_field(s, 'max_abs_V', 0), stopKind, stopWhy);
fprintf('SMTJ RUN run: %s\n', r.run_dir);

bad = ~isempty(stopKind) || ~strcmp(out.status, 'completed');
verdict = 'pass';
reason = '';
if bad
    verdict = 'STOP';
    if ~isempty(stopKind)
        reason = sprintf('stop (%s): %s', stopKind, stopWhy);
    else
        reason = sprintf('run status %s', out.status);
    end
end
out.reason = reason;
vmax = local_field(s, 'max_abs_V', 0);
if ~isfinite(vmax); vmax = 0; end
out = local_post(out, o, outDir, plan, r.run_dir, vmax, verdict, reason);
if bad
    fprintf('SMTJ RUN STOP: %s (finished %s)\n', reason, char(datetime('now')));
else
    fprintf('SMTJ RUN DONE: plan %s completed (finished %s)\n', plan.name, char(datetime('now')));
end
if isSim; fprintf('SMTJ RUN sim data in %s\n', simDir); end
end

% ------------------------------------------------------------------------
function o = local_opts(opts)
assert(isstruct(opts) && isscalar(opts), 'run_smtj:BadOpts', 'opts must be a scalar struct.');
o = struct('quick', false, 'analyze', true, 'file', true, 'label', 'smtj', 'analyzer', 'smtj_analyze');
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'run_smtj:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end
o.quick = logical(o.quick);
o.analyze = logical(o.analyze);
o.file = logical(o.file);
assert(ischar(o.label) && ~isempty(regexp(o.label, '^[A-Za-z0-9_]+$', 'once')), ...
       'run_smtj:BadLabel', 'opts.label must be letters, digits and underscores.');
if isstring(o.analyzer); o.analyzer = char(o.analyzer); end
assert(ischar(o.analyzer) && ~isempty(regexp(o.analyzer, '^[A-Za-z]\w*$', 'once')) && ...
       exist(o.analyzer, 'file') == 2, 'run_smtj:BadAnalyzer', ...
       'opts.analyzer must name an analysis function on the MATLAB path.');
end

function [c, simDir] = local_cfg(dev, isSim, ceiling_V)
c = dev;
c.safety.max_abs_voltage = ceiling_V;
c.read.compliance = min(1e-3, dev.read.compliance);   % first contact check; segments set their own
c.dc.compliance = min(1e-3, dev.dc.compliance);
c.pulse.compliance = min(1e-3, dev.pulse.compliance); % no kit pulses in these plans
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
    c.safety.compliance_confirmed = true;   % the simulator only; real runs keep the device file's gates
    c.safety.limits_confirmed = true;
    fprintf('SMTJ RUN sim data in %s\n', simDir);
else
    c.mode.simulate_instrument = false;
    c.mode.dry_run = false;
end
end

function out = local_post(out, o, outDir, plan, runDir, vmax, verdict, reason)
% Filing and analysis (instrument idle); failures here never touch the data.
out.verdict = verdict;
d = '';
if o.file
    kind = ['SMTJ-' strrep(plan.name, '_', '-')];
    desc = sprintf('sMTJ p-bit plan %s (%s): ceiling %.2f V, compliance up to %s', plan.name, ...
        plan.description, plan.ceiling_V, local_amp(plan.max_comp_A));
    try
        d = file_dataset(outDir, kind, vmax, runDir, verdict, reason, desc);
        fprintf('SMTJ RUN dataset: %s\n', d);
    catch ex
        fprintf('SMTJ RUN filing failed (the data are kept in data/raw): %s\n', ex.message);
    end
end
out.dataset_dir = d;
if ~o.analyze; return; end
if isempty(d)
    [~, rid] = fileparts(runDir);
    d = fullfile(outDir, ['analysis_' rid]);
end
try
    ana = feval(o.analyzer, runDir, struct('out_dir', d));
    out.analysis = ana;
    for k = 1:numel(ana.lines)
        fprintf('SMTJ ANA %s\n', ana.lines{k});
    end
catch ex
    fprintf('SMTJ RUN analysis failed (the data are kept): %s\n%s\n', ex.message, ...
        getReport(ex, 'extended', 'hyperlinks', 'off'));
end
end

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

function v = local_field(s, f, default)
v = default;
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)); v = s.(f); end
end

function v = local_vmax(rd)
% Largest |V_set| in a run directory (0 when it has no data).
v = 0;
try
    T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    v = max(abs(T.V_set_V), [], 'omitnan');
catch
end
if isempty(v) || ~isfinite(v); v = 0; end
end

function d = local_newest_run(rawRoot, deviceId, testName, tMin)
% Newest run directory of this test started at tMin or later.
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
