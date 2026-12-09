function result = run_pbit_cc_test(cfg, inst)
%RUN_PBIT_CC_TEST  p-bit telegraph test under a constant current (SMU current source).
%
%   result = RUN_PBIT_CC_TEST(cfg)        configuration with a cfg.pbit_cc block
%   result = RUN_PBIT_CC_TEST(cfg, inst)  reuse an open session
%
%   Under a voltage bias the resistance of 052s R2C2 drifted up, the current
%   fell and the telegraph stopped within minutes. This test holds the current
%   instead (SET_CURRENT, KXCI DI) and reads the device voltage (MEASURE_VOLTAGE,
%   TV); R = V / I_set. Phases:
%
%     check     contact check (+0.05 V) and one read at cfg.read.voltage
%     di_check  is the current source real? A block at 0 A, a block at
%               i_test_A (low voltage compliance), back to 0 A; TV and TI at
%               every sample. Passes when at 0 A |TI| and |TV| are near 0, at
%               i_test_A TI is positive and within i_tol, TV is positive, no
%               compliance hit, and V / I is within r_tol of the contact (else
%               read) resistance. A failure stops the run (stop_kind 'di_fail')
%     ramp      step the current from i_start_A to i_stop_A, dwell_s each
%     ladder    steps of i_step_A from i_start_A to i_stop_A, dwell_s each,
%               PBIT_LEVELS on R(t) after settle_s. Ends 'found' (switching
%               seen and then sat_steps steps without, or i_stop_A reached),
%               'headroom' or 'not_found'. I_best = the switching step with
%               P_hiR closest to 0.5
%     hold      one long hold at I_A (NaN = I_best), windows of window_s
%
%   Headroom: when the median of the last headroom_n readings, or the 95th
%   percentile of a step or hold window, is above headroom_frac x vcomp_V, the
%   step ends and the phase ends 'headroom' (a ladder that has found switching
%   ends 'found'). That is data: the current cannot go higher at this vcomp_V.
%
%   Stop criteria (status 'aborted', reason 'stop criterion: ...'): instrument
%   status other than ok; stop_after_hits consecutive voltage compliance hits
%   (open contact or R too high: V pinned at vcomp_V); V / I_set below
%   short_ohm on short_points consecutive samples (short or reversed source);
%   TI off by more than ti_tol (relative) on ti_bad_max consecutive checks; a
%   failed di_check; the kit's own aborts. budget_s ends the run normally
%   (status completed, stop_kind 'budget').
%
%   At the end the current goes to 0 A in ramp_down_step_A steps (straight to
%   0 A after a safety stop or an abort), then 0 V, a final read (not after a
%   safety stop, an abort or a dry run), 0 V and the output off.
%
%   cfg.pbit_cc fields (unknown field = error):
%       phases        cell (or struct array) of phase structs [required]
%       vcomp_V       [V] voltage compliance of the current source, at most
%                     0.9 x cfg.safety.max_abs_voltage [required]
%       i_max_A       [A] largest current of any phase, at most
%                     cfg.safety.max_source_current (> 0) [required]
%       compliance_A  [A] current compliance of the contact check and the
%                     reads, in (0, cfg.safety.max_abs_current] [required]
%       label 'pbit_cc', stop_after_hits 5, short_ohm 20, short_points 3,
%       open_ohm 1e6 (read after the contact check), ti_every 10 (a TI at the
%       first and every ti_every-th reading), ti_tol 0.2, ti_bad_max 3,
%       headroom_frac 0.95, headroom_n 10, sample_interval_s 0, detector
%       struct() (PBIT_LEVELS settings), ref_levels_Ohm [], budget_s (0.9
%       cfg.safety.max_test_duration), final_read true, ramp_down_step_A 1e-3,
%       ramp_down_dwell_s 0.5, sim struct() (PBITSIMDEVICE parameters,
%       simulator only), save_plot true
%   Phase fields (defaults; currents in A, times in s):
%       check     -
%       di_check  i_test_A 1e-4, vcomp_V 0.2 (at most cfg.pbit_cc.vcomp_V),
%                 n_samples 5, settle_s 0.5, i_tol 0.1, r_tol 0.25, zero_i_A
%                 5e-6, zero_v_V 0.02. Must come after check and before any
%                 ramp, ladder or hold
%       ramp      i_stop_A [required], i_start_A NaN (= i_step_A), i_step_A
%                 1e-3, dwell_s 3, settle_s 0.5
%       ladder    i_start_A, i_stop_A [required], i_step_A 1e-4, dwell_s 30,
%                 settle_s 1, sat_steps 3
%       hold      duration_s [required], I_A NaN (= I_best), window_s 20,
%                 settle_s 1
%   Currents are positive (out of the SMU into probe 1).
%
%   Files in the run directory: measurement_data.csv (one row per reading;
%   sample_kind contact / read / di / bias / rampdown; applied_voltage_V is
%   the programmed voltage in voltage mode and the TV reading in current
%   mode), pbit_cc_steps.csv (one row per ramp / ladder step and per hold),
%   pbit_cc_windows.csv (one row per hold window), pbit_cc_run.png,
%   pbit_cc_steps.png, and the kit's metadata and summary.
%
%   result fields: phases (index, type, outcome, note, t_start_s, t_end_s),
%   steps, windows, summary (scalars: see LOCAL_SUMMARY).
%
%   Instrument side effects: forces the currents of the phases; returns to
%   0 A and 0 V with the output off.
%
%   See also RUN_PBIT_CC, SET_CURRENT, MEASURE_VOLTAGE, PBIT_LEVELS,
%   PBITSIMDEVICE, PBIT_CC_SELFTEST.

narginchk(1, 2);
if nargin < 2; inst = []; end

% ---- parameters, estimate and limit checks BEFORE connecting -------------
if ~isfield(cfg, 'pbit_cc') || ~isstruct(cfg.pbit_cc)
    error('run_pbit_cc_test:MissingConfig', 'cfg.pbit_cc struct is required.');
end
p = local_params(cfg.pbit_cc, cfg);
estS = local_estimate(p);
if estS > 0.9 * cfg.safety.max_test_duration
    error('run_pbit_cc_test:TooLong', ...
          'Planned %.0f s exceeds 90%% of cfg.safety.max_test_duration (%.0f s).', ...
          estS, cfg.safety.max_test_duration);
end
if p.budget_s < estS
    fprintf('run_pbit_cc_test: budget %.0f s is below the planned %.0f s; the run ends at the budget.\n', ...
            p.budget_s, estS);
end
check_voltage_limit(p.vcomp_V, cfg);
check_voltage_limit(cfg.read.voltage, cfg);

% ---- SKELETON: validate, run directory, connect, output-off guard --------
cfgKit = cfg;
cfgKit.pbit_cc.phases = local_phase_view(p.phases);
[run, inst, guard] = begin_measurement(cfgKit, 'pbit_cc_test', inst); %#ok<ASGLU>

result = struct('phases', struct([]), 'steps', struct([]), 'windows', struct([]), 'summary', struct());
status = 'completed';
reason = '';

try
    types = cellfun(@(q) q.type, p.phases, 'UniformOutput', false);
    ok = confirm_step(cfg, 'p-bit constant-current test', { ...
        sprintf('device_id    : %s', cfg.device.device_id), ...
        sprintf('phases       : %s', strjoin(types, ' -> ')), ...
        sprintf('current      : up to %.4g A (source limit %.4g A)', p.i_max_A, ...
                cfg.safety.max_source_current), ...
        sprintf('v compliance : %.3f V (ceiling %.3f V), stop after %d consecutive hit(s)', ...
                p.vcomp_V, cfg.safety.max_abs_voltage, p.stop_after_hits), ...
        sprintf('short        : V/I < %g Ohm x%d samples', p.short_ohm, p.short_points), ...
        sprintf('read         : %+.3f V, compliance %.4g A', cfg.read.voltage, p.compliance_A), ...
        sprintf('planned time : %.0f s (budget %.0f s)', estS, p.budget_s)});
    if ~ok
        result = finish_measurement(run, cfgKit, inst, result, 'stopped_by_user', ...
            'operator declined the checkpoint');
        return;
    end
    if inst.Simulate && ~(isa(inst.Sim, 'PbitSimDevice') && isempty(fieldnames(p.sim)))
        inst.Sim = PbitSimDevice(p.sim);
    end

    % ---- TEST-SPECIFIC: the phases ---------------------------------------
    cfgRun = cfg;
    cfgRun.read.compliance = p.compliance_A;
    configure_instruments(inst, cfgRun, 'read');
    ctx = local_ctx(run, cfgRun, p, inst);
    for k = 1:numel(p.phases)
        ph = p.phases{k};
        ctx.iPhase = k;
        ctx.phaseType = ph.type;
        ctx.iStep = 0;
        t1 = ctx.clk() - ctx.tStart;
        switch ph.type
            case 'check';    [ctx, out, note] = local_check(ctx);
            case 'di_check'; [ctx, out, note] = local_di_check(ctx, ph);
            case 'ramp';     [ctx, out, note] = local_ramp(ctx, ph);
            case 'ladder';   [ctx, out, note] = local_ladder(ctx, ph);
            otherwise;       [ctx, out, note] = local_hold(ctx, ph);
        end
        if ctx.stop
            out = ctx.stopKind;
            note = ctx.stopWhy;
        end
        ctx.phases(k) = struct('index', k, 'type', ph.type, 'outcome', out, 'note', note, ...
                               't_start_s', t1, 't_end_s', ctx.clk() - ctx.tStart);
        log_message(run, 'INFO', 'pbit_cc phase %d %s: %s (%s)', k, ph.type, out, note);
        if ctx.stop || ~any(strcmp(out, {'ok', 'found', 'done'})); break; end
    end

    % ---- end: current to 0 A, 0 V, final read, output off ----------------
    ctx.phaseType = 'final';
    ctx.iStep = 0;
    ctx = local_ramp_down(ctx);
    if ~inst.Aborted
        set_voltage(inst, cfgRun, 0);
        ctx.Vnow = 0;
    end
    if p.final_read && ~inst.Aborted && ~any(strcmp(ctx.stopKind, {'safety', 'aborted', 'dry_run'}))
        [ctx, Rf, okF] = local_read(ctx);
        if okF; ctx.R_read_final = Rf; end
    end
    if ~inst.Aborted
        set_voltage(inst, cfgRun, 0);
    end
    safe_output_off(inst);

    result.phases  = ctx.phases;
    result.steps   = ctx.steps;
    result.windows = ctx.windows;
    result.summary = local_summary(ctx, estS);
    if any(strcmp(ctx.stopKind, {'safety', 'aborted', 'di_fail'}))
        status = 'aborted';
        reason = ['stop criterion: ' ctx.stopWhy];
        log_message(run, 'WARN', 'pbit_cc_test %s', reason);
    elseif strcmp(ctx.stopKind, 'dry_run')
        reason = 'dry run';
    end
    if p.save_plot
        local_plot(ctx);
    end

catch err
    % ---- SKELETON: any error -> output off, record, rethrow ---------------
    reason = sprintf('%s: %s', err.identifier, err.message);
    log_message(run, 'ERROR', 'pbit_cc_test failed: %s', reason);
    emergency_shutdown(inst, reason);
    finish_measurement(run, cfgKit, inst, result, 'failed', reason);
    rethrow(err);
end

% ---- SKELETON: final status, metadata, summary ---------------------------
if inst.Aborted && strcmp(status, 'completed')
    status = 'aborted';
    reason = inst.LastError;
end
result = finish_measurement(run, cfgKit, inst, result, status, reason);
end

% ========================================================================
function p = local_params(s, cfg)
% cfg.pbit_cc with defaults; every field checked.
d.label = 'pbit_cc';
d.stop_after_hits = 5;
d.short_ohm = 20;
d.short_points = 3;
d.open_ohm = 1e6;
d.ti_every = 10;
d.ti_tol = 0.2;
d.ti_bad_max = 3;
d.headroom_frac = 0.95;
d.headroom_n = 10;
d.sample_interval_s = 0;
d.detector = struct();
d.ref_levels_Ohm = [];
d.budget_s = 0.9 * cfg.safety.max_test_duration;
d.final_read = true;
d.ramp_down_step_A = 1e-3;
d.ramp_down_dwell_s = 0.5;
d.sim = struct();
d.save_plot = true;
need = {'phases', 'vcomp_V', 'i_max_A', 'compliance_A'};
f = fieldnames(s);
for k = 1:numel(f)
    if ~isfield(d, f{k}) && ~any(strcmp(f{k}, need))
        error('run_pbit_cc_test:UnknownField', 'Unknown cfg.pbit_cc field "%s".', f{k});
    end
end
for k = 1:numel(need)
    if ~isfield(s, need{k})
        error('run_pbit_cc_test:MissingField', 'cfg.pbit_cc.%s is required.', need{k});
    end
end
p = d;
for k = 1:numel(f)
    p.(f{k}) = s.(f{k});
end
c = p.compliance_A;
if ~(local_num(c) && c > 0 && c <= cfg.safety.max_abs_current)
    error('run_pbit_cc_test:BadCompliance', 'compliance_A must be in (0, cfg.safety.max_abs_current] A.');
end
if ~(local_num(p.vcomp_V) && p.vcomp_V > 0 && p.vcomp_V <= 0.9 * cfg.safety.max_abs_voltage + 1e-12)
    error('run_pbit_cc_test:BigVcomp', 'vcomp_V must be in (0, 0.9 x cfg.safety.max_abs_voltage = %.3f V].', ...
          0.9 * cfg.safety.max_abs_voltage);
end
iSrc = 0;
if isfield(cfg.safety, 'max_source_current'); iSrc = cfg.safety.max_source_current; end
if ~(iSrc > 0)
    error('run_pbit_cc_test:NoCurrentSource', ...
          'cfg.safety.max_source_current is 0: the device file has not opted in to current sourcing.');
end
if ~(local_num(p.i_max_A) && p.i_max_A > 0 && p.i_max_A <= iSrc * (1 + 1e-9) && ...
     p.i_max_A <= cfg.safety.max_abs_current)
    error('run_pbit_cc_test:BigCurrent', ...
          'i_max_A must be in (0, %.4g A] (cfg.safety.max_source_current and max_abs_current).', ...
          min(iSrc, cfg.safety.max_abs_current));
end
local_need(local_int(p.stop_after_hits) && p.stop_after_hits >= 1, 'stop_after_hits must be an integer >= 1.');
local_need(local_int(p.short_points) && p.short_points >= 1, 'short_points must be an integer >= 1.');
local_need(local_num(p.short_ohm) && p.short_ohm >= 0, 'short_ohm must be >= 0.');
local_need(local_num(p.open_ohm) && p.open_ohm > p.short_ohm, 'open_ohm must be above short_ohm.');
local_need(local_int(p.ti_every) && p.ti_every >= 1, 'ti_every must be an integer >= 1.');
local_need(local_num(p.ti_tol) && p.ti_tol > 0 && p.ti_tol <= 1, 'ti_tol must be in (0, 1].');
local_need(local_int(p.ti_bad_max) && p.ti_bad_max >= 1, 'ti_bad_max must be an integer >= 1.');
local_need(local_num(p.headroom_frac) && p.headroom_frac > 0 && p.headroom_frac < 1, ...
           'headroom_frac must be in (0, 1).');
local_need(local_int(p.headroom_n) && p.headroom_n >= 1, 'headroom_n must be an integer >= 1.');
local_need(local_num(p.sample_interval_s) && p.sample_interval_s >= 0, 'sample_interval_s must be >= 0.');
local_need(local_num(p.budget_s) && p.budget_s > 0, 'budget_s must be > 0.');
local_need(local_num(p.ramp_down_step_A) && p.ramp_down_step_A > 0, 'ramp_down_step_A must be > 0.');
local_need(local_num(p.ramp_down_dwell_s) && p.ramp_down_dwell_s >= 0, 'ramp_down_dwell_s must be >= 0.');
local_need(isstruct(p.detector) && isstruct(p.sim), 'detector and sim must be structs.');
local_need(ischar(p.label) && ~isempty(regexp(p.label, '^[A-Za-z0-9_]+$', 'once')), ...
           'label must be letters, digits and underscores.');
r = p.ref_levels_Ohm;
local_need(isempty(r) || (numel(r) == 2 && all(isfinite(r)) && all(r > 0) && r(2) > r(1)), ...
           'ref_levels_Ohm must be [] or [R_low R_high] with 0 < R_low < R_high.');
p.ref_levels_Ohm = r(:).';
if ~isempty(fieldnames(p.sim)) && ~cfg.mode.simulate_instrument
    error('run_pbit_cc_test:SimOnly', 'cfg.pbit_cc.sim is for the simulator only.');
end
pbit_levels(1:20, 1:20, p.detector);        % unknown detector settings fail here
ph = p.phases;
if isstruct(ph); ph = num2cell(ph); end
local_need(iscell(ph) && ~isempty(ph), 'phases must be a non-empty cell of phase structs.');
for k = 1:numel(ph)
    ph{k} = local_phase(ph{k}, k, p);
end
p.phases = ph(:).';
types = cellfun(@(q) q.type, p.phases, 'UniformOutput', false);
iCheck = find(strcmp(types, 'check'), 1);
iDi = find(strcmp(types, 'di_check'), 1);
iBias = find(ismember(types, {'ramp', 'ladder', 'hold'}), 1);
if ~isempty(iDi) && (isempty(iCheck) || iCheck > iDi)
    error('run_pbit_cc_test:BadOrder', 'A check phase must come before di_check.');
end
if ~isempty(iBias) && (isempty(iDi) || iDi > iBias)
    error('run_pbit_cc_test:NoDiCheck', 'A di_check phase must come before the first ramp, ladder or hold.');
end
end

function q = local_phase(ph, k, p)
% One phase with its defaults; every field checked.
if ~(isstruct(ph) && isscalar(ph) && isfield(ph, 'type'))
    error('run_pbit_cc_test:BadPhase', 'Phase %d must be a scalar struct with a type field.', k);
end
type = char(ph.type);
d = struct();
switch type
    case 'check'
        need = {};
    case 'di_check'
        need = {};
        d.i_test_A = 1e-4; d.vcomp_V = 0.2; d.n_samples = 5; d.settle_s = 0.5; d.i_tol = 0.1;
        d.r_tol = 0.25; d.zero_i_A = 5e-6; d.zero_v_V = 0.02;
    case 'ramp'
        need = {'i_stop_A'};
        d.i_start_A = NaN; d.i_step_A = 1e-3; d.dwell_s = 3; d.settle_s = 0.5;
    case 'ladder'
        need = {'i_start_A', 'i_stop_A'};
        d.i_step_A = 1e-4; d.dwell_s = 30; d.settle_s = 1; d.sat_steps = 3;
    case 'hold'
        need = {'duration_s'};
        d.I_A = NaN; d.window_s = 20; d.settle_s = 1;
    otherwise
        error('run_pbit_cc_test:BadPhaseType', 'Phase %d: unknown type "%s".', k, type);
end
f = fieldnames(ph);
for i = 1:numel(f)
    if ~strcmp(f{i}, 'type') && ~isfield(d, f{i}) && ~any(strcmp(f{i}, need))
        error('run_pbit_cc_test:UnknownField', 'Phase %d (%s): unknown field "%s".', k, type, f{i});
    end
end
for i = 1:numel(need)
    if ~isfield(ph, need{i})
        error('run_pbit_cc_test:MissingField', 'Phase %d (%s): field %s is required.', k, type, need{i});
    end
end
q = d;
for i = 1:numel(f)
    q.(f{i}) = ph.(f{i});
end
q.type = type;
w = sprintf('Phase %d (%s): ', k, type);
iTop = 0;
switch type
    case 'di_check'
        local_need(local_num(q.i_test_A) && q.i_test_A > 0, [w 'i_test_A must be > 0.']);
        local_need(local_num(q.vcomp_V) && q.vcomp_V > 0, [w 'vcomp_V must be > 0.']);
        if q.vcomp_V > p.vcomp_V + 1e-12
            error('run_pbit_cc_test:BigVcomp', '%svcomp_V %.3f V is above cfg.pbit_cc.vcomp_V %.3f V.', ...
                  w, q.vcomp_V, p.vcomp_V);
        end
        local_need(local_int(q.n_samples) && q.n_samples >= 1, [w 'n_samples must be an integer >= 1.']);
        local_need(local_num(q.settle_s) && q.settle_s >= 0, [w 'settle_s must be >= 0.']);
        local_need(local_num(q.i_tol) && q.i_tol > 0 && q.i_tol < 1, [w 'i_tol must be in (0, 1).']);
        local_need(local_num(q.r_tol) && q.r_tol > 0, [w 'r_tol must be > 0.']);
        local_need(local_num(q.zero_i_A) && q.zero_i_A > 0 && local_num(q.zero_v_V) && q.zero_v_V > 0, ...
                   [w 'zero_i_A and zero_v_V must be > 0.']);
        iTop = q.i_test_A;
    case {'ramp', 'ladder'}
        local_need(local_num(q.i_step_A) && q.i_step_A > 0, [w 'i_step_A must be > 0.']);
        if strcmp(type, 'ramp') && isscalar(q.i_start_A) && isnan(q.i_start_A); q.i_start_A = q.i_step_A; end
        local_need(local_num(q.i_start_A) && q.i_start_A > 0 && local_num(q.i_stop_A) && ...
                   q.i_stop_A >= q.i_start_A, [w 'need 0 < i_start_A <= i_stop_A.']);
        local_need(local_num(q.dwell_s) && local_num(q.settle_s) && q.settle_s >= 0 && ...
                   q.dwell_s > q.settle_s, [w 'need 0 <= settle_s < dwell_s.']);
        if strcmp(type, 'ladder')
            local_need(local_int(q.sat_steps) && q.sat_steps >= 1, [w 'sat_steps must be an integer >= 1.']);
        end
        iTop = q.i_stop_A;
    case 'hold'
        local_need(isscalar(q.I_A) && isnumeric(q.I_A) && (isnan(q.I_A) || (isfinite(q.I_A) && q.I_A > 0)), ...
                   [w 'I_A must be NaN or a current > 0.']);
        local_need(local_num(q.duration_s) && local_num(q.settle_s) && q.settle_s >= 0 && ...
                   q.duration_s > q.settle_s && local_num(q.window_s) && q.window_s > 0, ...
                   [w 'need duration_s > settle_s >= 0 and window_s > 0.']);
        if isfinite(q.I_A); iTop = q.I_A; end
end
if iTop > p.i_max_A * (1 + 1e-9)
    error('run_pbit_cc_test:AboveImax', '%scurrent %.4g A is above i_max_A = %.4g A.', w, iTop, p.i_max_A);
end
end

function est = local_estimate(p)
% Planned time [s].
est = 2 * double(logical(p.final_read)) + ceil(p.i_max_A / p.ramp_down_step_A) * (p.ramp_down_dwell_s + 0.1);
for k = 1:numel(p.phases)
    q = p.phases{k};
    switch q.type
        case 'check';    est = est + 5;
        case 'di_check'; est = est + 2 * (q.settle_s + 0.2 * q.n_samples) + 1;
        case {'ramp', 'ladder'}
            est = est + numel(local_levels(q.i_start_A, q.i_stop_A, q.i_step_A)) * q.dwell_s;
        case 'hold';     est = est + q.duration_s;
    end
end
end

function lv = local_levels(i0, i1, st)
% Currents from i0 to i1 in steps of st (i1 included when it is on the grid).
n = floor((i1 - i0) / st + 1e-9);
lv = round(i0 + (0:n) * st, 12);
end

function local_need(tf, msg)
if ~tf
    error('run_pbit_cc_test:BadParameter', '%s', msg);
end
end

function tf = local_num(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v);
end

function tf = local_int(v)
tf = local_num(v) && v == round(v);
end

function s = local_phase_view(phases)
% Phases as a scalar struct (phase_1, phase_2, ...) for the kit's config dump.
s = struct();
for k = 1:numel(phases)
    s.(sprintf('phase_%d', k)) = phases{k};
end
end

% ========================================================================
function [ctx, out, note] = local_check(ctx)
% Contact check at the kit's contact voltage, then one read.
out = 'ok';
note = '';
try
    c = check_contact(ctx.inst, ctx.cfg);
catch ex
    if strcmp(ex.identifier, 'check_resistance_limit:SuspectedShort')
        ctx = local_stop(ctx, 'safety', ['contact check: ' ex.message]);
        return;
    end
    rethrow(ex);
end
verdict = char(string(c.verdict));
ctx = local_row(ctx, 'contact', 'voltage', NaN, c.voltage_V, ctx.clk() - ctx.tStart, NaN, ...
                c.voltage_V, c.current_A, c.resistance_Ohm, NaN, false, verdict);
ctx.Vnow = ctx.inst.LastVoltage;
if strcmp(verdict, 'failed')
    if ctx.inst.Aborted
        kind = 'aborted';
    elseif ctx.inst.DryRun && ~ctx.inst.Simulate
        kind = 'dry_run';
    else
        kind = 'safety';
    end
    ctx = local_stop(ctx, kind, ['contact check failed: ' char(string(c.message))]);
    return;
elseif ~strcmp(verdict, 'ok')
    ctx = local_stop(ctx, 'safety', sprintf('contact check %s: %s', verdict, char(string(c.message))));
    return;
end
ctx.R_contact = abs(c.resistance_Ohm);
configure_instruments(ctx.inst, ctx.cfg, 'read');
[ctx, R, okR] = local_read(ctx);
if ctx.stop; return; end
if ~okR || R > ctx.p.open_ohm
    ctx = local_stop(ctx, 'safety', sprintf('read after the contact check: R = %.4g Ohm', R));
    return;
end
note = sprintf('contact R = %.4g Ohm, read R = %.4g Ohm', c.resistance_Ohm, R);
end

function [ctx, out, note] = local_di_check(ctx, ph)
% Is the current source real? 0 A, then i_test_A, back to 0 A (TV and TI).
out = 'ok';
Rref = ctx.R_contact;
src = 'contact';
if ~(isfinite(Rref) && Rref > 0); Rref = ctx.R_read; src = 'read'; end
[ctx, b0] = local_di_block(ctx, 0, ph);
b1 = struct('V', NaN, 'I', NaN, 'hit', false, 'st', 'not run');
if ~ctx.stop; [ctx, b1] = local_di_block(ctx, ph.i_test_A, ph); end
ctx = local_set_current(ctx, 0, ph.vcomp_V);
if ctx.stop; note = ctx.stopWhy; return; end           % abort or dry run
I0 = median(b0.I, 'omitnan');
V0 = median(b0.V, 'omitnan');
I1 = median(b1.I, 'omitnan');
V1 = median(b1.V, 'omitnan');
it = ph.i_test_A;
Rdi = V1 / it;
bad = {};
if ~strcmp(b0.st, 'ok') || ~strcmp(b1.st, 'ok')
    bad{end + 1} = sprintf('instrument status %s at 0 A, %s at %.3g A', b0.st, b1.st, it);
end
if ~(abs(I0) <= ph.zero_i_A); bad{end + 1} = sprintf('|TI| at 0 A = %.3g A > %.3g A', abs(I0), ph.zero_i_A); end
if ~(abs(V0) <= ph.zero_v_V); bad{end + 1} = sprintf('|TV| at 0 A = %.3g V > %.3g V', abs(V0), ph.zero_v_V); end
if ~(I1 > 0)
    bad{end + 1} = sprintf('TI = %.4g A at %.3g A is not positive (source reversed or ignored)', I1, it);
elseif ~(abs(I1 - it) <= ph.i_tol * it)
    bad{end + 1} = sprintf('TI = %.4g A is more than %.0f%% off %.3g A', I1, 100 * ph.i_tol, it);
end
if ~(V1 > 0); bad{end + 1} = sprintf('TV = %.4g V at %.3g A is not positive', V1, it); end
if b0.hit || b1.hit; bad{end + 1} = sprintf('voltage compliance hit (%.3g V)', ph.vcomp_V); end
if ~(isfinite(Rref) && Rref > 0)
    bad{end + 1} = 'no contact or read resistance to compare with';
elseif ~(abs(Rdi / Rref - 1) <= ph.r_tol)
    bad{end + 1} = sprintf('V/I = %.4g Ohm is more than %.0f%% off the %s R %.4g Ohm', ...
                           Rdi, 100 * ph.r_tol, src, Rref);
end
ctx.di = struct('pass', double(isempty(bad)), 'I0_A', I0, 'V0_V', V0, 'I1_A', I1, 'V1_V', V1, ...
                'R_Ohm', Rdi, 'R_ref_Ohm', Rref);
note = sprintf('0 A: TI %.3g A, TV %.3g V; %.3g A: TI %.4g A, TV %.4g V, V/I %.4g Ohm (%s R %.4g Ohm)', ...
               I0, V0, it, I1, V1, Rdi, src, Rref);
if ~isempty(bad)
    out = 'di_fail';
    ctx = local_stop(ctx, 'di_fail', sprintf('di_check failed: %s [%s]', strjoin(bad, '; '), note));
end
end

function [ctx, b] = local_di_block(ctx, I, ph)
% settle_s at I (voltage compliance ph.vcomp_V), then n_samples x (TV, TI).
b = struct('V', NaN(ph.n_samples, 1), 'I', NaN(ph.n_samples, 1), 'hit', false, 'st', 'ok');
ctx = local_set_current(ctx, I, ph.vcomp_V);
ctx.iStep = ctx.iStep + 1;
ctx.tStep0 = ctx.clk();
if ctx.stop; return; end
local_wait(ctx, ph.settle_s);
for k = 1:ph.n_samples
    [v, vi] = measure_voltage(ctx.inst, ctx.cfg, 1);
    [iA, ii] = measure_current(ctx.inst, ctx.cfg, 1);
    ts = ctx.clk();
    st = char(string(vi.status));
    if strcmp(st, 'ok'); st = char(string(ii.status)); end
    R = NaN;
    if I ~= 0; R = v / I; end
    ctx = local_row(ctx, 'di', 'current', I, NaN, ts - ctx.tStart, ts - ctx.tStep0, v, iA, R, ...
                    ph.vcomp_V, vi.compliance_hit, st);
    if strcmp(st, 'aborted')
        ctx = local_stop(ctx, 'aborted', sprintf('kit abort in di_check: %s', ctx.inst.LastError));
        return;
    end
    if strcmp(st, 'dry_run')
        ctx = local_stop(ctx, 'dry_run', 'dry run: no instrument to sample');
        return;
    end
    if ~strcmp(st, 'ok') && strcmp(b.st, 'ok'); b.st = st; end
    b.V(k) = v;
    b.I(k) = iA;
    b.hit = b.hit || logical(vi.compliance_hit);
end
end

function [ctx, out, note] = local_ramp(ctx, ph)
% Step the current from i_start_A to i_stop_A, dwell_s at each step.
out = 'ok';
lv = local_levels(ph.i_start_A, ph.i_stop_A, ph.i_step_A);
r = [];
for k = 1:numel(lv)
    [ctx, r] = local_step(ctx, lv(k), ph.dwell_s, ph.settle_s);
    if ctx.stop; break; end
    if r.headroom
        out = 'headroom';
        note = sprintf('headroom at %.4g mA: V p95 %.4f V, median of the last readings near vcomp %.3f V', ...
                       1e3 * lv(k), r.V_p95_V, ctx.Vc);
        return;
    end
end
note = '';
if ~isempty(r)
    note = sprintf('%d steps to %.4g mA: V %.4f V, R %.4g Ohm at the last step', numel(ctx.steps), ...
                   1e3 * r.set_current_A, r.V_mean_V, r.R_median_Ohm);
end
end

function [ctx, out, note] = local_ladder(ctx, ph)
% Steps of i_step_A; PBIT_LEVELS per step; ends found / headroom / not_found.
out = 'not_found';
lv = local_levels(ph.i_start_A, ph.i_stop_A, ph.i_step_A);
seen = false;
nQuiet = 0;
why = 'top of the ladder reached';
for k = 1:numel(lv)
    [ctx, r] = local_step(ctx, lv(k), ph.dwell_s, ph.settle_s);
    if ctx.stop; break; end
    if r.switching
        seen = true;
        nQuiet = 0;
        ctx.n_switch_steps = ctx.n_switch_steps + 1;
        if isnan(ctx.I_switch_first); ctx.I_switch_first = lv(k); end
        ctx.I_switch_last = lv(k);
        if isfinite(r.p_hiR) && (isnan(ctx.best_p_hiR) || abs(r.p_hiR - 0.5) < abs(ctx.best_p_hiR - 0.5))
            ctx.I_best = lv(k);
            ctx.best_p_hiR = r.p_hiR;
        end
    elseif seen
        nQuiet = nQuiet + 1;
    end
    if r.headroom
        why = sprintf('headroom at %.4g mA (V p95 %.4f V, vcomp %.3f V)', 1e3 * lv(k), r.V_p95_V, ctx.Vc);
        if ~seen; out = 'headroom'; end
        break;
    end
    if seen && nQuiet >= ph.sat_steps
        why = sprintf('%d steps without switching after the last switching step', nQuiet);
        break;
    end
end
if seen && ~ctx.stop; out = 'found'; end
note = sprintf('%s; %d switching step(s) %.4g-%.4g mA, I_best %.4g mA (P_hiR %.3f)', why, ...
               ctx.n_switch_steps, 1e3 * ctx.I_switch_first, 1e3 * ctx.I_switch_last, ...
               1e3 * ctx.I_best, ctx.best_p_hiR);
end

function [ctx, out, note] = local_hold(ctx, ph)
% One long hold at I_A (NaN = I_best). Every window of window_s is a row of
% pbit_cc_windows.csv; the whole hold after settle_s is a row of
% pbit_cc_steps.csv (kind 'hold').
out = 'done';
I = ph.I_A;
if ~isfinite(I); I = ctx.I_best; end
if ~isfinite(I)
    out = 'no_current';
    note = 'no current: set I_A or run a ladder that finds switching first';
    return;
end
ctx = local_start_step(ctx, I);
if ctx.stop; note = ctx.stopWhy; return; end
[ctx, A] = local_sample(ctx, ph.settle_s);
nWin = 0;
nSw = 0;
tLast = NaN;
Vfirst = NaN;
Vlast = NaN;
hr = ctx.headroom;
while ~ctx.stop && ~hr && ctx.clk() - ctx.tStep0 < ph.duration_s
    w0 = ctx.clk() - ctx.tStep0;
    [ctx, S] = local_sample(ctx, min(ph.window_s, ph.duration_s - w0));
    A = local_cat(A, S);
    if isempty(S.t); continue; end
    Lw = pbit_levels(S.R, S.th, ctx.p.detector, ctx.ref);
    if Lw.switching && strcmp(Lw.levels_source, 'own')
        ctx.ref = [Lw.R_low_Ohm, Lw.R_high_Ohm];
    end
    hr = ctx.headroom || local_p95(S.V) > ctx.p.headroom_frac * ctx.Vc;
    oc = 'window';
    if hr; oc = 'headroom'; end
    w1 = ctx.clk() - ctx.tStep0;
    [ctx, r] = local_lev_row(ctx, ctx.win_csv, 'window', I, w0, w1, S, Lw, hr, oc);
    ctx.windows = local_append(ctx.windows, r);
    nWin = nWin + 1;
    if Lw.switching
        nSw = nSw + 1;
        tLast = w1;
    end
    if nWin == 1; Vfirst = r.V_mean_V; end
    Vlast = r.V_mean_V;
end
if hr; out = 'headroom'; end
Ss = local_sel(A, A.th >= ph.settle_s);
L = pbit_levels(Ss.R, Ss.th, ctx.p.detector, ctx.ref);
oc = out;
if ctx.stop; oc = ctx.stopKind; end
dur = ctx.clk() - ctx.tStep0;
[ctx, r] = local_lev_row(ctx, ctx.step_csv, 'hold', I, ph.settle_s, dur, Ss, L, hr, oc);
ctx.steps = local_append(ctx.steps, r);
ctx.hold = struct('I_A', I, 's', dur, 'p_hiR', L.p_hiR, 'n_trans', L.n_trans, ...
                  'rate_LH_hz', L.rate_LH_hz, 'rate_HL_hz', L.rate_HL_hz, 'windows', nWin, ...
                  'switch_windows', nSw, 'last_switch_s', tLast, 'V_first_V', Vfirst, ...
                  'V_last_V', Vlast, 'R_low_Ohm', L.R_low_Ohm, 'R_high_Ohm', L.R_high_Ohm);
note = sprintf(['%.4g mA for %.0f s: P_hiR %.3f, %d transitions, rates %.3g / %.3g Hz ' ...
                '(low->high / high->low), %d/%d windows switching, V %.4f -> %.4f V'], ...
               1e3 * I, dur, L.p_hiR, L.n_trans, L.rate_LH_hz, L.rate_HL_hz, nSw, nWin, Vfirst, Vlast);
end

% ========================================================================
function ctx = local_ctx(run, cfgRun, p, inst)
% Run state shared by the phases (passed by value, returned by each phase).
ctx.run = run;
ctx.cfg = cfgRun;
ctx.p = p;
ctx.inst = inst;
if inst.Simulate
    ctx.clk = @() inst.Sim.now_s();         % simulated time: no real waiting
else
    t0 = tic;
    ctx.clk = @() toc(t0);
end
ctx.tStart = ctx.clk();
ctx.nPts = 0;
ctx.stop = false;
ctx.stopKind = '';
ctx.stopWhy = '';
ctx.hits = 0;
ctx.nShort = 0;
ctx.tiBad = 0;
ctx.headroom = false;
ctx.vbuf = zeros(0, 1);
ctx.vmax = 0;
ctx.imax = 0;
ctx.Vnow = 0;
ctx.Iset = 0;
ctx.Vc = NaN;
ctx.ref = p.ref_levels_Ohm;
ctx.iPhase = 0;
ctx.phaseType = '';
ctx.iStep = 0;
ctx.tStep0 = ctx.tStart;
ctx.R_contact = NaN;
ctx.R_read = NaN;
ctx.R_read_first = NaN;
ctx.R_read_final = NaN;
ctx.di = struct('pass', NaN, 'I0_A', NaN, 'V0_V', NaN, 'I1_A', NaN, 'V1_V', NaN, ...
                'R_Ohm', NaN, 'R_ref_Ohm', NaN);
ctx.I_switch_first = NaN;
ctx.I_switch_last = NaN;
ctx.n_switch_steps = 0;
ctx.I_best = NaN;
ctx.best_p_hiR = NaN;
ctx.hold = struct('I_A', NaN, 's', NaN, 'p_hiR', NaN, 'n_trans', NaN, 'rate_LH_hz', NaN, ...
                  'rate_HL_hz', NaN, 'windows', 0, 'switch_windows', 0, 'last_switch_s', NaN, ...
                  'V_first_V', NaN, 'V_last_V', NaN, 'R_low_Ohm', NaN, 'R_high_Ohm', NaN);
ctx.phases = struct('index', {}, 'type', {}, 'outcome', {}, 'note', {}, 't_start_s', {}, 't_end_s', {});
ctx.steps = struct([]);
ctx.windows = struct([]);
ctx.step_csv = fullfile(run.dir, 'pbit_cc_steps.csv');
ctx.win_csv = fullfile(run.dir, 'pbit_cc_windows.csv');
end

function ctx = local_set_current(ctx, I, vc)
% SET_CURRENT at I with the voltage compliance vc; a refusal stops the run.
if ctx.stop; return; end
if abs(I) > ctx.p.i_max_A * (1 + 1e-9)
    error('run_pbit_cc_test:AboveImax', 'Current %.4g A is above i_max_A = %.4g A.', I, ctx.p.i_max_A);
end
ok = set_current(ctx.inst, ctx.cfg, I, vc);
if ~ok
    if ctx.inst.Aborted
        ctx = local_stop(ctx, 'aborted', sprintf('set_current %.4g A refused: %s', I, ctx.inst.LastError));
    else
        ctx = local_stop(ctx, 'dry_run', sprintf('set_current %.4g A not applied (dry run)', I));
    end
    return;
end
ctx.Iset = I;
ctx.Vc = vc;
ctx.imax = max(ctx.imax, abs(I));
end

function ctx = local_start_step(ctx, I)
% A new step (or hold) at I with the run's voltage compliance.
ctx = local_set_current(ctx, I, ctx.p.vcomp_V);
ctx.iStep = ctx.iStep + 1;
ctx.tStep0 = ctx.clk();
ctx.headroom = false;
ctx.vbuf = zeros(0, 1);
end

function [ctx, r] = local_step(ctx, I, dwell, settle)
% One ramp / ladder step: dwell s at I, PBIT_LEVELS on the readings after
% settle s; r = the row of pbit_cc_steps.csv ([] when the step never started).
r = [];
ctx = local_start_step(ctx, I);
if ctx.stop; return; end
[ctx, S] = local_sample(ctx, dwell);
Ss = local_sel(S, S.th >= settle);
L = pbit_levels(Ss.R, Ss.th, ctx.p.detector, ctx.ref);
if L.switching && strcmp(L.levels_source, 'own')
    ctx.ref = [L.R_low_Ohm, L.R_high_Ohm];
end
hr = ctx.headroom || local_p95(Ss.V) > ctx.p.headroom_frac * ctx.Vc;
if ctx.stop
    oc = ctx.stopKind;
elseif hr
    oc = 'headroom';
else
    oc = 'done';
end
[ctx, r] = local_lev_row(ctx, ctx.step_csv, 'step', I, settle, ctx.clk() - ctx.tStep0, Ss, L, hr, oc);
ctx.steps = local_append(ctx.steps, r);
end

function [ctx, S] = local_sample(ctx, durS)
% Read TV for durS s at the present current (TI at the first and every
% ti_every-th reading); apply the stop criteria and the headroom rule.
% S.t: time since the run start, S.th: time since the step start, S.V: TV,
% S.R: V / I_set (signed), S.I: TI (NaN without one), S.hit: compliance hit.
inst = ctx.inst;
p = ctx.p;
cap = max(16, ceil(max(durS, 0) / 0.05) + 16);
S = struct('t', NaN(cap, 1), 'th', NaN(cap, 1), 'V', NaN(cap, 1), 'R', NaN(cap, 1), ...
           'I', NaN(cap, 1), 'hit', false(cap, 1));
n = 0;
tEnd = ctx.clk() + durS;
tPrev = -Inf;
mA = 1e3 * ctx.Iset;
while ~ctx.stop
    tNow = ctx.clk();
    if tNow >= tEnd; break; end
    if tNow - ctx.tStart >= p.budget_s
        ctx = local_stop(ctx, 'budget', sprintf('time budget %.0f s reached', p.budget_s));
        break;
    end
    if p.sample_interval_s > 0 && tPrev + p.sample_interval_s > tNow
        local_wait(ctx, tPrev + p.sample_interval_s - tNow);
        if ctx.clk() >= tEnd; break; end
    end
    t0m = ctx.clk();
    [v, vi] = measure_voltage(inst, ctx.cfg, 1);
    st = char(string(vi.status));
    iA = NaN;
    if mod(n, p.ti_every) == 0 && strcmp(st, 'ok')
        [iA, ii] = measure_current(inst, ctx.cfg, 1);
        st = char(string(ii.status));
    end
    ts = ctx.clk();
    if inst.Simulate && ts <= t0m          % a reading must take time
        local_wait(ctx, inst.Sim.P.dt_read_s);
        ts = ctx.clk();
    end
    tPrev = ts;
    hit = logical(vi.compliance_hit);
    R = NaN;
    if ctx.Iset ~= 0; R = v / ctx.Iset; end
    ctx = local_row(ctx, 'bias', 'current', ctx.Iset, NaN, ts - ctx.tStart, ts - ctx.tStep0, ...
                    v, iA, R, ctx.Vc, hit, st);
    n = n + 1;
    if n > numel(S.t)
        f = fieldnames(S);
        for j = 1:numel(f)
            if islogical(S.(f{j})); S.(f{j})(end + cap) = false; else; S.(f{j})(end + cap) = NaN; end
        end
    end
    S.t(n) = ts - ctx.tStart;
    S.th(n) = ts - ctx.tStep0;
    S.V(n) = v;
    S.R(n) = R;
    S.I(n) = iA;
    S.hit(n) = hit;
    if strcmp(st, 'aborted')
        ctx = local_stop(ctx, 'aborted', sprintf('kit abort at %.4g mA: %s', mA, inst.LastError));
        break;
    end
    if strcmp(st, 'dry_run')
        ctx = local_stop(ctx, 'dry_run', 'dry run: no instrument to sample');
        break;
    end
    if ~strcmp(st, 'ok')
        ctx = local_stop(ctx, 'safety', sprintf('instrument status %s at %.4g mA', st, mA));
        break;
    end
    if hit; ctx.hits = ctx.hits + 1; else; ctx.hits = 0; end
    if ctx.hits >= p.stop_after_hits
        ctx = local_stop(ctx, 'safety', sprintf(['%d consecutive voltage compliance hits at %.4g mA ' ...
                         '(V = %.4g V, vcomp %.3f V): open contact or R too high'], ...
                         ctx.hits, mA, v, ctx.Vc));
        break;
    end
    if isfinite(R) && R < p.short_ohm; ctx.nShort = ctx.nShort + 1; else; ctx.nShort = 0; end
    if ctx.nShort >= p.short_points
        ctx = local_stop(ctx, 'safety', sprintf(['short or reversed source: V/I = %.4g Ohm < %g Ohm ' ...
                         'on %d samples at %.4g mA (V = %.4g V)'], R, p.short_ohm, ctx.nShort, mA, v));
        break;
    end
    if isfinite(iA) && ~hit && ctx.Iset ~= 0
        if abs(iA - ctx.Iset) > p.ti_tol * abs(ctx.Iset); ctx.tiBad = ctx.tiBad + 1; else; ctx.tiBad = 0; end
        if ctx.tiBad >= p.ti_bad_max
            ctx = local_stop(ctx, 'safety', sprintf(['current source: TI = %.4g A vs %.4g A set ' ...
                             '(%d checks in a row off by more than %.0f%%)'], ...
                             iA, ctx.Iset, ctx.tiBad, 100 * p.ti_tol));
            break;
        end
    end
    ctx.vbuf = [ctx.vbuf(max(1, end - p.headroom_n + 2):end); v];
    if numel(ctx.vbuf) >= p.headroom_n && median(ctx.vbuf) > p.headroom_frac * ctx.Vc
        ctx.headroom = true;
        break;
    end
end
S = local_sel(S, (1:numel(S.t)).' <= n);
end

function local_wait(ctx, dt)
% Wait dt s (simulated time in the simulator, under the present source).
if dt <= 0; return; end
inst = ctx.inst;
if inst.Simulate
    if strcmp(inst.SourceMode, 'current')
        inst.Sim.advance_current(dt, inst.LastCurrent);
    else
        inst.Sim.advance(dt, inst.LastVoltage);
    end
else
    pause(dt);
end
end

function ctx = local_ramp_down(ctx)
% Current back to 0 A in ramp_down_step_A steps (straight to 0 A after a
% safety stop or an abort), ramp_down_dwell_s and one TV reading per level.
inst = ctx.inst;
if inst.Aborted || ~strcmp(inst.SourceMode, 'current') || inst.LastCurrent == 0; return; end
I0 = inst.LastCurrent;
st = ctx.p.ramp_down_step_A;
if any(strcmp(ctx.stopKind, {'safety', 'aborted'}))
    lv = 0;
else
    n = floor(abs(I0) / st - 1e-9);
    lv = [round(sign(I0) * (abs(I0) - st * (1:n)), 12), 0];
end
vc = inst.VoltageCompliance;
for k = 1:numel(lv)
    if ~set_current(inst, ctx.cfg, lv(k), vc); break; end
    ctx.Iset = lv(k);
    local_wait(ctx, ctx.p.ramp_down_dwell_s);
    [v, vi] = measure_voltage(inst, ctx.cfg, 1);
    ts = ctx.clk();
    R = NaN;
    if lv(k) ~= 0; R = v / lv(k); end
    ctx = local_row(ctx, 'rampdown', 'current', lv(k), NaN, ts - ctx.tStart, NaN, v, NaN, R, vc, ...
                    vi.compliance_hit, char(string(vi.status)));
end
end

function [ctx, R, okR] = local_read(ctx)
% One read at cfg.read.voltage (MEASURE_CONDUCTANCE); R = NaN when it failed.
R = NaN;
okR = false;
inst = ctx.inst;
try
    [~, ri] = measure_conductance(inst, ctx.cfg);
catch ex
    if strcmp(ex.identifier, 'check_resistance_limit:SuspectedShort')
        ctx = local_stop(ctx, 'safety', ['read: ' ex.message]);
        return;
    end
    rethrow(ex);
end
st = char(string(ri.status));
ctx = local_row(ctx, 'read', 'voltage', NaN, ri.read_voltage_V, ctx.clk() - ctx.tStart, NaN, ...
                ri.read_voltage_V, ri.current_A, ri.resistance_Ohm, NaN, ri.compliance_hit, st);
ctx.Vnow = inst.LastVoltage;
if strcmp(st, 'aborted')
    ctx = local_stop(ctx, 'aborted', sprintf('kit abort during the read: %s', inst.LastError));
    return;
end
if strcmp(st, 'dry_run')
    ctx = local_stop(ctx, 'dry_run', 'dry run: no instrument to read');
    return;
end
R = ri.resistance_Ohm;
okR = strcmp(st, 'ok') && ~ri.compliance_hit && isfinite(R) && R > 0;
if okR
    ctx.R_read = R;
    if isnan(ctx.R_read_first); ctx.R_read_first = R; end
else
    ctx.R_read = NaN;
end
end

function ctx = local_stop(ctx, kind, why)
% The first stop wins.
if ctx.stop; return; end
ctx.stop = true;
ctx.stopKind = kind;
ctx.stopWhy = why;
if strcmp(kind, 'budget'); lvl = 'INFO'; else; lvl = 'WARN'; end
log_message(ctx.run, lvl, 'pbit_cc stop (%s): %s', kind, why);
end

function ctx = local_row(ctx, kind, mode, Iset, bias, ts, th, vAp, iA, R, vc, hit, st)
% One row of measurement_data.csv (the same fields every time).
ctx.nPts = ctx.nPts + 1;
row = struct('device_id', ctx.cfg.device.device_id, 'run_id', ctx.run.run_id, 'label', ctx.p.label, ...
    'phase_index', ctx.iPhase, 'phase_type', ctx.phaseType, 'sample_kind', kind, ...
    'step_index', ctx.iStep, 'source_mode', mode, 'set_current_A', Iset, 'bias_V', bias, ...
    'point_index', ctx.nPts, 'timestamp_s', ts, 't_step_s', th, 'applied_voltage_V', vAp, ...
    'measured_current_A', iA, 'resistance_Ohm', R, 'v_compliance_V', vc, ...
    'compliance_A', ctx.p.compliance_A, 'compliance_hit', double(logical(hit)), ...
    'instrument_status', st);
append_measurement_row(ctx.run.data_csv, row);
if isfinite(vAp); ctx.vmax = max(ctx.vmax, abs(vAp)); end
end

function [ctx, r] = local_lev_row(ctx, csv, kind, I, w0, w1, S, L, headroom, outcome)
% One row of pbit_cc_steps.csv or pbit_cc_windows.csv (the same fields every time).
r = struct('timestamp_s', ctx.clk() - ctx.tStart, 'phase_index', ctx.iPhase, ...
    'phase_type', ctx.phaseType, 'kind', kind, 'step_index', ctx.iStep, 'set_current_A', I, ...
    'v_compliance_V', ctx.Vc, 'window_start_s', w0, 'window_end_s', w1, 'n_readings', numel(S.V), ...
    'V_mean_V', local_mean(S.V), 'V_p95_V', local_p95(S.V), 'V_max_V', local_max(S.V), ...
    'R_median_Ohm', local_median(S.R), 'I_meas_mean_A', local_mean(S.I), ...
    'n_ti', sum(isfinite(S.I)), 'n_hits', sum(S.hit), 'headroom', double(logical(headroom)), ...
    'n', L.n, 'K', L.K, 'R_low_Ohm', L.R_low_Ohm, 'R_high_Ohm', L.R_high_Ohm, ...
    'levels_source', L.levels_source, 'sep_sigma', L.sep_sigma, 'p_hiR', L.p_hiR, ...
    'n_up', L.n_up, 'n_down', L.n_down, 'n_trans', L.n_trans, 'n_gradual', L.n_gradual, ...
    'n_stepwise', L.n_stepwise, 'n_modes', L.n_modes, 't_low_s', L.t_low_s, 't_high_s', L.t_high_s, ...
    'rate_LH_raw_hz', L.rate_LH_raw_hz, 'rate_HL_raw_hz', L.rate_HL_raw_hz, ...
    'rate_LH_hz', L.rate_LH_hz, 'rate_HL_hz', L.rate_HL_hz, ...
    'dwell_low_mean_s', L.dwell_low_mean_s, 'dwell_high_mean_s', L.dwell_high_mean_s, ...
    'n_dwell_low', L.n_dwell_low, 'n_dwell_high', L.n_dwell_high, 'frac_out', L.frac_out, ...
    'frac_between', L.frac_between, 'switching', double(logical(L.switching)), ...
    'outcome', outcome, 'note', L.note);
append_measurement_row(csv, r);
end

function m = local_mean(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = mean(x); end
end

function m = local_max(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = max(x); end
end

function m = local_median(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function q = local_p95(x)
% 95th percentile, nearest rank (no toolbox).
x = sort(x(isfinite(x)));
if isempty(x); q = NaN; else; q = x(ceil(0.95 * numel(x))); end
end

function A = local_cat(A, S)
% Append the samples S to A (same fields).
f = fieldnames(A);
for j = 1:numel(f)
    A.(f{j}) = [A.(f{j}); S.(f{j})];
end
end

function S = local_sel(S, sel)
% The samples where sel is true.
f = fieldnames(S);
for j = 1:numel(f)
    S.(f{j}) = S.(f{j})(sel);
end
end

function s = local_append(s, r)
if isempty(s); s = r; else; s(end + 1) = r; end
end

function s = local_summary(ctx, estS)
% Scalars and strings only (FINISH_MEASUREMENT writes them to run_summary.txt).
parts = arrayfun(@(q) sprintf('%s:%s', q.type, q.outcome), ctx.phases, 'UniformOutput', false);
s.phases = strjoin(parts, ' ');
s.n_points = ctx.nPts;
s.n_steps = numel(ctx.steps);
s.stop_kind = ctx.stopKind;
s.stop_reason = ctx.stopWhy;
s.vmax_V = ctx.vmax;
s.imax_A = ctx.imax;
s.vcomp_V = ctx.p.vcomp_V;
s.i_max_A = ctx.p.i_max_A;
s.R_contact_Ohm = ctx.R_contact;
s.R_read_first_Ohm = ctx.R_read_first;
s.R_read_final_Ohm = ctx.R_read_final;
s.di_pass = ctx.di.pass;
s.di_I0_A = ctx.di.I0_A;
s.di_V0_V = ctx.di.V0_V;
s.di_I1_A = ctx.di.I1_A;
s.di_V1_V = ctx.di.V1_V;
s.di_R_Ohm = ctx.di.R_Ohm;
s.di_R_ref_Ohm = ctx.di.R_ref_Ohm;
s.n_switch_steps = ctx.n_switch_steps;
s.I_switch_first_A = ctx.I_switch_first;
s.I_switch_last_A = ctx.I_switch_last;
s.I_best_A = ctx.I_best;
s.best_p_hiR = ctx.best_p_hiR;
h = ctx.hold;
s.hold_I_A = h.I_A;
s.hold_s = h.s;
s.hold_p_hiR = h.p_hiR;
s.hold_n_trans = h.n_trans;
s.hold_rate_LH_hz = h.rate_LH_hz;
s.hold_rate_HL_hz = h.rate_HL_hz;
s.hold_windows = h.windows;
s.hold_switch_windows = h.switch_windows;
s.hold_last_switch_s = h.last_switch_s;
s.hold_V_first_V = h.V_first_V;
s.hold_V_last_V = h.V_last_V;
s.hold_R_low_Ohm = h.R_low_Ohm;
s.hold_R_high_Ohm = h.R_high_Ohm;
s.ref_low_Ohm = NaN;
s.ref_high_Ohm = NaN;
if numel(ctx.ref) == 2
    s.ref_low_Ohm = ctx.ref(1);
    s.ref_high_Ohm = ctx.ref(2);
end
s.compliance_A = ctx.p.compliance_A;
s.budget_s = ctx.p.budget_s;
s.est_s = estS;
s.duration_s = ctx.clk() - ctx.tStart;
s.sim_Rb_end_Ohm = NaN;
if ctx.inst.Simulate && isa(ctx.inst.Sim, 'PbitSimDevice')
    s.sim_Rb_end_Ohm = ctx.inst.Sim.Rb;
end
end

function local_plot(ctx)
% pbit_cc_run.png: R, TV and the current against time; pbit_cc_steps.png:
% P_hiR, rates and levels against the current of the ramp / ladder steps.
try
    T = readtable(ctx.run.data_csv, 'VariableNamingRule', 'preserve', 'TextType', 'string');
    if height(T) == 0; return; end
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 900]);
    c = onCleanup(@() close(fig));
    tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact');
    t = T.timestamp_s;
    R = T.resistance_Ohm;
    b = T.sample_kind == "bias";
    rd = T.sample_kind == "read" | T.sample_kind == "contact";
    cur = T.source_mode == "current";
    ax1 = nexttile(tl);
    hold(ax1, 'on');
    plot(ax1, t(b), R(b), '.', 'MarkerSize', 4);
    plot(ax1, t(rd), abs(R(rd)), 'ko', 'MarkerFaceColor', 'y');
    Rf = R(b & isfinite(R) & R > 0);
    if ~isempty(Rf) && max(Rf) / min(Rf) > 3; set(ax1, 'YScale', 'log'); end
    ylabel(ax1, 'R = V / I_{set} (Ohm)');
    grid(ax1, 'on');
    legend(ax1, {'at bias', 'read / contact'}, 'Location', 'best');
    parts = arrayfun(@(q) sprintf('%s:%s', q.type, q.outcome), ctx.phases, 'UniformOutput', false);
    title(ax1, sprintf('%s  %s  %s', ctx.cfg.device.device_id, ctx.run.run_id, strjoin(parts, ' ')), ...
          'Interpreter', 'none');
    ax2 = nexttile(tl);
    hold(ax2, 'on');
    plot(ax2, t(cur), T.applied_voltage_V(cur), '.', 'MarkerSize', 4);
    stairs(ax2, t(cur), T.v_compliance_V(cur), 'r-');
    ylabel(ax2, 'V (TV) (V)');
    grid(ax2, 'on');
    legend(ax2, {'TV', 'v compliance'}, 'Location', 'best');
    ax3 = nexttile(tl);
    hold(ax3, 'on');
    stairs(ax3, t(cur), 1e3 * T.set_current_A(cur), 'b-');
    ti = cur & isfinite(T.measured_current_A);
    plot(ax3, t(ti), 1e3 * T.measured_current_A(ti), 'k.', 'MarkerSize', 6);
    ylabel(ax3, 'I (mA)');
    xlabel(ax3, 't (s)');
    grid(ax3, 'on');
    legend(ax3, {'I_{set}', 'TI'}, 'Location', 'best');
    linkaxes([ax1 ax2 ax3], 'x');
    exportgraphics(fig, fullfile(ctx.run.dir, 'pbit_cc_run.png'), 'Resolution', 110);
    if isempty(ctx.steps); return; end
    st = ctx.steps(strcmp({ctx.steps.kind}, 'step'));
    if isempty(st); return; end
    I = 1e3 * [st.set_current_A];
    sw = [st.switching] == 1;
    rLH = [st.rate_LH_hz];
    rHL = [st.rate_HL_hz];
    rLH(~(rLH > 0)) = NaN;
    rHL(~(rHL > 0)) = NaN;
    fig2 = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 900]);
    c2 = onCleanup(@() close(fig2));
    tl2 = tiledlayout(fig2, 3, 1, 'TileSpacing', 'compact');
    a1 = nexttile(tl2);
    hold(a1, 'on');
    plot(a1, I, [st.p_hiR], 'o-');
    plot(a1, I(sw), [st(sw).p_hiR], 'r*');
    ylim(a1, [0 1]);
    ylabel(a1, 'P_{hiR}');
    grid(a1, 'on');
    title(a1, sprintf('%s  %s  steps (red: switching)', ctx.cfg.device.device_id, ctx.run.run_id), ...
          'Interpreter', 'none');
    a2 = nexttile(tl2);
    hold(a2, 'on');
    plot(a2, I, rLH, 'o-');
    plot(a2, I, rHL, 's-');
    set(a2, 'YScale', 'log');
    ylabel(a2, 'rate (Hz)');
    grid(a2, 'on');
    legend(a2, {'low->high', 'high->low'}, 'Location', 'best');
    a3 = nexttile(tl2);
    hold(a3, 'on');
    plot(a3, I, [st.R_low_Ohm], 'o-');
    plot(a3, I, [st.R_high_Ohm], 's-');
    plot(a3, I, [st.R_median_Ohm], 'k.');
    ylabel(a3, 'R (Ohm)');
    xlabel(a3, 'I_{set} (mA)');
    grid(a3, 'on');
    legend(a3, {'R low', 'R high', 'median'}, 'Location', 'best');
    exportgraphics(fig2, fullfile(ctx.run.dir, 'pbit_cc_steps.png'), 'Resolution', 110);
catch ex
    warning('run_pbit_cc_test:PlotFailed', 'Could not save the plots: %s', ex.message);
end
end
