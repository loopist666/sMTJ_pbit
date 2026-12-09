function result = run_pbit_ptrack_test(cfg, inst)
%RUN_PBIT_PTRACK_TEST  p-bit power-tracking test: constant V in each window, V follows a target HRS power.
%
%   result = RUN_PBIT_PTRACK_TEST(cfg)        configuration with a cfg.pbit_ptrack block
%   result = RUN_PBIT_PTRACK_TEST(cfg, inst)  reuse an open session
%
%   Under a constant voltage 052s R2C2 switched HRS <-> LRS only for minutes:
%   R of the HRS drifts up, the HRS power falls and the switching stops. Here
%   the bias is constant within each window (telegraph switching is seen as
%   usual), and between windows V moves so that the HRS power follows a
%   target P_target, which is scanned upward until excursions appear. Phases
%   (fixed order):
%
%     check   contact check (+0.05 V) and one read at cfg.read.voltage
%     ramp    V from v_ramp_start in steps of ramp_step_V, ramp_dwell_s each;
%             after each step P_H = V^2 / median(R over the last ramp_eval_s).
%             P_H >= p_start_W -> ptrack at this V (also at the first step);
%             the next step above v_max -> outcome 'headroom', the run ends
%     ptrack  windows of window_s for ptrack_s. Per window: PBIT_LEVELS (own
%             levels, no reference) on R at bias, R_H = r_h_pct percentile of
%             R, P_H = V^2 / R_H; an excursion = at least one transition down
%             and one up between two levels at least exc_rel_step apart
%             (relative). PBIT_PTRACK_UPDATE gives the next P_target and V
%             (scan / hold rules there). Outcomes: 'done' (time up, found at
%             least once), 'not_found' (time up without, or P_target at
%             p_max_W with 0 transitions for notfound_windows windows),
%             'headroom' (V at v_max and P_H < headroom_frac P_target for
%             headroom_windows windows)
%
%   Phase stops in ramp and ptrack (the run then goes to the final read): R at
%   bias below r_latch_ohm for latch_s s in a row ('latched'), above
%   r_over_ohm for over_s s in a row ('overshoot'). Stop criteria (status
%   'aborted', reason 'stop criterion: ...', 0 V and output off, no read):
%   stop_after_hits consecutive compliance hits; R < short_ohm on
%   short_points consecutive samples; R > open_ohm or no current for open_s
%   s; instrument status other than ok; the kit's own aborts. budget_s ends
%   the run normally (stop_kind 'budget').
%
%   cfg.pbit_ptrack fields (unknown field = error):
%       compliance_A  [A] current compliance of all readings, at most 24 mA
%                     and 0.8 x cfg.safety.max_abs_current [required]
%       label 'power_track', v_ramp_start 0.70, ramp_step_V 0.010,
%       ramp_dwell_s 3, ramp_eval_s 1.5, p_start_W 4.2e-3, window_s 10,
%       ptrack_s 900, dp_W 0.15e-3, p_min_W 3.0e-3, p_max_W 9.0e-3, dv_max_V
%       0.020, v_min 0.55, v_max 1.20 (at most cfg.safety.max_abs_voltage,
%       which must be <= 2.0 V), r_h_pct 80, exc_rel_step 0.08, quiet_windows
%       3, p_hiR_low 0.3, notfound_windows 6, headroom_windows 3,
%       headroom_frac 0.9, r_latch_ohm 70, latch_s 5, r_over_ohm 600, over_s
%       5, stop_after_hits 5, short_ohm 20, short_points 3, open_ohm 1e6,
%       open_s 5, sample_interval_s 0, detector struct('min_rel_step', 0.08)
%       (PBIT_LEVELS settings), budget_s (0.9 cfg.safety.max_test_duration),
%       final_read true, sim struct() (PBITPOWERSIMDEVICE parameters,
%       simulator only), save_plot true
%
%   Files in the run directory: measurement_data.csv (one row per reading;
%   sample_kind contact / read / bias; window_index, P_target_W and
%   ctrl_state in ptrack), pbit_ptrack_windows.csv (one row per window),
%   pbit_ptrack_decisions.csv (every ramp step and window decision),
%   pbit_ptrack_run.png, pbit_ptrack_windows.png, and the kit's metadata and
%   summary.
%
%   result fields: phases (index, type, outcome, note, t_start_s, t_end_s),
%   windows, summary (scalars: see LOCAL_SUMMARY).
%
%   Instrument side effects: voltages up to v_max through SET_VOLTAGE; ends at
%   0 V with the output off.
%
%   See also RUN_PBIT_PTRACK, PBIT_PTRACK_UPDATE, PBIT_LEVELS,
%   PBITPOWERSIMDEVICE, PBIT_PTRACK_SELFTEST.

narginchk(1, 2);
if nargin < 2; inst = []; end

% ---- parameters, estimate and limit checks BEFORE connecting -------------
if ~isfield(cfg, 'pbit_ptrack') || ~isstruct(cfg.pbit_ptrack)
    error('run_pbit_ptrack_test:MissingConfig', 'cfg.pbit_ptrack struct is required.');
end
p = local_params(cfg.pbit_ptrack, cfg);
estS = local_estimate(p);
if estS > 0.9 * cfg.safety.max_test_duration
    error('run_pbit_ptrack_test:TooLong', ...
          'Planned %.0f s exceeds 90%% of cfg.safety.max_test_duration (%.0f s).', ...
          estS, cfg.safety.max_test_duration);
end
if p.budget_s < estS
    fprintf('run_pbit_ptrack_test: budget %.0f s is below the planned %.0f s; the run ends at the budget.\n', ...
            p.budget_s, estS);
end
check_voltage_limit(p.v_max, cfg);
check_voltage_limit(cfg.read.voltage, cfg);

% ---- SKELETON: validate, run directory, connect, output-off guard --------
cfgKit = cfg;
[run, inst, guard] = begin_measurement(cfgKit, 'pbit_ptrack_test', inst); %#ok<ASGLU>

result = struct('phases', struct([]), 'windows', struct([]), 'summary', struct());
status = 'completed';
reason = '';

try
    ok = confirm_step(cfg, 'p-bit power-tracking test', { ...
        sprintf('device_id    : %s', cfg.device.device_id), ...
        sprintf('ramp         : %.3f V + %.3f V steps of %.1f s until P_H >= %.2f mW (v_max %.3f V)', ...
                p.v_ramp_start, p.ramp_step_V, p.ramp_dwell_s, 1e3 * p.p_start_W, p.v_max), ...
        sprintf('ptrack       : %.0f s, windows %.0f s, P_target %.2f-%.2f mW step %.3f mW, dV <= %.3f V', ...
                p.ptrack_s, p.window_s, 1e3 * p.p_min_W, 1e3 * p.p_max_W, 1e3 * p.dp_W, p.dv_max_V), ...
        sprintf('V range      : %.3f-%.3f V (ceiling %.3f V)', p.v_min, p.v_max, cfg.safety.max_abs_voltage), ...
        sprintf('compliance   : %.4g A, stop after %d consecutive hit(s)', p.compliance_A, p.stop_after_hits), ...
        sprintf('phase stops  : R < %g Ohm for %g s (latched), R > %g Ohm for %g s (overshoot)', ...
                p.r_latch_ohm, p.latch_s, p.r_over_ohm, p.over_s), ...
        sprintf('read         : %+.3f V', cfg.read.voltage), ...
        sprintf('planned time : %.0f s (budget %.0f s)', estS, p.budget_s)});
    if ~ok
        result = finish_measurement(run, cfgKit, inst, result, 'stopped_by_user', ...
            'operator declined the checkpoint');
        return;
    end
    if inst.Simulate && ~(isa(inst.Sim, 'PbitPowerSimDevice') && isempty(fieldnames(p.sim)))
        inst.Sim = PbitPowerSimDevice(p.sim);
    end

    % ---- TEST-SPECIFIC: check, ramp, ptrack -------------------------------
    cfgRun = cfg;
    cfgRun.read.compliance = p.compliance_A;
    configure_instruments(inst, cfgRun, 'read');
    ctx = local_ctx(run, cfgRun, p, inst);
    types = {'check', 'ramp', 'ptrack'};
    for k = 1:numel(types)
        ctx.iPhase = k;
        ctx.phaseType = types{k};
        ctx.iStep = 0;
        t1 = ctx.clk() - ctx.tStart;
        switch types{k}
            case 'check'; [ctx, out, note] = local_check(ctx);
            case 'ramp';  [ctx, out, note] = local_ramp(ctx);
            otherwise;    [ctx, out, note] = local_ptrack(ctx);
        end
        if ctx.stop
            out = ctx.stopKind;
            note = ctx.stopWhy;
        end
        ctx.phases(k) = struct('index', k, 'type', types{k}, 'outcome', out, 'note', note, ...
                               't_start_s', t1, 't_end_s', ctx.clk() - ctx.tStart);
        log_message(run, 'INFO', 'pbit_ptrack phase %d %s: %s (%s)', k, types{k}, out, note);
        if ctx.stop || ~any(strcmp(out, {'ok', 'done'})); break; end
    end

    % ---- end: 0 V, final read, output off ---------------------------------
    ctx.phaseType = 'final';
    ctx.iStep = 0;
    ctx.Ptarget = NaN;
    ctx.ctrlState = 'none';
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
    result.windows = ctx.windows;
    result.summary = local_summary(ctx, estS);
    if any(strcmp(ctx.stopKind, {'safety', 'aborted'}))
        status = 'aborted';
        reason = ['stop criterion: ' ctx.stopWhy];
        log_message(run, 'WARN', 'pbit_ptrack_test %s', reason);
    elseif strcmp(ctx.stopKind, 'dry_run')
        reason = 'dry run';
    end
    if p.save_plot
        local_plot(ctx);
    end

catch err
    % ---- SKELETON: any error -> output off, record, rethrow ---------------
    reason = sprintf('%s: %s', err.identifier, err.message);
    log_message(run, 'ERROR', 'pbit_ptrack_test failed: %s', reason);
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
% cfg.pbit_ptrack with defaults; every field checked.
d.label = 'power_track';
d.v_ramp_start = 0.70;
d.ramp_step_V = 0.010;
d.ramp_dwell_s = 3;
d.ramp_eval_s = 1.5;
d.p_start_W = 4.2e-3;
d.window_s = 10;
d.ptrack_s = 900;
d.dp_W = 0.15e-3;
d.p_min_W = 3.0e-3;
d.p_max_W = 9.0e-3;
d.dv_max_V = 0.020;
d.v_min = 0.55;
d.v_max = 1.20;
d.r_h_pct = 80;
d.exc_rel_step = 0.08;
d.quiet_windows = 3;
d.p_hiR_low = 0.3;
d.notfound_windows = 6;
d.headroom_windows = 3;
d.headroom_frac = 0.9;
d.r_latch_ohm = 70;
d.latch_s = 5;
d.r_over_ohm = 600;
d.over_s = 5;
d.stop_after_hits = 5;
d.short_ohm = 20;
d.short_points = 3;
d.open_ohm = 1e6;
d.open_s = 5;
d.sample_interval_s = 0;
d.detector = struct('min_rel_step', 0.08);
d.budget_s = 0.9 * cfg.safety.max_test_duration;
d.final_read = true;
d.sim = struct();
d.save_plot = true;
need = {'compliance_A'};
f = fieldnames(s);
for k = 1:numel(f)
    if ~isfield(d, f{k}) && ~any(strcmp(f{k}, need))
        error('run_pbit_ptrack_test:UnknownField', 'Unknown cfg.pbit_ptrack field "%s".', f{k});
    end
end
for k = 1:numel(need)
    if ~isfield(s, need{k})
        error('run_pbit_ptrack_test:MissingField', 'cfg.pbit_ptrack.%s is required.', need{k});
    end
end
p = d;
for k = 1:numel(f)
    p.(f{k}) = s.(f{k});
end
iLim = min(24e-3, 0.8 * cfg.safety.max_abs_current);
c = p.compliance_A;
if ~(local_num(c) && c > 0 && c <= iLim * (1 + 1e-9))
    error('run_pbit_ptrack_test:BadCompliance', ...
          'compliance_A must be in (0, %.4g A] (24 mA and 0.8 x cfg.safety.max_abs_current).', iLim);
end
ceil_V = cfg.safety.max_abs_voltage;
if ceil_V > 2.0 + 1e-12
    error('run_pbit_ptrack_test:BigCeiling', ...
          'cfg.safety.max_abs_voltage %.3f V is above the 2.0 V limit of this test.', ceil_V);
end
local_need(local_num(p.v_max) && p.v_max > 0, 'v_max must be > 0.');
if p.v_max > ceil_V + 1e-12
    error('run_pbit_ptrack_test:AboveCeiling', 'v_max %.3f V is above the ceiling %.3f V.', p.v_max, ceil_V);
end
local_need(local_num(p.v_min) && local_num(p.v_ramp_start) && p.v_min > 0 && ...
           p.v_min <= p.v_ramp_start && p.v_ramp_start <= p.v_max, 'need 0 < v_min <= v_ramp_start <= v_max.');
local_need(local_num(p.ramp_step_V) && p.ramp_step_V > 0 && p.ramp_step_V <= 0.05, ...
           'ramp_step_V must be in (0, 0.05] V.');
local_need(local_num(p.ramp_dwell_s) && local_num(p.ramp_eval_s) && p.ramp_eval_s > 0 && ...
           p.ramp_dwell_s >= p.ramp_eval_s, 'need 0 < ramp_eval_s <= ramp_dwell_s.');
local_need(local_num(p.p_min_W) && local_num(p.p_start_W) && local_num(p.p_max_W) && p.p_min_W > 0 && ...
           p.p_min_W <= p.p_start_W && p.p_start_W <= p.p_max_W, 'need 0 < p_min_W <= p_start_W <= p_max_W.');
local_need(local_num(p.dp_W) && p.dp_W > 0 && p.dp_W <= p.p_max_W - p.p_min_W + 1e-12, ...
           'dp_W must be in (0, p_max_W - p_min_W].');
local_need(local_num(p.dv_max_V) && p.dv_max_V > 0 && p.dv_max_V <= 0.1, 'dv_max_V must be in (0, 0.1] V.');
local_need(local_num(p.window_s) && local_num(p.ptrack_s) && p.window_s >= 2 && p.ptrack_s >= p.window_s, ...
           'need window_s >= 2 s and ptrack_s >= window_s.');
local_need(local_num(p.r_h_pct) && p.r_h_pct >= 50 && p.r_h_pct <= 99, 'r_h_pct must be in [50, 99].');
local_need(local_num(p.exc_rel_step) && p.exc_rel_step > 0, 'exc_rel_step must be > 0.');
local_need(local_int(p.quiet_windows) && p.quiet_windows >= 1, 'quiet_windows must be an integer >= 1.');
local_need(local_num(p.p_hiR_low) && p.p_hiR_low >= 0 && p.p_hiR_low < 1, 'p_hiR_low must be in [0, 1).');
local_need(local_int(p.notfound_windows) && p.notfound_windows >= 1, 'notfound_windows must be an integer >= 1.');
local_need(local_int(p.headroom_windows) && p.headroom_windows >= 1, 'headroom_windows must be an integer >= 1.');
local_need(local_num(p.headroom_frac) && p.headroom_frac > 0 && p.headroom_frac <= 1, ...
           'headroom_frac must be in (0, 1].');
local_need(local_int(p.stop_after_hits) && p.stop_after_hits >= 1, 'stop_after_hits must be an integer >= 1.');
local_need(local_int(p.short_points) && p.short_points >= 1, 'short_points must be an integer >= 1.');
local_need(local_num(p.short_ohm) && p.short_ohm >= 0 && local_num(p.r_latch_ohm) && ...
           p.r_latch_ohm > p.short_ohm && local_num(p.r_over_ohm) && p.r_over_ohm > p.r_latch_ohm && ...
           local_num(p.open_ohm) && p.open_ohm > p.r_over_ohm, ...
           'need short_ohm < r_latch_ohm < r_over_ohm < open_ohm.');
local_need(local_num(p.latch_s) && p.latch_s > 0 && local_num(p.over_s) && p.over_s > 0 && ...
           local_num(p.open_s) && p.open_s > 0, 'latch_s, over_s and open_s must be > 0.');
local_need(local_num(p.sample_interval_s) && p.sample_interval_s >= 0, 'sample_interval_s must be >= 0.');
local_need(local_num(p.budget_s) && p.budget_s > 0, 'budget_s must be > 0.');
local_need(isscalar(p.final_read) && islogical(p.final_read) || isequal(p.final_read, 0) || ...
           isequal(p.final_read, 1), 'final_read must be true or false.');
local_need(isstruct(p.detector) && isstruct(p.sim), 'detector and sim must be structs.');
local_need(ischar(p.label) && ~isempty(regexp(p.label, '^[A-Za-z0-9_]+$', 'once')), ...
           'label must be letters, digits and underscores.');
if ~isempty(fieldnames(p.sim)) && ~cfg.mode.simulate_instrument
    error('run_pbit_ptrack_test:SimOnly', 'cfg.pbit_ptrack.sim is for the simulator only.');
end
pbit_levels(1:20, 1:20, p.detector);        % unknown detector settings fail here
end

function est = local_estimate(p)
% Planned longest time [s]: check, every ramp step, the whole ptrack, final read.
est = 5 + local_nsteps(p) * p.ramp_dwell_s + p.ptrack_s + 2 * double(logical(p.final_read));
end

function n = local_nsteps(p)
% Number of ramp levels from v_ramp_start to v_max.
n = floor((p.v_max - p.v_ramp_start) / p.ramp_step_V + 1e-9) + 1;
end

function local_need(tf, msg)
if ~tf
    error('run_pbit_ptrack_test:BadParameter', '%s', msg);
end
end

function tf = local_num(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v);
end

function tf = local_int(v)
tf = local_num(v) && v == round(v);
end
