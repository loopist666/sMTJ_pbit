function result = run_pbit_test(cfg, inst)
%RUN_PBIT_TEST  Adaptive p-bit (telegraph) test: find, map and track the 50 % bias.
%
%   result = RUN_PBIT_TEST(cfg)        configuration with a cfg.pbit block
%   result = RUN_PBIT_TEST(cfg, inst)  reuse an open session
%
%   A p-bit MTJ switches at random between two resistance levels; its 50 % bias
%   (V50) wanders and the levels can jump. A change of resistance level is data,
%   not a fault. So instead of a fixed bias list with stop-on-change rules, the
%   test runs a list of phases and decides after every window of data what to
%   do next (PBIT_LEVELS on log R):
%
%     check    contact check (+0.05 V) and one read at cfg.read.voltage
%     prepare  bring the read resistance into [r_lo_Ohm, r_hi_Ohm]: holds at
%              biases_V (in order), 0 V and a read after each
%     find     step the bias from v_start toward v_stop; at each step look for
%              telegraph switching every eval_s. Ends at the first switching
%              bias ('found', the bias stays on) or when R jumped ('jumped')
%     map      rounds of holds at center + offsets_V in random order; fit
%              P_hiR(V) per round (PBIT_SIGMOID_FIT) and recenter on V50
%     track    follow V50: windows of window_s; step the bias by v_step to keep
%              P_hiR between p_lo and p_hi
%     hold     one long hold (V_V, else the last tracked bias, V50 or found V)
%     gibbs    time-multiplexed Gibbs sampling of a small Ising problem on the
%              one cell, used as a write p-bit (one write attempt per update)
%   A phase that does not reach its goal ends the run; its outcome says why
%   (ready/found/done/ok are the goals).
%
%   Stop criteria (status 'aborted', reason 'stop criterion: ...'): instrument
%   status other than ok; stop_after_hits consecutive compliance hits; R below
%   short_ohm on short_points consecutive samples (short); R above open_ohm or
%   no current for open_s (open); the kit's own aborts. budget_s ends the run
%   normally (status completed, stop_kind 'budget').
%
%   cfg.pbit fields (unknown field = error):
%       phases        cell (or struct array) of phase structs, each with a type
%                     field and the fields below [required]
%       compliance_A  [A] in (0, cfg.safety.max_abs_current] [required]
%       label 'pbit', stop_after_hits 5, short_ohm 20, short_points 3,
%       open_ohm 1e6, open_s 5, sample_interval_s 0 (0 = back-to-back),
%       detector struct() (PBIT_LEVELS settings), budget_s
%       (0.9 cfg.safety.max_test_duration), seed NaN (from the clock; for the
%       random hold order), final_read true, ref_levels_Ohm [] ([R_low R_high]
%       to start from), sim struct() (PBITSIMDEVICE parameters, simulator
%       only), save_plot true, slope_sign +1 (+1: P_hiR rises with V; a fit
%       replaces it)
%   Phase fields (defaults; V in volts, times in s):
%       check   -
%       prepare biases_V, r_lo_Ohm, r_hi_Ohm [required], hold_s 60,
%               hold_stop_ohm NaN (end a hold once the median R at bias of the
%               last 10 samples is past it), settle_s 0.5. The bias is sampled
%               in 1 s chunks, so an early end comes within about 1 s. When R
%               is brought down (first read above r_hi_Ohm), a hold also ends
%               right after its first compliance hit (decision note
%               'compliance hit'); stop_after_hits still applies
%       find    v_start, v_stop [required], v_step 0.005, probe_s 30,
%               eval_s 10, settle_s 0.5, jump_ratio 2.5, jump_window_s 5,
%               probe_max_s NaN (= probe_s), drift_frac 0.02. With
%               probe_max_s > probe_s, a step whose median R over the last
%               eval_s still differs by drift_frac or more from the eval_s
%               before stays on past probe_s ('extend'), one eval_s at a
%               time up to probe_max_s; the detector then sees only the
%               last probe_s - settle_s
%       map     center_V NaN (found V), offsets_V [-.01 -.005 0 .005 .01],
%               hold_s 30, n_rounds 3, settle_s 0.5, mid_check_s 10,
%               max_shift_V 0.005, max_total_shift_V 0.015, slope_sign NaN,
%               drift_dP 0.3 (NaN = off). With drift_dP, every round starts
%               and ends with a hold at the center (a 0 offset moves there);
%               when their P_hiR differ by more than drift_dP, V50 moved
%               during the round: the round is logged (action 'drift') but
%               does not recenter and stays out of the fit of all rounds.
%               Outcome 'drift' when every round drifted
%       track   start_V NaN (V50, else found V), window_s 20, duration_s 600,
%               v_step 0.002, p_hi 0.75, p_lo 0.25, range_V 0.015,
%               idle_windows 3, other_windows 3, settle_s 0.5, slope_sign NaN
%       hold    duration_s [required], V_V NaN, window_s 20, settle_s 0.5,
%               v_min NaN, v_max NaN (a bias outside [v_min, v_max], e.g. a
%               tracked bias that ran away, is not applied: outcome 'bad_bias')
%       gibbs   J, V50_V, w_V, set_V, v_lo, v_hi, n_sweeps [required], h
%               zeros, beta 1, set_s 5, reset_s 2, reset_sign -1, order
%               'sequential' ('random': a new random order every sweep), m0
%               [] (random start), theta 0.15, detect 'rise', r_pre_max_Ohm
%               NaN (off), r_pre_min_Ohm NaN (off), settle_s 0.5, name ''
%               (block name: letters, digits and underscores; '' =
%               phase<k>). The problem is E = -sum_{i<j} J_ij m_i m_j -
%               sum_i h_i m_i, J n x n symmetric with a zero diagonal, 1 <=
%               n <= 8. One update of spin i is one write attempt, as in a
%               write p-bit plan: a SET hold at set_V for set_s, a check
%               (R_pre), an attempt hold at reset_sign |V| for reset_s, a
%               check (R_post); with detect 'rise' m_i = +1 when R_post /
%               R_pre > 1 + theta, else -1; with detect 'drop' (theta < 1)
%               m_i = +1 when R_post / R_pre < 1 - theta, else -1 (for a
%               cell whose stochastic switch is a SET: the set_V hold is
%               then its RESET and the attempt its SET). |V| = clip(V50_V +
%               2 beta w_V I_i, v_lo, v_hi) rounded to 1 mV, I_i = h_i +
%               sum_j J_ij m_j, so that P(m_i = +1) = 1 / (1 + exp(-2 beta
%               I_i)) for a cell with P(|V|) = 1 / (1 + exp(-(|V| - V50_V)
%               / w_V)). An update without both reads, or with R_pre above
%               r_pre_max_Ohm or below r_pre_min_Ohm (the set_V hold did
%               not take), keeps m_i (valid 0). pre_V NaN (off) or
%               a bias with the sign of reset_sign, pre_s 2: with pre_V
%               every update starts with a pre-RESET hold at pre_V for
%               pre_s and a check, so that every SET starts from the same
%               written-up state (the history of the cell is erased).
%               set_V, v_hi and |pre_V| must be at or below the ceiling
%               (else outcome 'bad_bias' before any bias). Outcome 'done'
%               after n_sweeps sweeps
%   A phase slope_sign NaN means the run's sign: the last fit, else
%   cfg.pbit.slope_sign.
%
%   Files in the run directory: measurement_data.csv (one row per sample,
%   sample_kind bias / read / contact), pbit_decisions.csv (one row per
%   evaluated window and the action taken), pbit_holds.csv (one row per
%   constant-bias hold), pbit_run.png, and the kit's metadata and summary;
%   with gibbs phases also pbit_gibbs.csv (one row per update: block,
%   sweep, spin, field I, |V| before and after the clip, P_ideal = 1 / (1 +
%   exp(-2 beta I)), P_cal = the calibrated P at the applied |V|, R_pre,
%   R_post, ratio, valid, m before / after, the state after the update as
%   letters u / d for spin 1..n and as code = sum((m + 1) / 2 .* 2.^(0:n-1)),
%   the SET and attempt hold indices) and pbit_gibbs_block_<k>_<name>.json
%   (the problem and settings of the gibbs phase k, with the start state).
%
%   result fields: phases (index, type, outcome, note, t_start_s, t_end_s),
%   holds, rounds, summary (scalars: phases, V_found_V, V50_V, w_V,
%   V_track_end_V, n_points, n_holds, stop_kind, stop_reason, vmax_V, seed,
%   R_read_first_Ohm, R_read_final_Ohm, ref_low_Ohm, ref_high_Ohm,
%   compliance_A, budget_s, est_s, duration_s, sim_V50_end_V, sim_Rb_end_Ohm,
%   sim_jumps, n_gibbs = gibbs updates logged).
%
%   Instrument side effects: applies the biases of the phases; returns to 0 V
%   with the output off.
%
%   See also RUN_PBIT_PLAN, PBIT_LEVELS, PBIT_SIGMOID_FIT, PBIT_REPORT,
%   PBITSIMDEVICE, PBIT_SELFTEST.

narginchk(1, 2);
if nargin < 2; inst = []; end

% ---- parameters, estimate and voltage checks BEFORE connecting ------------
if ~isfield(cfg, 'pbit') || ~isstruct(cfg.pbit)
    error('run_pbit_test:MissingConfig', 'cfg.pbit struct is required.');
end
p = local_params(cfg.pbit, cfg);
[estS, volts] = local_estimate(p);
if estS > 0.9 * cfg.safety.max_test_duration
    error('run_pbit_test:TooLong', ...
          'Planned %.0f s exceeds 90%% of cfg.safety.max_test_duration (%.0f s).', ...
          estS, cfg.safety.max_test_duration);
end
if p.budget_s < estS
    fprintf('run_pbit_test: budget %.0f s is below the planned %.0f s; the run ends at the budget.\n', ...
            p.budget_s, estS);
end
if ~isempty(volts); check_voltage_limit(volts, cfg); end
check_voltage_limit(cfg.read.voltage, cfg);
seed = p.seed;
if ~isfinite(seed); seed = mod(round(posixtime(datetime('now')) * 1e3), 2^31 - 1); end

% ---- SKELETON: validate, run directory, connect, output-off guard --------
% The kit's config dump (create_run_directory) cannot print a cell of
% structs, so the kit functions get the phases as a struct phase_1, phase_2..
cfgKit = cfg;
cfgKit.pbit.phases = local_phase_view(p.phases);
[run, inst, guard] = begin_measurement(cfgKit, 'pbit_test', inst); %#ok<ASGLU>

result = struct('phases', struct([]), 'holds', struct([]), 'rounds', struct([]), 'summary', struct());
status = 'completed';
reason = '';

try
    types = cellfun(@(q) q.type, p.phases, 'UniformOutput', false);
    ok = confirm_step(cfg, 'p-bit test', { ...
        sprintf('device_id    : %s', cfg.device.device_id), ...
        sprintf('phases       : %s', strjoin(types, ' -> ')), ...
        sprintf('ceiling      : %.3f V (largest planned |V| %.3f V)', ...
                cfg.safety.max_abs_voltage, max([abs(volts), 0])), ...
        sprintf('compliance   : %.4g A, stop after %d consecutive hit(s)', ...
                p.compliance_A, p.stop_after_hits), ...
        sprintf('short / open : R < %g Ohm x%d samples / R > %.3g Ohm for %g s', ...
                p.short_ohm, p.short_points, p.open_ohm, p.open_s), ...
        sprintf('read         : %+.3f V', cfg.read.voltage), ...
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
    ctx = local_ctx(run, cfgRun, p, inst, seed);
    for k = 1:numel(p.phases)
        ph = p.phases{k};
        ctx.iPhase = k;
        ctx.phaseType = ph.type;
        ctx.iRound = 0;
        t1 = ctx.clk() - ctx.tStart;
        switch ph.type
            case 'check';   [ctx, out, note] = local_check(ctx);
            case 'prepare'; [ctx, out, note] = local_prepare(ctx, ph);
            case 'find';    [ctx, out, note] = local_find(ctx, ph);
            case 'map';     [ctx, out, note] = local_map(ctx, ph);
            case 'track';   [ctx, out, note] = local_track(ctx, ph);
            case 'gibbs';   [ctx, out, note] = local_gibbs(ctx, ph);
            otherwise;      [ctx, out, note] = local_hold(ctx, ph);
        end
        if ctx.stop
            out = ctx.stopKind;
            note = ctx.stopWhy;
        end
        ctx.phases(k) = struct('index', k, 'type', ph.type, 'outcome', out, 'note', note, ...
                               't_start_s', t1, 't_end_s', ctx.clk() - ctx.tStart);
        log_message(run, 'INFO', 'pbit phase %d %s: %s (%s)', k, ph.type, out, note);
        if ctx.stop || ~any(strcmp(out, {'ok', 'ready', 'found', 'done'})); break; end
    end

    ctx.phaseType = 'final';
    ctx.iRound = 0;
    if ~inst.Aborted
        ctx = local_set(ctx, 0);
    end
    if p.final_read && ~inst.Aborted && ~any(strcmp(ctx.stopKind, {'safety', 'aborted', 'dry_run'}))
        ctx = local_read(ctx);
    end
    if ~inst.Aborted
        set_voltage(inst, cfgRun, 0);
    end
    safe_output_off(inst);

    result.phases  = ctx.phases;
    result.holds   = ctx.holds;
    result.rounds  = ctx.rounds;
    result.summary = local_summary(ctx, estS);
    if any(strcmp(ctx.stopKind, {'safety', 'aborted'}))
        status = 'aborted';
        reason = ['stop criterion: ' ctx.stopWhy];
        log_message(run, 'WARN', 'pbit_test %s', reason);
    elseif strcmp(ctx.stopKind, 'dry_run')
        reason = 'dry run';
    end
    if p.save_plot
        local_plot(ctx);
    end

catch err
    % ---- SKELETON: any error -> output off, record, rethrow ---------------
    reason = sprintf('%s: %s', err.identifier, err.message);
    log_message(run, 'ERROR', 'pbit_test failed: %s', reason);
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
% cfg.pbit with defaults; every field checked.
d.label = 'pbit';
d.stop_after_hits = 5;
d.short_ohm = 20;
d.short_points = 3;
d.open_ohm = 1e6;
d.open_s = 5;
d.sample_interval_s = 0;
d.detector = struct();
d.budget_s = 0.9 * cfg.safety.max_test_duration;
d.seed = NaN;
d.final_read = true;
d.ref_levels_Ohm = [];
d.sim = struct();
d.save_plot = true;
d.slope_sign = 1;
need = {'phases', 'compliance_A'};
f = fieldnames(s);
for k = 1:numel(f)
    if ~isfield(d, f{k}) && ~any(strcmp(f{k}, need))
        error('run_pbit_test:UnknownField', 'Unknown cfg.pbit field "%s".', f{k});
    end
end
for k = 1:numel(need)
    if ~isfield(s, need{k})
        error('run_pbit_test:MissingField', 'cfg.pbit.%s is required.', need{k});
    end
end
p = d;
for k = 1:numel(f)
    p.(f{k}) = s.(f{k});
end
c = p.compliance_A;
if ~(isscalar(c) && isnumeric(c) && c > 0 && c <= cfg.safety.max_abs_current)
    error('run_pbit_test:BadCompliance', 'compliance_A must be in (0, cfg.safety.max_abs_current] A.');
end
local_need(local_int(p.stop_after_hits) && p.stop_after_hits >= 1, 'stop_after_hits must be an integer >= 1.');
local_need(local_int(p.short_points) && p.short_points >= 1, 'short_points must be an integer >= 1.');
local_need(local_num(p.short_ohm) && p.short_ohm >= 0, 'short_ohm must be >= 0.');
local_need(local_num(p.open_ohm) && p.open_ohm > p.short_ohm, 'open_ohm must be above short_ohm.');
local_need(local_num(p.open_s) && p.open_s > 0, 'open_s must be > 0.');
local_need(local_num(p.sample_interval_s) && p.sample_interval_s >= 0, 'sample_interval_s must be >= 0.');
local_need(local_num(p.budget_s) && p.budget_s > 0, 'budget_s must be > 0.');
local_need(isscalar(p.seed) && isnumeric(p.seed), 'seed must be a number (NaN = from the clock).');
local_need(isscalar(p.slope_sign) && any(p.slope_sign == [-1 1]), 'slope_sign must be +1 or -1.');
local_need(isstruct(p.detector) && isstruct(p.sim), 'detector and sim must be structs.');
local_need(ischar(p.label) && ~isempty(regexp(p.label, '^[A-Za-z0-9_]+$', 'once')), ...
           'label must be letters, digits and underscores.');
r = p.ref_levels_Ohm;
local_need(isempty(r) || (numel(r) == 2 && all(isfinite(r)) && all(r > 0) && r(2) > r(1)), ...
           'ref_levels_Ohm must be [] or [R_low R_high] with 0 < R_low < R_high.');
p.ref_levels_Ohm = r(:).';
if ~isempty(fieldnames(p.sim)) && ~cfg.mode.simulate_instrument
    error('run_pbit_test:SimOnly', 'cfg.pbit.sim is for the simulator only.');
end
pbit_levels(1:20, 1:20, p.detector);        % unknown detector settings fail here
ph = p.phases;
if isstruct(ph); ph = num2cell(ph); end
local_need(iscell(ph) && ~isempty(ph), 'phases must be a non-empty cell of phase structs.');
for k = 1:numel(ph)
    ph{k} = local_phase(ph{k}, k);
end
p.phases = ph(:).';
end

function q = local_phase(ph, k)
% One phase with its defaults; every field checked.
if ~(isstruct(ph) && isscalar(ph) && isfield(ph, 'type'))
    error('run_pbit_test:BadPhase', 'Phase %d must be a scalar struct with a type field.', k);
end
type = char(ph.type);
d = struct();
switch type
    case 'check'
        need = {};
    case 'prepare'
        need = {'biases_V', 'r_lo_Ohm', 'r_hi_Ohm'};
        d.hold_s = 60; d.hold_stop_ohm = NaN; d.settle_s = 0.5;
    case 'find'
        need = {'v_start', 'v_stop'};
        d.v_step = 0.005; d.probe_s = 30; d.eval_s = 10; d.settle_s = 0.5;
        d.jump_ratio = 2.5; d.jump_window_s = 5; d.probe_max_s = NaN; d.drift_frac = 0.02;
    case 'map'
        need = {};
        d.center_V = NaN; d.offsets_V = [-0.01 -0.005 0 0.005 0.01]; d.hold_s = 30;
        d.n_rounds = 3; d.settle_s = 0.5; d.mid_check_s = 10; d.max_shift_V = 0.005;
        d.max_total_shift_V = 0.015; d.slope_sign = NaN; d.drift_dP = 0.3;
    case 'track'
        need = {};
        d.start_V = NaN; d.window_s = 20; d.duration_s = 600; d.v_step = 0.002;
        d.p_hi = 0.75; d.p_lo = 0.25; d.range_V = 0.015; d.idle_windows = 3;
        d.other_windows = 3; d.settle_s = 0.5; d.slope_sign = NaN;
    case 'hold'
        need = {'duration_s'};
        d.V_V = NaN; d.window_s = 20; d.settle_s = 0.5; d.v_min = NaN; d.v_max = NaN;
    case 'gibbs'
        need = {'J', 'V50_V', 'w_V', 'set_V', 'v_lo', 'v_hi', 'n_sweeps'};
        d.h = []; d.beta = 1; d.set_s = 5; d.reset_s = 2; d.reset_sign = -1;
        d.order = 'sequential'; d.m0 = []; d.theta = 0.15; d.r_pre_max_Ohm = NaN;
        d.detect = 'rise'; d.r_pre_min_Ohm = NaN;
        d.settle_s = 0.5; d.name = ''; d.pre_V = NaN; d.pre_s = 2;
    otherwise
        error('run_pbit_test:BadPhaseType', 'Phase %d: unknown type "%s".', k, type);
end
f = fieldnames(ph);
for i = 1:numel(f)
    if ~strcmp(f{i}, 'type') && ~isfield(d, f{i}) && ~any(strcmp(f{i}, need))
        error('run_pbit_test:UnknownField', 'Phase %d (%s): unknown field "%s".', k, type, f{i});
    end
end
for i = 1:numel(need)
    if ~isfield(ph, need{i})
        error('run_pbit_test:MissingField', 'Phase %d (%s): field %s is required.', k, type, need{i});
    end
end
q = d;
for i = 1:numel(f)
    q.(f{i}) = ph.(f{i});
end
q.type = type;
w = sprintf('Phase %d (%s): ', k, type);
switch type
    case 'prepare'
        local_need(isnumeric(q.biases_V) && ~isempty(q.biases_V) && all(isfinite(q.biases_V)), ...
                   [w 'biases_V must be finite and not empty.']);
        q.biases_V = q.biases_V(:).';
        local_need(local_num(q.r_lo_Ohm) && local_num(q.r_hi_Ohm) && q.r_lo_Ohm > 0 && ...
                   q.r_hi_Ohm > q.r_lo_Ohm, [w 'need 0 < r_lo_Ohm < r_hi_Ohm.']);
        local_need(local_num(q.hold_s) && q.hold_s > 0 && local_num(q.settle_s) && ...
                   q.settle_s >= 0 && q.settle_s < q.hold_s, [w 'need 0 <= settle_s < hold_s.']);
        local_need(isscalar(q.hold_stop_ohm) && (isnan(q.hold_stop_ohm) || q.hold_stop_ohm > 0), ...
                   [w 'hold_stop_ohm must be NaN or > 0.']);
    case 'find'
        local_need(local_num(q.v_start) && local_num(q.v_stop) && local_num(q.v_step) && ...
                   q.v_step ~= 0, [w 'v_start, v_stop and a nonzero v_step are required.']);
        local_need(q.v_stop == q.v_start || sign(q.v_step) == sign(q.v_stop - q.v_start), ...
                   [w 'the sign of v_step must point from v_start to v_stop.']);
        local_need(local_num(q.settle_s) && q.settle_s >= 0 && local_num(q.probe_s) && ...
                   q.probe_s > q.settle_s && local_num(q.eval_s) && q.eval_s > 0, ...
                   [w 'need 0 <= settle_s < probe_s and eval_s > 0.']);
        local_need(local_num(q.jump_ratio) && q.jump_ratio > 1 && local_num(q.jump_window_s) && ...
                   q.jump_window_s > 0, [w 'need jump_ratio > 1 and jump_window_s > 0.']);
        local_need(isscalar(q.probe_max_s) && isnumeric(q.probe_max_s) && (isnan(q.probe_max_s) || ...
                   (isfinite(q.probe_max_s) && q.probe_max_s >= q.probe_s)), ...
                   [w 'probe_max_s must be NaN or >= probe_s.']);
        local_need(local_num(q.drift_frac) && q.drift_frac > 0, [w 'drift_frac must be > 0.']);
    case 'map'
        local_need(isnumeric(q.offsets_V) && ~isempty(q.offsets_V) && all(isfinite(q.offsets_V)), ...
                   [w 'offsets_V must be finite and not empty.']);
        q.offsets_V = q.offsets_V(:).';
        local_need(isscalar(q.center_V) && isnumeric(q.center_V), [w 'center_V must be a number or NaN.']);
        local_need(local_int(q.n_rounds) && q.n_rounds >= 1, [w 'n_rounds must be an integer >= 1.']);
        local_need(local_num(q.settle_s) && local_num(q.mid_check_s) && local_num(q.hold_s) && ...
                   q.settle_s >= 0 && q.mid_check_s >= 0 && q.settle_s + q.mid_check_s <= q.hold_s ...
                   && q.hold_s > q.settle_s, [w 'need settle_s + mid_check_s <= hold_s.']);
        local_need(local_num(q.max_shift_V) && q.max_shift_V >= 0 && local_num(q.max_total_shift_V) ...
                   && q.max_total_shift_V >= 0, [w 'shift limits must be >= 0.']);
        local_need(isnan(q.slope_sign) || any(q.slope_sign == [-1 1]), [w 'slope_sign must be NaN, +1 or -1.']);
        local_need(isscalar(q.drift_dP) && isnumeric(q.drift_dP) && (isnan(q.drift_dP) || ...
                   (q.drift_dP > 0 && q.drift_dP <= 1)), [w 'drift_dP must be NaN (off) or in (0, 1].']);
    case 'track'
        local_need(isscalar(q.start_V) && isnumeric(q.start_V), [w 'start_V must be a number or NaN.']);
        local_need(local_num(q.window_s) && q.window_s > 0 && local_num(q.duration_s) && ...
                   q.duration_s > 0 && local_num(q.settle_s) && q.settle_s >= 0, ...
                   [w 'need window_s > 0, duration_s > 0, settle_s >= 0.']);
        local_need(local_num(q.v_step) && q.v_step > 0 && local_num(q.range_V) && q.range_V > 0, ...
                   [w 'need v_step > 0 and range_V > 0.']);
        local_need(local_num(q.p_lo) && local_num(q.p_hi) && q.p_lo >= 0 && q.p_lo < 0.5 && ...
                   q.p_hi > 0.5 && q.p_hi <= 1, [w 'need 0 <= p_lo < 0.5 < p_hi <= 1.']);
        local_need(local_int(q.idle_windows) && q.idle_windows >= 1 && local_int(q.other_windows) ...
                   && q.other_windows >= 1, [w 'idle_windows and other_windows must be integers >= 1.']);
        local_need(isnan(q.slope_sign) || any(q.slope_sign == [-1 1]), [w 'slope_sign must be NaN, +1 or -1.']);
    case 'hold'
        local_need(isscalar(q.V_V) && isnumeric(q.V_V), [w 'V_V must be a number or NaN.']);
        local_need(local_num(q.duration_s) && q.duration_s > 0 && local_num(q.window_s) && ...
                   q.window_s > 0 && local_num(q.settle_s) && q.settle_s >= 0 && ...
                   q.settle_s < q.duration_s, [w 'need duration_s > settle_s >= 0 and window_s > 0.']);
        local_need(local_numnan(q.v_min) && local_numnan(q.v_max) && ~(q.v_min >= q.v_max), ...
                   [w 'v_min and v_max must be NaN or finite, with v_min < v_max.']);
    case 'gibbs'
        q = local_gibbs_phase(q, w);
end
end

function q = local_gibbs_phase(q, w)
% Checks of a gibbs phase (w: the message prefix).
J = q.J;
local_need(isnumeric(J) && isreal(J) && ismatrix(J) && size(J, 1) == size(J, 2) && ...
           size(J, 1) >= 1 && size(J, 1) <= 8 && all(isfinite(J(:))), ...
           [w 'J must be a real finite n x n matrix with 1 <= n <= 8.']);
J = double(J);
local_need(isequal(J, J.') && all(diag(J) == 0), [w 'J must be symmetric with a zero diagonal.']);
n = size(J, 1);
q.J = J;
if isempty(q.h); q.h = zeros(1, n); end
local_need(isnumeric(q.h) && isreal(q.h) && numel(q.h) == n && all(isfinite(q.h(:))), ...
           [w 'h must be [] or n finite numbers.']);
q.h = double(reshape(q.h, 1, n));
local_need(local_num(q.beta) && q.beta >= 0, [w 'beta must be >= 0.']);
local_need(local_num(q.V50_V) && q.V50_V > 0 && local_num(q.w_V) && q.w_V > 0, ...
           [w 'need V50_V > 0 and w_V > 0 (|V| of the attempt).']);
local_need(local_num(q.v_lo) && local_num(q.v_hi) && q.v_lo > 0 && q.v_hi > q.v_lo, ...
           [w 'need 0 < v_lo < v_hi (|V| of the attempt).']);
local_need(isscalar(q.reset_sign) && isnumeric(q.reset_sign) && any(q.reset_sign == [-1 1]), ...
           [w 'reset_sign must be +1 or -1.']);
local_need(local_num(q.set_V) && sign(q.set_V) == -q.reset_sign, ...
           [w 'set_V must be nonzero, with the sign opposite to reset_sign.']);
local_need(local_int(q.n_sweeps) && q.n_sweeps >= 1, [w 'n_sweeps must be an integer >= 1.']);
local_need(local_num(q.settle_s) && q.settle_s >= 0 && local_num(q.set_s) && q.set_s > q.settle_s && ...
           local_num(q.reset_s) && q.reset_s > q.settle_s, ...
           [w 'need 0 <= settle_s < set_s and settle_s < reset_s.']);
local_need((ischar(q.order) || (isstring(q.order) && isscalar(q.order))) && ...
           any(strcmp(char(q.order), {'sequential', 'random'})), [w 'order must be sequential or random.']);
q.order = char(q.order);
local_need(isempty(q.m0) || (isnumeric(q.m0) && numel(q.m0) == n && all(abs(q.m0(:)) == 1)), ...
           [w 'm0 must be [] or n entries of +1 / -1.']);
if isempty(q.m0)
    q.m0 = zeros(1, 0);
else
    q.m0 = double(reshape(q.m0, 1, n));
end
local_need(local_num(q.theta) && q.theta > 0 && q.theta < 5, [w 'theta must be in (0, 5).']);
local_need(isscalar(q.r_pre_max_Ohm) && isnumeric(q.r_pre_max_Ohm) && ~isinf(q.r_pre_max_Ohm) && ...
           (isnan(q.r_pre_max_Ohm) || q.r_pre_max_Ohm > 0), [w 'r_pre_max_Ohm must be NaN (off) or > 0.']);
local_need((ischar(q.detect) || (isstring(q.detect) && isscalar(q.detect))) && ...
           any(strcmp(char(q.detect), {'rise', 'drop'})), [w 'detect must be rise or drop.']);
q.detect = char(q.detect);
local_need(strcmp(q.detect, 'rise') || q.theta < 1, [w 'detect drop needs theta < 1.']);
local_need(isscalar(q.r_pre_min_Ohm) && isnumeric(q.r_pre_min_Ohm) && ~isinf(q.r_pre_min_Ohm) && ...
           (isnan(q.r_pre_min_Ohm) || q.r_pre_min_Ohm > 0), [w 'r_pre_min_Ohm must be NaN (off) or > 0.']);
local_need(~(q.r_pre_min_Ohm >= q.r_pre_max_Ohm), [w 'need r_pre_min_Ohm < r_pre_max_Ohm.']);
local_need(isscalar(q.pre_V) && isnumeric(q.pre_V) && isreal(q.pre_V) && (isnan(q.pre_V) || ...
           (isfinite(q.pre_V) && sign(q.pre_V) == q.reset_sign)), ...
           [w 'pre_V must be NaN (off) or a bias with the sign of reset_sign.']);
local_need(local_num(q.pre_s) && q.pre_s > q.settle_s, [w 'need settle_s < pre_s.']);
q.pre_V = double(q.pre_V);
local_need((ischar(q.name) || (isstring(q.name) && isscalar(q.name))), [w 'name must be text.']);
q.name = char(q.name);
local_need(isempty(q.name) || ~isempty(regexp(q.name, '^[A-Za-z0-9_]+$', 'once')), ...
           [w 'name must be letters, digits and underscores.']);
end

function [est, volts] = local_estimate(p)
% Planned time [s] and every explicit voltage of the phases.
est = 2 * double(logical(p.final_read));
volts = zeros(1, 0);
for k = 1:numel(p.phases)
    q = p.phases{k};
    switch q.type
        case 'check'
            est = est + 5;
        case 'prepare'
            est = est + numel(q.biases_V) * (q.hold_s + 2);
            volts = [volts, q.biases_V]; %#ok<AGROW>
        case 'find'
            n = floor((q.v_stop - q.v_start) / q.v_step + 1e-9) + 1;
            pm = q.probe_s;
            if isfinite(q.probe_max_s); pm = q.probe_max_s; end
            est = est + n * pm;
            volts = [volts, q.v_start + (0:n - 1) * q.v_step]; %#ok<AGROW>
        case 'map'
            nh = numel(q.offsets_V);
            if isfinite(q.drift_dP); nh = nh + 2 - double(any(q.offsets_V == 0)); end
            est = est + q.n_rounds * nh * q.hold_s;
            if isfinite(q.center_V); volts = [volts, q.center_V, q.center_V + q.offsets_V]; end %#ok<AGROW>
        case 'track'
            est = est + q.duration_s;
            if isfinite(q.start_V); volts = [volts, q.start_V + [-1 1] * q.range_V]; end %#ok<AGROW>
        case 'hold'
            est = est + q.duration_s;
            if isfinite(q.V_V); volts = [volts, q.V_V]; end %#ok<AGROW>
        case 'gibbs'
            % per update: the two holds and two checks (a check takes about
            % 1.1 s on the 4200A; 2 s each here, not the 5 s of a check phase,
            % so that a long block is not refused for twice its real time)
            % (+ the pre-RESET hold and its check when pre_V is set)
            pre = isfinite(q.pre_V);
            est = est + q.n_sweeps * size(q.J, 1) * (q.set_s + q.reset_s + 4 + pre * (q.pre_s + 2));
            volts = [volts, q.set_V, q.reset_sign * [q.v_lo, q.v_hi]]; %#ok<AGROW>
            if pre; volts = [volts, q.pre_V]; end %#ok<AGROW>
    end
end
end

function local_need(tf, msg)
if ~tf
    error('run_pbit_test:BadParameter', '%s', msg);
end
end

function tf = local_num(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v);
end

function tf = local_int(v)
tf = local_num(v) && v == round(v);
end

function tf = local_numnan(v)
% A real scalar number or NaN (not Inf).
tf = isscalar(v) && isnumeric(v) && isreal(v) && ~isinf(v);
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
ctx = local_row(ctx, 'contact', c.voltage_V, ctx.clk() - ctx.tStart, NaN, c.voltage_V, ...
                c.current_A, c.conductance_S, c.resistance_Ohm, false, verdict);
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
configure_instruments(ctx.inst, ctx.cfg, 'read');
[ctx, R, okR] = local_read(ctx);
if ctx.stop; return; end
if ~okR || R > ctx.p.open_ohm
    ctx = local_stop(ctx, 'safety', sprintf('read after the contact check: R = %.4g Ohm', R));
    return;
end
note = sprintf('contact R = %.4g Ohm, read R = %.4g Ohm', c.resistance_Ohm, R);
end

function [ctx, out, note] = local_prepare(ctx, ph)
% Holds at ph.biases_V (in order), 0 V and a read after each, until the read
% resistance is in [r_lo_Ohm, r_hi_Ohm].
out = 'not_ready';
note = '';
lo = ph.r_lo_Ohm;
hi = ph.r_hi_Ohm;
R0 = ctx.R_read;
if ~isfinite(R0)
    [ctx, R0, okR] = local_read(ctx);
    if ctx.stop; return; end
    if ~okR
        ctx = local_stop(ctx, 'safety', 'read before prepare failed');
        return;
    end
end
if R0 >= lo && R0 <= hi
    out = 'ready';
    note = sprintf('read R = %.4g Ohm already in [%g, %g] Ohm', R0, lo, hi);
    return;
end
down = R0 > hi;
for k = 1:numel(ph.biases_V)
    V = ph.biases_V(k);
    ctx = local_start_hold(ctx, V);
    tt = zeros(0, 1);
    RR = zeros(0, 1);
    early = false;
    hitEnd = false;
    while ~ctx.stop && ~early && ctx.clk() - ctx.tHold0 < ph.hold_s
        % 1 s chunks, so an early end comes within about 1 s. When R is brought
        % down, the hold also ends right after its first compliance hit (R at
        % bias is then at or below |V| / compliance_A); the stop criteria of
        % local_sample, stop_after_hits included, still apply.
        [ctx, S] = local_sample(ctx, min(1, ph.hold_s - (ctx.clk() - ctx.tHold0)), down);
        tt = [tt; S.th]; %#ok<AGROW>
        RR = [RR; S.R]; %#ok<AGROW>
        if down && any(S.hit)
            early = true;
            hitEnd = true;
        elseif isfinite(ph.hold_stop_ohm) && numel(RR) >= 10
            m = median(RR(end - 9:end), 'omitnan');
            early = (down && m <= ph.hold_stop_ohm) || (~down && m >= ph.hold_stop_ohm);
        end
    end
    dur = ctx.clk() - ctx.tHold0;
    sel = tt >= ph.settle_s;
    L = pbit_levels(RR(sel), tt(sel), ctx.p.detector, ctx.ref);
    readR = NaN;
    if ~ctx.stop
        ctx = local_set(ctx, 0);
    end
    if ~ctx.stop
        [ctx, readR, okR] = local_read(ctx);
        if ~ctx.stop && ~okR
            ctx = local_stop(ctx, 'safety', sprintf('read after the %+.3f V hold failed', V));
        end
    end
    if ctx.stop
        oc = ctx.stopKind;
    elseif readR >= lo && readR <= hi
        oc = 'ready';
    elseif (down && readR < lo) || (~down && readR > hi)
        oc = 'overshoot';
    else
        oc = 'next';
    end
    hitTxt = '';
    if hitEnd; hitTxt = ' (compliance hit)'; end
    ctx = local_decision(ctx, ph.settle_s, dur, L, oc, sprintf( ...
        'median R at bias %.4g Ohm, read R %.4g Ohm, early end %d%s', median(RR, 'omitnan'), readR, ...
        early, hitTxt));
    ctx = local_hold_row(ctx, ctx.iRound, ctx.iHold, V, dur, L, readR, oc);
    if ctx.stop; return; end
    if any(strcmp(oc, {'ready', 'overshoot'}))
        out = oc;
        note = sprintf('read R = %.4g Ohm after the %+.3f V hold (band [%g, %g] Ohm)', readR, V, lo, hi);
        return;
    end
end
note = sprintf('read R = %.4g Ohm after the last bias %+.3f V (band [%g, %g] Ohm)', ...
               ctx.R_read, ph.biases_V(end), lo, hi);
end

function [ctx, out, note] = local_find(ctx, ph)
% Step the bias until the telegraph appears ('found') or R jumps ('jumped').
% A step whose median R still drifts at probe_s stays on ('extend'), one
% eval_s at a time up to probe_max_s; the detector sees the last
% probe_s - settle_s only.
out = 'not_found';
note = '';
nSteps = floor((ph.v_stop - ph.v_start) / ph.v_step + 1e-9) + 1;
nEval = floor((ph.probe_s - ph.settle_s) / ph.eval_s);
cps = unique([ph.settle_s + (1:nEval) * ph.eval_s, ph.probe_s]);
nBase = numel(cps);
pmax = ph.probe_s;
if isfinite(ph.probe_max_s); pmax = ph.probe_max_s; end
if pmax > ph.probe_s
    nX = floor((pmax - ph.probe_s) / ph.eval_s + 1e-9);
    cps = [cps, unique([ph.probe_s + (1:nX) * ph.eval_s, pmax])];
end
win = ph.probe_s - ph.settle_s;
Rref = NaN;
V = ph.v_start;
for k = 1:nSteps
    V = ph.v_start + (k - 1) * ph.v_step;
    ctx = local_start_hold(ctx, V);
    tt = zeros(0, 1);
    RR = zeros(0, 1);
    L = pbit_levels([], []);
    jumped = false;
    Rj = NaN;
    action = 'next_bias';
    for c = 1:numel(cps)
        if ctx.stop; break; end
        [ctx, S] = local_sample(ctx, cps(c) - (ctx.clk() - ctx.tHold0));
        tt = [tt; S.th]; %#ok<AGROW>
        RR = [RR; S.R]; %#ok<AGROW>
        if ctx.stop || isempty(tt); break; end
        w0 = max(ph.settle_s, tt(end) - win);
        sel = tt >= w0;
        L = pbit_levels(RR(sel), tt(sel), ctx.p.detector, ctx.ref);
        if isnan(Rref)
            Rref = median(RR(tt >= ph.settle_s & tt < ph.settle_s + ph.eval_s), 'omitnan');
        end
        Rj = median(RR(tt >= tt(end) - ph.jump_window_s), 'omitnan');
        jumped = isfinite(Rref) && isfinite(Rj) && ...
                 (Rj >= ph.jump_ratio * Rref || Rj <= Rref / ph.jump_ratio);
        drift = local_drift(tt, RR, ph.settle_s, ph.eval_s);
        txt = L.note;
        if L.switching
            action = 'found';
        elseif jumped
            action = 'jumped';
        elseif c < nBase
            action = 'continue';
        elseif c < numel(cps) && abs(drift) >= ph.drift_frac
            action = 'extend';
            txt = sprintf('%s; median R %+.1f%% over the last %g s', L.note, 100 * drift, ph.eval_s);
        else
            action = 'next_bias';
        end
        ctx = local_decision(ctx, w0, tt(end), L, action, txt);
        if ~any(strcmp(action, {'continue', 'extend'})); break; end
    end
    if ctx.stop; action = ctx.stopKind; end
    ctx = local_hold_row(ctx, ctx.iRound, ctx.iHold, V, ctx.clk() - ctx.tHold0, L, NaN, action);
    if ctx.stop; return; end
    if L.switching
        ctx.V_found = V;
        if strcmp(L.levels_source, 'own'); ctx.ref = [L.R_low_Ohm, L.R_high_Ohm]; end
        out = 'found';
        note = sprintf('switching at %+.3f V: P_hiR %.2f, %d transitions, levels %.4g / %.4g Ohm', ...
                       V, L.p_hiR, L.n_trans, L.R_low_Ohm, L.R_high_Ohm);
        return;
    end
    if jumped
        out = 'jumped';
        note = sprintf('median R at bias moved from %.4g to %.4g Ohm at %+.3f V', Rref, Rj, V);
        return;
    end
end
note = sprintf('no switching from %+.3f to %+.3f V', ph.v_start, V);
end

function d = local_drift(tt, RR, settle_s, eval_s)
% Relative change of the median R at bias: the last eval_s against the eval_s
% before it (NaN with fewer than 5 finite samples in either window).
d = NaN;
if isempty(tt); return; end
t1 = tt(end);
a = RR(tt >= settle_s & tt > t1 - eval_s);
b = RR(tt >= settle_s & tt > t1 - 2 * eval_s & tt <= t1 - eval_s);
a = a(isfinite(a));
b = b(isfinite(b));
if numel(a) < 5 || numel(b) < 5; return; end
d = median(a) / median(b) - 1;
end

function [ctx, out, note] = local_map(ctx, ph)
% Rounds of holds at center + offsets_V in random order; P_hiR(V) fit per round,
% recenter on V50 (at most max_shift_V per round, max_total_shift_V in all).
% With drift_dP (not NaN) every round starts and ends at the center: a round
% whose two center P_hiR differ by more than drift_dP drifted (V50 moved during
% the round), so it neither recenters nor enters the fit of all rounds.
out = 'done';
note = '';
c0 = ph.center_V;
if ~isfinite(c0); c0 = ctx.V_found; end
if ~isfinite(c0)
    out = 'no_center';
    note = 'no center: set center_V or run find first';
    return;
end
slope = local_slope(ph.slope_sign, ctx);
ceilV = ctx.cfg.safety.max_abs_voltage;
offs = ph.offsets_V;
chk = isfinite(ph.drift_dP);
rest = 1:numel(offs);
if chk; rest(find(offs == 0, 1)) = []; end
z = zeros(1, double(chk));                  % the center holds of the drift check
center = c0;
shiftTot = 0;
idle = 0;
nDrift = 0;
allV = zeros(0, 1);
allP = zeros(0, 1);
allW = zeros(0, 1);
for r = 1:ph.n_rounds
    ctx.iRound = r;
    ord = [z, offs(rest(randperm(ctx.rs, numel(rest)))), z];
    hs = struct('V', {}, 'idx', {}, 'dur', {}, 't', {}, 'R', {}, 't0', {});
    for j = 1:numel(ord)
        V = center + ord(j);
        if abs(V) > ceilV + 1e-12
            ctx.iHold = ctx.iHold + 1;
            ctx.Vbias = V;
            hs(end + 1) = struct('V', V, 'idx', ctx.iHold, 'dur', 0, 't', zeros(0, 1), ...
                                 'R', zeros(0, 1), 't0', NaN); %#ok<AGROW>
            ctx = local_decision(ctx, NaN, NaN, pbit_levels([], []), 'skip', 'above the ceiling');
            continue;
        end
        ctx = local_start_hold(ctx, V);
        t0 = ctx.tHold0 - ctx.tStart;
        [ctx, S] = local_sample(ctx, ph.settle_s + ph.mid_check_s);
        tt = S.th;
        RR = S.R;
        if ~ctx.stop
            sel = tt >= ph.settle_s;
            Lm = pbit_levels(RR(sel), tt(sel), ctx.p.detector, ctx.ref);
            if isnan(Lm.p_hiR) && Lm.frac_out > 0.5
                ctx = local_decision(ctx, ph.settle_s, tt(end), Lm, 'end_hold', 'mostly outside the levels');
            else
                [ctx, S] = local_sample(ctx, ph.hold_s - (ctx.clk() - ctx.tHold0));
                tt = [tt; S.th]; %#ok<AGROW>
                RR = [RR; S.R]; %#ok<AGROW>
            end
        end
        hs(end + 1) = struct('V', V, 'idx', ctx.iHold, 'dur', ctx.clk() - ctx.tHold0, 't', tt, ...
                             'R', RR, 't0', t0); %#ok<AGROW>
        if ctx.stop; break; end
    end

    % levels of this round, then every hold again with the final levels
    nh = numel(hs);
    Ls = cell(1, nh);
    for i = 1:nh
        sel = hs(i).t >= ph.settle_s;
        Ls{i} = pbit_levels(hs(i).R(sel), hs(i).t(sel), ctx.p.detector, ctx.ref);
    end
    good = cellfun(@(q) q.switching && strcmp(q.levels_source, 'own'), Ls);
    if any(good)
        lo = cellfun(@(q) q.R_low_Ohm, Ls);
        hi = cellfun(@(q) q.R_high_Ohm, Ls);
        ctx.ref = [median(lo(good)), median(hi(good))];
        for i = 1:nh
            sel = hs(i).t >= ph.settle_s;
            Ls{i} = pbit_levels(hs(i).R(sel), hs(i).t(sel), ctx.p.detector, ctx.ref);
        end
    end
    Vr = reshape([hs.V], [], 1);
    Dr = reshape([hs.dur], [], 1);
    Pr = NaN(nh, 1);
    nSw = 0;
    for i = 1:nh
        Pr(i) = Ls{i}.p_hiR;
        nSw = nSw + double(Ls{i}.switching);
        if hs(i).dur == 0 && isempty(hs(i).t)
            oc = 'skipped';
        elseif ctx.stop && i == nh
            oc = ctx.stopKind;
        else
            oc = 'ok';
        end
        ctx = local_hold_row(ctx, r, hs(i).idx, hs(i).V, hs(i).dur, Ls{i}, NaN, oc);
    end
    if ctx.stop; return; end

    % drift check: P_hiR of the first and the last hold (both at the center)
    drift = false;
    dPc = NaN;
    dPm = NaN;
    if chk && nh >= 2 && isfinite(Pr(1)) && isfinite(Pr(nh))
        dPc = Pr(nh) - Pr(1);
        dt = hs(nh).t0 - hs(1).t0;
        if dt > 0; dPm = 60 * dPc / dt; end
        drift = abs(dPc) > ph.drift_dP;
    end
    F = pbit_sigmoid_fit(Vr, Pr, Dr);
    if drift
        nDrift = nDrift + 1;
        shift = 0;
    else
        allV = [allV; Vr]; %#ok<AGROW>
        allP = [allP; Pr]; %#ok<AGROW>
        allW = [allW; Dr]; %#ok<AGROW>
        if F.ok
            shift = max(-ph.max_shift_V, min(ph.max_shift_V, F.V50_V - center));
            ctx.V50 = F.V50_V;
            ctx.w = F.w_V;
            [ctx, slope] = local_fit_slope(ctx, F, slope);
        elseif strcmp(F.side, 'all_high')
            shift = -slope * ph.max_shift_V;
        elseif strcmp(F.side, 'all_low')
            shift = slope * ph.max_shift_V;
        else
            shift = 0;
        end
        if ~isfinite(shift); shift = 0; end
    end
    newTot = max(-ph.max_total_shift_V, min(ph.max_total_shift_V, shiftTot + shift));
    shift = newTot - shiftTot;
    shiftTot = newTot;
    rec = struct('phase_index', ctx.iPhase, 'round_index', r, 'center_V', center, 'side', F.side, ...
                 'V50_V', F.V50_V, 'w_V', F.w_V, 'rmse', F.rmse, 'n_switching', nSw, ...
                 'n_holds', nh, 'shift_V', shift, 'drift', double(drift), 'dP_center', dPc, ...
                 'dP_per_min', dPm);
    if isempty(ctx.rounds); ctx.rounds = rec; else; ctx.rounds(end + 1) = rec; end
    if drift
        ctx = local_decision(ctx, NaN, NaN, pbit_levels([], []), 'drift', sprintf( ...
            ['round %d: P_hiR at the center %.3f -> %.3f (%+.3f per min), change above drift_dP %.2f: ' ...
             'V50 moved during the round; fit %s (V50 %.4f V) not used, center stays %+.4f V'], ...
            r, Pr(1), Pr(nh), dPm, ph.drift_dP, F.side, F.V50_V, center));
    else
        dTxt = '';
        if isfinite(dPc); dTxt = sprintf('; center P_hiR %.3f -> %.3f', Pr(1), Pr(nh)); end
        ctx = local_decision(ctx, NaN, NaN, pbit_levels([], []), 'recenter', sprintf( ...
            'round %d: fit %s, V50 %.4f V, w %.3g V, %d/%d holds switching, center %+.4f -> %+.4f V%s', ...
            r, F.side, F.V50_V, F.w_V, nSw, nh, center, center + shift, dTxt));
    end
    center = center + shift;
    if all(isnan(Pr))
        out = 'lost';
        note = sprintf('round %d: no hold with a usable P_hiR (levels changed?)', r);
        return;
    end
    if nSw == 0; idle = idle + 1; else; idle = 0; end
    if idle >= 2
        out = 'lost';
        note = sprintf('rounds %d and %d: no switching hold', r - 1, r);
        return;
    end
end
if nDrift == ph.n_rounds
    out = 'drift';
    note = sprintf('all %d round(s) drifted (P_hiR at the center changed by more than %.2f): no fit', ...
                   nDrift, ph.drift_dP);
    return;
end
F = pbit_sigmoid_fit(allV, allP, allW);
if F.ok
    ctx.V50 = F.V50_V;
    ctx.w = F.w_V;
    ctx = local_fit_slope(ctx, F, slope);
end
note = sprintf('fit of all rounds %s: V50 %.4f V, w %.3g V; last center %+.4f V', ...
               F.side, F.V50_V, F.w_V, center);
if nDrift > 0
    note = sprintf('%s; %d of %d round(s) drifted, left out', note, nDrift, ph.n_rounds);
end
end

function [ctx, out, note] = local_track(ctx, ph)
% Follow V50: after every window step the bias to keep P_hiR in [p_lo, p_hi];
% with fewer than 2 transitions for idle_windows windows, step toward 0.5.
out = 'done';
note = '';
V0 = ph.start_V;
if ~isfinite(V0); V0 = ctx.V50; end
if ~isfinite(V0); V0 = ctx.V_found; end
if ~isfinite(V0)
    out = 'no_center';
    note = 'no start bias: set start_V or run find / map first';
    return;
end
ceilV = ctx.cfg.safety.max_abs_voltage;
if abs(V0) > ceilV + 1e-12
    out = 'bad_bias';
    note = sprintf('start bias %+.4f V is above the ceiling', V0);
    return;
end
slope = local_slope(ph.slope_sign, ctx);
tEnd = ctx.clk() + ph.duration_s;
V = V0;
idle = 0;
nanW = 0;
nMoves = 0;
while ~ctx.stop && ctx.clk() < tEnd && strcmp(out, 'done')
    ctx = local_start_hold(ctx, V);
    [ctx, S] = local_sample(ctx, min(ph.settle_s, tEnd - ctx.clk()));
    tt = S.th;
    RR = S.R;
    Vn = V;
    while ~ctx.stop && ctx.clk() < tEnd
        w0 = ctx.clk() - ctx.tHold0;
        [ctx, S] = local_sample(ctx, min(ph.window_s, tEnd - ctx.clk()));
        tt = [tt; S.th]; %#ok<AGROW>
        RR = [RR; S.R]; %#ok<AGROW>
        if ctx.stop || ctx.clk() - ctx.tHold0 - w0 < 0.5 * ph.window_s; break; end
        Lw = pbit_levels(S.R, S.th, ctx.p.detector, ctx.ref);
        P = Lw.p_hiR;
        step = 0;
        action = 'stay';
        if isnan(P)
            nanW = nanW + 1;
            if nanW >= ph.other_windows
                out = 'lost';
                action = 'lost';
                note = sprintf('%d windows without a usable P_hiR at %+.4f V', nanW, V);
            end
        else
            nanW = 0;
            if Lw.switching && strcmp(Lw.levels_source, 'own')
                ctx.ref = [Lw.R_low_Ohm, Lw.R_high_Ohm];
            end
            if Lw.n_trans < 2; idle = idle + 1; else; idle = 0; end
            if idle >= ph.idle_windows
                if P >= 0.5; step = -slope * ph.v_step; else; step = slope * ph.v_step; end
                idle = 0;
                action = 'step_idle';
            elseif P > ph.p_hi
                step = -slope * ph.v_step;
                action = 'step';
            elseif P < ph.p_lo
                step = slope * ph.v_step;
                action = 'step';
            end
        end
        if step ~= 0
            Vn = V + step;
            if abs(Vn - V0) > ph.range_V + 1e-12 || abs(Vn) > ceilV + 1e-12
                out = 'lost';
                action = 'lost';
                note = sprintf('next bias %+.4f V is outside %+.4f +- %.4f V or above the ceiling', ...
                               Vn, V0, ph.range_V);
                Vn = V;
            end
        end
        ctx = local_decision(ctx, w0, ctx.clk() - ctx.tHold0, Lw, action, ...
                             sprintf('%s; next %+.4f V', Lw.note, Vn));
        if ~strcmp(out, 'done') || Vn ~= V; break; end
    end
    sel = tt >= ph.settle_s;
    L = pbit_levels(RR(sel), tt(sel), ctx.p.detector, ctx.ref);
    if ctx.stop
        oc = ctx.stopKind;
    elseif ~strcmp(out, 'done')
        oc = out;
    elseif Vn ~= V
        oc = 'moved';
    else
        oc = 'end';
    end
    ctx = local_hold_row(ctx, 0, ctx.iHold, V, ctx.clk() - ctx.tHold0, L, NaN, oc);
    if Vn ~= V
        nMoves = nMoves + 1;
        V = Vn;
    end
end
ctx.V_track = V;
if strcmp(out, 'done')
    note = sprintf('%d bias step(s), final bias %+.4f V', nMoves, V);
end
end

function [ctx, out, note] = local_hold(ctx, ph)
% One long hold; every window of window_s is logged as a decision row.
out = 'done';
V = ph.V_V;
if ~isfinite(V); V = ctx.V_track; end
if ~isfinite(V); V = ctx.V50; end
if ~isfinite(V); V = ctx.V_found; end
if ~isfinite(V)
    out = 'no_center';
    note = 'no bias: set V_V or run find / map / track first';
    return;
end
if abs(V) > ctx.cfg.safety.max_abs_voltage + 1e-12
    out = 'bad_bias';
    note = sprintf('bias %+.4f V is above the ceiling', V);
    return;
end
if V < ph.v_min - 1e-12 || V > ph.v_max + 1e-12
    out = 'bad_bias';
    note = sprintf('bias %+.4f V is outside [v_min, v_max] = [%+.4f, %+.4f] V', V, ph.v_min, ph.v_max);
    return;
end
ctx = local_start_hold(ctx, V);
[ctx, S] = local_sample(ctx, ph.settle_s);
tt = S.th;
RR = S.R;
while ~ctx.stop && ctx.clk() - ctx.tHold0 < ph.duration_s
    w0 = ctx.clk() - ctx.tHold0;
    [ctx, S] = local_sample(ctx, min(ph.window_s, ph.duration_s - w0));
    tt = [tt; S.th]; %#ok<AGROW>
    RR = [RR; S.R]; %#ok<AGROW>
    if isempty(S.t); continue; end
    Lw = pbit_levels(S.R, S.th, ctx.p.detector, ctx.ref);
    if Lw.switching && strcmp(Lw.levels_source, 'own')
        ctx.ref = [Lw.R_low_Ohm, Lw.R_high_Ohm];
    end
    ctx = local_decision(ctx, w0, ctx.clk() - ctx.tHold0, Lw, 'window', Lw.note);
end
sel = tt >= ph.settle_s;
L = pbit_levels(RR(sel), tt(sel), ctx.p.detector, ctx.ref);
oc = 'done';
if ctx.stop; oc = ctx.stopKind; end
dur = ctx.clk() - ctx.tHold0;
ctx = local_hold_row(ctx, 0, ctx.iHold, V, dur, L, NaN, oc);
note = sprintf('%+.4f V for %.0f s: P_hiR %.3f, %d transitions, rates %.3g / %.3g Hz (low->high / high->low)', ...
               V, dur, L.p_hiR, L.n_trans, L.rate_LH_hz, L.rate_HL_hz);
end

function [ctx, out, note] = local_gibbs(ctx, ph)
% Time-multiplexed Gibbs sampling on the one cell (gibbs phase in the help):
% every update of a spin is a SET hold, a check, a write attempt at the |V|
% that the other spins set, and a check (with pre_V: first a pre-RESET hold
% and a check). Holds and checks are the ones of the hold and check phases,
% so every update is logged like a write p-bit attempt.
out = 'done';
n = size(ph.J, 1);
ceilV = ctx.cfg.safety.max_abs_voltage;
if abs(ph.set_V) > ceilV + 1e-12 || ph.v_hi > ceilV + 1e-12 || abs(ph.pre_V) > ceilV + 1e-12
    out = 'bad_bias';
    note = sprintf('set_V %+.3f V, v_hi %.3f V or pre_V %+.3f V is above the ceiling %.3f V', ph.set_V, ...
                   ph.v_hi, ph.pre_V, ceilV);
    return;
end
blk = ph.name;
if isempty(blk); blk = sprintf('phase%d', ctx.iPhase); end
m = ph.m0;
if isempty(m); m = 2 * double(rand(ctx.rs, 1, n) < 0.5) - 1; end
local_gibbs_spec(ctx, ph, blk, m);
hSet = struct('V_V', ph.set_V, 'duration_s', ph.set_s, 'window_s', ph.set_s, ...
              'settle_s', ph.settle_s, 'v_min', NaN, 'v_max', NaN);
hTry = struct('V_V', NaN, 'duration_s', ph.reset_s, 'window_s', ph.reset_s, ...
              'settle_s', ph.settle_s, 'v_min', NaN, 'v_max', NaN);
pre = isfinite(ph.pre_V);
hPre = struct('V_V', ph.pre_V, 'duration_s', ph.pre_s, 'window_s', ph.pre_s, ...
              'settle_s', ph.settle_s, 'v_min', NaN, 'v_max', NaN);
nU = 0;
nValid = 0;
nUp = 0;
nClip = 0;
for sw = 1:ph.n_sweeps
    ctx.iRound = sw;
    ord = 1:n;
    if strcmp(ph.order, 'random'); ord = randperm(ctx.rs, n); end
    for i = ord
        nU = nU + 1;
        I = ph.h(i) + ph.J(i, :) * m.';
        Vraw = ph.V50_V + 2 * ph.beta * ph.w_V * I;
        Va = round(min(max(Vraw, ph.v_lo), ph.v_hi), 3);
        clipped = Vraw < ph.v_lo - 5e-4 || Vraw > ph.v_hi + 5e-4;
        Rpre = NaN;
        Rpost = NaN;
        Rhrs = NaN;
        hS = NaN;
        hA = NaN;
        if pre                                    % pre-RESET hold and its check
            ctx = local_hold(ctx, hPre);
            if ~ctx.stop
                [ctx, Rhrs] = local_gibbs_read(ctx);
            end
        end
        if ~ctx.stop
            ctx = local_hold(ctx, hSet);
        end
        if ~ctx.stop
            hS = ctx.iHold;
            [ctx, Rpre] = local_gibbs_read(ctx);
        end
        if ~ctx.stop
            hTry.V_V = ph.reset_sign * Va;
            ctx = local_hold(ctx, hTry);
            hA = ctx.iHold;
        end
        if ~ctx.stop
            [ctx, Rpost] = local_gibbs_read(ctx);
        end
        ratio = Rpost / Rpre;
        valid = isfinite(ratio) && ~(Rpre > ph.r_pre_max_Ohm) && ~(Rpre < ph.r_pre_min_Ohm);
        mOld = m(i);
        if valid
            if strcmp(ph.detect, 'drop')
                m(i) = 2 * double(ratio < 1 - ph.theta) - 1;
            else
                m(i) = 2 * double(ratio > 1 + ph.theta) - 1;
            end
            nValid = nValid + 1;
            nUp = nUp + double(m(i) == 1);
        end
        nClip = nClip + double(clipped);
        st = local_spin_txt(m);
        row = struct('timestamp_s', ctx.clk() - ctx.tStart, 'phase_index', ctx.iPhase, 'block', blk, ...
            'sweep', sw, 'update_index', nU, 'spin', i, 'field_I', I, 'V_raw_V', Vraw, 'V_abs_V', Va, ...
            'bias_V', ph.reset_sign * Va, 'clipped', double(clipped), ...
            'P_ideal', 1 / (1 + exp(-2 * ph.beta * I)), 'P_cal', 1 / (1 + exp(-(Va - ph.V50_V) / ph.w_V)), ...
            'R_pre_Ohm', Rpre, 'R_post_Ohm', Rpost, 'ratio', ratio, 'valid', double(valid), ...
            'm_old', mOld, 'm_new', m(i), 'state', st, 'code', sum((m + 1) / 2 .* 2 .^ (0:n - 1)), ...
            'set_hold', hS, 'attempt_hold', hA);
        append_measurement_row(ctx.gibbs_csv, row);
        ctx.nGibbs = ctx.nGibbs + 1;
        cl = '';
        if clipped; cl = sprintf(' (clipped from %.3f V)', Vraw); end
        if pre; cl = sprintf('%s, pre-RESET %+.3f V read %.4g Ohm', cl, ph.pre_V, Rhrs); end
        log_message(ctx.run, 'INFO', ['gibbs %s sweep %d/%d spin %d: I %+.3g, attempt %+.3f V%s, ' ...
                    'read %.4g -> %.4g Ohm (x%.3f), valid %d: m %+d -> %+d, state %s'], blk, sw, ...
                    ph.n_sweeps, i, I, ph.reset_sign * Va, cl, Rpre, Rpost, ratio, valid, mOld, m(i), st);
        if ctx.stop; break; end
    end
    if ctx.stop; break; end
end
ctx.iRound = 0;
note = sprintf('block %s: %d updates (%d valid, %d up, %d clipped), last state %s', ...
               blk, nU, nValid, nUp, nClip, local_spin_txt(m));
end

function [ctx, R] = local_gibbs_read(ctx)
% A check (contact + read); R = the read, NaN when the check stopped the run.
ctx = local_check(ctx);
R = NaN;
if ~ctx.stop; R = ctx.R_read; end
end

function s = local_spin_txt(m)
% Spins as letters: u = +1, d = -1 (spin 1 first).
s = repmat('d', 1, numel(m));
s(m > 0) = 'u';
end

function local_gibbs_spec(ctx, ph, blk, m0)
% The problem and settings of a gibbs phase: pbit_gibbs_block_<k>_<name>.json.
s = struct('name', blk, 'phase_index', ctx.iPhase, 'n', size(ph.J, 1), 'J', ph.J, 'h', ph.h, ...
           'beta', ph.beta, 'V50_V', ph.V50_V, 'w_V', ph.w_V, 'set_V', ph.set_V, 'set_s', ph.set_s, ...
           'reset_s', ph.reset_s, 'reset_sign', ph.reset_sign, 'v_lo', ph.v_lo, 'v_hi', ph.v_hi, ...
           'n_sweeps', ph.n_sweeps, 'order', ph.order, 'm0', m0, 'theta', ph.theta, ...
           'detect', ph.detect, 'r_pre_min_Ohm', ph.r_pre_min_Ohm, ...
           'r_pre_max_Ohm', ph.r_pre_max_Ohm, 'settle_s', ph.settle_s, 'seed', ctx.seed, ...
           'pre_V', ph.pre_V, 'pre_s', ph.pre_s);
f = fullfile(ctx.run.dir, sprintf('pbit_gibbs_block_%d_%s.json', ctx.iPhase, blk));
fid = fopen(f, 'w');
if fid < 0
    log_message(ctx.run, 'WARN', 'could not write %s', f);
    return;
end
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', jsonencode(s));
end

function slope = local_slope(phSlope, ctx)
% Sign of dP_hiR/dV: the phase's slope_sign, else the run's (last fit, else
% cfg.pbit.slope_sign); never NaN or 0.
slope = phSlope;
if ~(isscalar(slope) && any(slope == [-1 1])); slope = ctx.slope; end
if ~(isscalar(slope) && any(slope == [-1 1])); slope = ctx.p.slope_sign; end
end

function [ctx, slope] = local_fit_slope(ctx, F, slope)
% Take the slope sign of a fit only when it is +1 or -1.
sg = sign(F.w_V);
if isscalar(sg) && any(sg == [-1 1])
    ctx.slope = sg;
    slope = sg;
end
end

% ========================================================================
function ctx = local_ctx(run, cfgRun, p, inst, seed)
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
ctx.tOpen0 = NaN;
ctx.vmax = 0;
ctx.Vnow = 0;
ctx.Vbias = 0;
ctx.ref = p.ref_levels_Ohm;
ctx.slope = p.slope_sign;
ctx.V_found = NaN;
ctx.V50 = NaN;
ctx.w = NaN;
ctx.V_track = NaN;
ctx.rs = RandStream('mt19937ar', 'Seed', mod(round(seed), 2^32));
ctx.seed = seed;
ctx.iPhase = 0;
ctx.phaseType = '';
ctx.iRound = 0;
ctx.iHold = 0;
ctx.tHold0 = ctx.tStart;
ctx.R_read = NaN;
ctx.R_read_first = NaN;
ctx.phases = struct('index', {}, 'type', {}, 'outcome', {}, 'note', {}, 't_start_s', {}, 't_end_s', {});
ctx.holds = struct([]);
ctx.rounds = struct([]);
ctx.dec_csv = fullfile(run.dir, 'pbit_decisions.csv');
ctx.hold_csv = fullfile(run.dir, 'pbit_holds.csv');
ctx.gibbs_csv = fullfile(run.dir, 'pbit_gibbs.csv');
ctx.nGibbs = 0;
end

function [ctx, S] = local_sample(ctx, durS, untilHit)
% Sample the current at the present bias for durS s; apply the stop criteria.
% S.t: time since the run start, S.th: time since the hold start, S.R: |V/I|,
% S.hit: compliance hit. untilHit true (default false): return right after the
% first sample with a compliance hit, once the stop criteria are applied.
if nargin < 3; untilHit = false; end
inst = ctx.inst;
p = ctx.p;
cap = max(16, ceil(max(durS, 0) / 0.05) + 16);
S.t = NaN(cap, 1);
S.th = NaN(cap, 1);
S.R = NaN(cap, 1);
S.hit = false(cap, 1);
n = 0;
tEnd = ctx.clk() + durS;
tPrev = -Inf;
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
    [iA, info] = measure_current(inst, ctx.cfg, 1);
    ts = ctx.clk();
    if inst.Simulate && ts <= t0m          % a reading must take time
        inst.Sim.advance(inst.Sim.P.dt_read_s, inst.LastVoltage);
        ts = ctx.clk();
    end
    tPrev = ts;
    V = ctx.Vnow;
    R = NaN;
    if V ~= 0 && isfinite(iA) && iA ~= 0; R = abs(V / iA); end
    st = char(string(info.status));
    ctx = local_row(ctx, 'bias', ctx.Vbias, ts - ctx.tStart, ts - ctx.tHold0, V, iA, NaN, R, ...
                    info.compliance_hit, st);
    n = n + 1;
    if n > numel(S.t)
        S.t(end + cap) = NaN;
        S.th(end + cap) = NaN;
        S.R(end + cap) = NaN;
        S.hit(end + cap) = false;
    end
    S.t(n) = ts - ctx.tStart;
    S.th(n) = ts - ctx.tHold0;
    S.R(n) = R;
    S.hit(n) = logical(info.compliance_hit);
    if strcmp(st, 'aborted')
        ctx = local_stop(ctx, 'aborted', sprintf('kit abort at %+.3f V: %s', V, inst.LastError));
        break;
    end
    if strcmp(st, 'dry_run')
        ctx = local_stop(ctx, 'dry_run', 'dry run: no instrument to sample');
        break;
    end
    if ~strcmp(st, 'ok')
        ctx = local_stop(ctx, 'safety', sprintf('instrument status %s at %+.3f V', st, V));
        break;
    end
    if info.compliance_hit; ctx.hits = ctx.hits + 1; else; ctx.hits = 0; end
    if ctx.hits >= p.stop_after_hits
        ctx = local_stop(ctx, 'safety', sprintf('%d consecutive compliance hits at %+.3f V (|I| = %.3g A)', ...
                         ctx.hits, V, abs(iA)));
        break;
    end
    if R < p.short_ohm; ctx.nShort = ctx.nShort + 1; else; ctx.nShort = 0; end
    if ctx.nShort >= p.short_points
        ctx = local_stop(ctx, 'safety', sprintf('short: R = %.3g Ohm < %g Ohm on %d samples at %+.3f V', ...
                         R, p.short_ohm, ctx.nShort, V));
        break;
    end
    if R <= p.open_ohm
        ctx.tOpen0 = NaN;
    else
        if isnan(ctx.tOpen0); ctx.tOpen0 = ts; end
        if ts - ctx.tOpen0 >= p.open_s
            ctx = local_stop(ctx, 'safety', sprintf('open: R > %.3g Ohm or no current for %.1f s at %+.3f V', ...
                             p.open_ohm, ts - ctx.tOpen0, V));
            break;
        end
    end
    if untilHit && info.compliance_hit; break; end
end
S.t = S.t(1:n);
S.th = S.th(1:n);
S.R = S.R(1:n);
S.hit = S.hit(1:n);
end

function local_wait(ctx, dt)
if dt <= 0; return; end
if ctx.inst.Simulate
    ctx.inst.Sim.advance(dt, ctx.inst.LastVoltage);
else
    pause(dt);
end
end

function ctx = local_set(ctx, V)
% SET_VOLTAGE; a refusal stops the run.
if ctx.stop; return; end
ok = set_voltage(ctx.inst, ctx.cfg, V);
if ~ok
    if ctx.inst.Aborted
        ctx = local_stop(ctx, 'aborted', sprintf('set_voltage %+.3f V refused: %s', V, ctx.inst.LastError));
    else
        ctx = local_stop(ctx, 'dry_run', sprintf('set_voltage %+.3f V not applied (dry run)', V));
    end
    return;
end
ctx.Vnow = V;
ctx.vmax = max(ctx.vmax, abs(V));
end

function ctx = local_start_hold(ctx, V)
ctx = local_set(ctx, V);
ctx.iHold = ctx.iHold + 1;
ctx.Vbias = V;
ctx.tHold0 = ctx.clk();
end

function [ctx, R, okR] = local_read(ctx)
% One read at cfg.read.voltage (MEASURE_CONDUCTANCE); R = NaN when it failed.
R = NaN;
okR = false;
inst = ctx.inst;
try
    [G, ri] = measure_conductance(inst, ctx.cfg);
catch ex
    if strcmp(ex.identifier, 'check_resistance_limit:SuspectedShort')
        ctx = local_stop(ctx, 'safety', ['read: ' ex.message]);
        return;
    end
    rethrow(ex);
end
st = char(string(ri.status));
ctx = local_row(ctx, 'read', ri.read_voltage_V, ctx.clk() - ctx.tStart, NaN, ri.read_voltage_V, ...
                ri.current_A, G, ri.resistance_Ohm, ri.compliance_hit, st);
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
log_message(ctx.run, lvl, 'pbit stop (%s): %s', kind, why);
end

function ctx = local_row(ctx, kind, bias, ts, th, vAp, iA, G, R, hit, st)
% One row of measurement_data.csv (the same fields every time).
if isnan(G) && isfinite(iA) && vAp ~= 0; G = iA / vAp; end
if isnan(R) && isfinite(G) && G ~= 0; R = abs(1 / G); end
ctx.nPts = ctx.nPts + 1;
row = struct('device_id', ctx.cfg.device.device_id, 'run_id', ctx.run.run_id, 'label', ctx.p.label, ...
    'phase_index', ctx.iPhase, 'phase_type', ctx.phaseType, 'sample_kind', kind, ...
    'round_index', ctx.iRound, 'hold_index', ctx.iHold, 'bias_V', bias, 'point_index', ctx.nPts, ...
    'timestamp_s', ts, 't_hold_s', th, 'applied_voltage_V', vAp, 'measured_current_A', iA, ...
    'conductance_S', G, 'resistance_Ohm', R, 'compliance_A', ctx.p.compliance_A, ...
    'compliance_hit', double(logical(hit)), 'instrument_status', st);
append_measurement_row(ctx.run.data_csv, row);
end

function ctx = local_decision(ctx, w0, w1, L, action, note)
% One row of pbit_decisions.csv.
row = struct('timestamp_s', ctx.clk() - ctx.tStart, 'phase_index', ctx.iPhase, ...
    'phase_type', ctx.phaseType, 'round_index', ctx.iRound, 'hold_index', ctx.iHold, ...
    'bias_V', ctx.Vbias, 'window_start_s', w0, 'window_end_s', w1, 'n_points', L.n, 'K', L.K, ...
    'R_low_Ohm', L.R_low_Ohm, 'R_high_Ohm', L.R_high_Ohm, 'sep_sigma', L.sep_sigma, ...
    'n_trans', L.n_trans, 'n_gradual', L.n_gradual, 'n_stepwise', L.n_stepwise, ...
    'n_modes', L.n_modes, 'p_hiR', L.p_hiR, ...
    'levels_source', L.levels_source, 'switching', double(L.switching), 'V50_V', ctx.V50, ...
    'w_V', ctx.w, 'action', action, 'note', note);
append_measurement_row(ctx.dec_csv, row);
end

function ctx = local_hold_row(ctx, iRound, iHold, V, dur, L, readR, outcome)
% One row of pbit_holds.csv, kept in ctx.holds too.
h = struct('phase_index', ctx.iPhase, 'phase_type', ctx.phaseType, 'round_index', iRound, ...
    'hold_index', iHold, 'bias_V', V, 'duration_s', dur, 'n_points', L.n, ...
    'R_low_Ohm', L.R_low_Ohm, 'R_high_Ohm', L.R_high_Ohm, 'levels_source', L.levels_source, ...
    'p_hiR', L.p_hiR, 'n_up', L.n_up, 'n_down', L.n_down, 'n_gradual', L.n_gradual, ...
    't_low_s', L.t_low_s, 't_high_s', L.t_high_s, 'rate_LH_raw_hz', L.rate_LH_raw_hz, ...
    'rate_HL_raw_hz', L.rate_HL_raw_hz, 'rate_LH_hz', L.rate_LH_hz, 'rate_HL_hz', L.rate_HL_hz, ...
    'dwell_low_mean_s', L.dwell_low_mean_s, 'dwell_high_mean_s', L.dwell_high_mean_s, ...
    'n_dwell_low', L.n_dwell_low, 'n_dwell_high', L.n_dwell_high, 'frac_out', L.frac_out, ...
    'frac_between', L.frac_between, 'n_stepwise', L.n_stepwise, 'n_modes', L.n_modes, ...
    'switching', double(L.switching), 'read_R_Ohm', readR, 'outcome', outcome);
append_measurement_row(ctx.hold_csv, h);
if isempty(ctx.holds); ctx.holds = h; else; ctx.holds(end + 1) = h; end
end

function s = local_summary(ctx, estS)
% Scalars and strings only (FINISH_MEASUREMENT writes them to run_summary.txt).
parts = arrayfun(@(q) sprintf('%s:%s', q.type, q.outcome), ctx.phases, 'UniformOutput', false);
s.phases = strjoin(parts, ' ');
s.V_found_V = ctx.V_found;
s.V50_V = ctx.V50;
s.w_V = ctx.w;
s.V_track_end_V = ctx.V_track;
s.n_points = ctx.nPts;
s.n_holds = numel(ctx.holds);
s.n_gibbs = ctx.nGibbs;
s.stop_kind = ctx.stopKind;
s.stop_reason = ctx.stopWhy;
s.vmax_V = ctx.vmax;
s.seed = ctx.seed;
s.R_read_first_Ohm = ctx.R_read_first;
s.R_read_final_Ohm = ctx.R_read;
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
s.sim_V50_end_V = NaN;
s.sim_Rb_end_Ohm = NaN;
s.sim_jumps = NaN;
if ctx.inst.Simulate && isa(ctx.inst.Sim, 'PbitSimDevice')
    s.sim_V50_end_V = ctx.inst.Sim.V50;
    s.sim_Rb_end_Ohm = ctx.inst.Sim.Rb;
    s.sim_jumps = ctx.inst.Sim.Jumps;
end
end

function local_plot(ctx)
% pbit_run.png: R at bias and reads (top), applied voltage (bottom).
try
    T = readtable(ctx.run.data_csv, 'VariableNamingRule', 'preserve', 'TextType', 'string');
    if height(T) == 0; return; end
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 700]);
    c = onCleanup(@() close(fig));
    tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
    ax1 = nexttile(tl);
    hold(ax1, 'on');
    b = T.sample_kind == "bias";
    rd = T.sample_kind == "read";
    R = T.resistance_Ohm;
    plot(ax1, T.timestamp_s(b), R(b), '.', 'MarkerSize', 4);
    plot(ax1, T.timestamp_s(rd), R(rd), 'ko', 'MarkerFaceColor', 'y');
    Rf = R(b & isfinite(R) & R > 0);
    if ~isempty(Rf) && max(Rf) / min(Rf) > 3; set(ax1, 'YScale', 'log'); end
    ylabel(ax1, 'R (Ohm)');
    grid(ax1, 'on');
    legend(ax1, {'at bias', 'read'}, 'Location', 'best', 'Interpreter', 'none');
    parts = arrayfun(@(q) sprintf('%s:%s', q.type, q.outcome), ctx.phases, 'UniformOutput', false);
    title(ax1, sprintf('%s  %s  %s', ctx.cfg.device.device_id, ctx.run.run_id, strjoin(parts, ' ')), ...
          'Interpreter', 'none');
    ax2 = nexttile(tl);
    stairs(ax2, T.timestamp_s, T.applied_voltage_V);
    xlabel(ax2, 't (s)');
    ylabel(ax2, 'V (V)');
    grid(ax2, 'on');
    linkaxes([ax1 ax2], 'x');
    exportgraphics(fig, fullfile(ctx.run.dir, 'pbit_run.png'), 'Resolution', 110);
catch ex
    warning('run_pbit_test:PlotFailed', 'Could not save the plot: %s', ex.message);
end
end
