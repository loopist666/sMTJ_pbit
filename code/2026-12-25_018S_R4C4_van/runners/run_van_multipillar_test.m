function out = run_van_multipillar_test(runMode, planOpts, simOpts)
%RUN_VAN_MULTIPILLAR_TEST  Multi-nanopillar parallel-conductance VAN test (018S R4C4).
%
%   out = RUN_VAN_MULTIPILLAR_TEST(runMode)
%   out = RUN_VAN_MULTIPILLAR_TEST(runMode, planOpts, simOpts)
%
%   Designed around the BTO-NiFe VAN multi-nanopillar microstructure
%   (SI HAADF 340 kx combine.tif), modeling G(t) = G_bg + sum s_m(t)*g_m
%   across short bias windows without requiring long stationary RTN dwells:
%       1. Phase 1 (init_audit): +-0.05..+-0.20 V mini-IV + -0.10 V ref; if
%          trapped in HRS (> 500 kOhm), 15 s HRS hold + positive-only < 2 V
%          wakeup with 3-point <=50 kOhm / compliance early-exit protection.
%       2. Phase 2 (mp_bias_map): short 20 s negative ladder (-0.25..-0.95 V)
%          + 15 s gentle positive re-bridging ladder (+0.20..+0.65 V) to map
%          K = 2..8 states & conductance quanta under relaxed 80 mA dc limit.
%       3. Phase 3 (mp_enrich): selects top-3 richest multi-state biases and
%          runs 2 x 25 s randomized short epochs per bias to sample transition
%          matrices without requiring long-window stationarity.
%       4. Phase 4 (state_audit): final +-0.20 V mini-IV + 10 s -0.10 V hold.
%
%   Uses pure base MATLAB, relaxed 'dc' compliance, non-aborting high-current
%   wait & 0 V cooldown return, and hardware safety aborts (< 8 Ohm, etc.).

narginchk(1, 3);
if nargin < 2 || isempty(planOpts); planOpts = struct(); end
if nargin < 3 || isempty(simOpts);  simOpts  = struct(); end

runMode = validatestring(runMode, {'sim', 'real'});
isSim   = strcmp(runMode, 'sim');
assert(isstruct(planOpts) && isscalar(planOpts), 'run_van_multipillar_test:BadPlanOpts', ...
    'planOpts must be a scalar struct.');
assert(isstruct(simOpts) && isscalar(simOpts) && (isSim || isempty(fieldnames(simOpts))), ...
    'run_van_multipillar_test:BadSimOpts', 'simOpts is for the simulator only.');

plan = local_default_plan(planOpts);
if ~isSim && plan.quick
    error('run_van_multipillar_test:QuickReal', ...
        'quick mode is for simulator rehearsals only and cannot run on the 4200A.');
end

dev = device_018S_R4C4_smtj();
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && ...
               isequal(dev.safety.limits_confirmed, true))
    error('run_van_multipillar_test:GatesClosed', ...
        ['Confirmation gates of device_018S_R4C4_smtj are closed. A real run ' ...
         'requires explicit approval of the specification table before setting ' ...
         'compliance_confirmed and limits_confirmed to true.']);
end

cfg = local_build_cfg(dev, plan, isSim);
[run, inst, guard, owns] = begin_measurement(cfg, 'van_multipillar', []); %#ok<ASGLU>
if isSim
    inst.Sim = VanMultiPillarSim(simOpts);
end

ctx = local_init_ctx(run, cfg, plan, inst);
local_log_event(ctx, 'INIT', 'run started mode=%s ceiling=%.2f V hold_comp=%.3g A high_i=%.3g A', ...
    runMode, plan.ceiling_V, plan.max_hold_comp_A, plan.high_current_A);

status   = 'completed';
reason   = '';
candList = struct([]);

try
    % ====================================================================
    % Phase 1: Initial State Audit & Non-Destructive HRS Recovery
    % ====================================================================
    ctx = local_set_phase(ctx, 1, 'init_audit');
    ctx = local_mini_iv(ctx, 'init_iv', [-0.05 0.05 -0.10 0.10 -0.20 0.20], 5, plan.read_comp_A);
    if ~ctx.stop
        [ctx, rInit] = local_ref_read(ctx, 'ref_init', 2.0);
        ctx = local_log_event(ctx, 'AUDIT_INIT', sprintf('R(-0.10 V) = %.4g Ohm [%s]', ...
            rInit, local_classify_regime(rInit)));
        if isfinite(rInit) && rInit > plan.hrs_stuck_ohm
            [ctx, rInit, woke] = local_handle_hrs_sticking(ctx, plan.hrs_hold_s, 'init_hrs');
            if ~woke
                local_log_event(ctx, 'HRS_PERSISTENT', sprintf('Remained in HRS (R = %.4g Ohm) after wakeup', rInit));
            end
        end
    else
        rInit = NaN;
    end

    % ====================================================================
    % Phase 2: Short-Window Multi-Pillar Conductance Mapping
    % ====================================================================
    if ~ctx.stop && isfinite(rInit) && rInit <= plan.hrs_stuck_ohm
        ctx = local_set_phase(ctx, 2, 'mp_bias_map');
        rCur = rInit;

        negLadder = plan.neg_ladder;
        if ~isempty(negLadder)
            local_log_event(ctx, 'MP_NEG_MAP', sprintf('Starting R=%.4g Ohm -> neg map %s V (%.1f s/step)', ...
                rCur, mat2str(negLadder, 2), plan.neg_hold_s));
        end
        for idx = 1:numel(negLadder)
            if ctx.stop || ctx.clk() - ctx.t0 > 0.70 * plan.budget_s; break; end
            vT = negLadder(idx);
            if abs(vT) > plan.ceiling_V; continue; end
            lbl = sprintf('mpn_%02d_%s', idx, local_vt(vT));
            [ctx, candList, rCur, holdInfo, hrsBlocked] = local_run_mp_step(ctx, lbl, vT, plan.neg_hold_s, rCur, candList);
            if ctx.stop || hrsBlocked; break; end
            if holdInfo.high_i_persisted && isfinite(holdInfo.r_ret) && holdInfo.r_ret < 40
                local_log_event(ctx, 'MP_NEG_SKIP_HIGH_I', sprintf('Skipping deeper neg steps after persisted high I (R_ret=%.3g Ohm)', holdInfo.r_ret));
                break;
            end
        end

        posLadder = plan.pos_ladder;
        if ~isempty(posLadder) && ~ctx.stop && (ctx.clk() - ctx.t0 <= 0.72 * plan.budget_s)
            local_log_event(ctx, 'MP_POS_MAP', sprintf('Starting R=%.4g Ohm -> pos map %s V (%.1f s/step)', ...
                rCur, mat2str(posLadder, 2), plan.pos_hold_s));
            for idx = 1:numel(posLadder)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.72 * plan.budget_s; break; end
                vT = posLadder(idx);
                if abs(vT) > plan.ceiling_V; continue; end
                lbl = sprintf('mpp_%02d_%s', idx, local_vt(vT));
                [ctx, candList, rCur, holdInfo, hrsBlocked] = local_run_mp_step(ctx, lbl, vT, plan.pos_hold_s, rCur, candList);
                if ctx.stop || hrsBlocked; break; end
                if holdInfo.high_i_persisted && isfinite(holdInfo.r_ret) && holdInfo.r_ret < 40
                    local_log_event(ctx, 'MP_POS_SKIP_HIGH_I', sprintf('Skipping higher +V steps after persisted high I (R_ret=%.3g Ohm)', holdInfo.r_ret));
                    break;
                end
            end
        end
    end

    % ====================================================================
    % Phase 3: Short Multi-Epoch Enrichment on Top-3 Multi-State Biases
    % ====================================================================
    if ~ctx.stop && ~isempty(candList) && (ctx.clk() - ctx.t0 < 0.85 * plan.budget_s)
        ctx = local_set_phase(ctx, 3, 'mp_enrich');
        [ctx, rNow] = local_ref_read(ctx, 'ref_pre_p3', 2.0);
        if ~ctx.stop && isfinite(rNow) && rNow <= plan.hrs_stuck_ohm
            [~, sOrd] = sort([candList.score], 'descend');
            topV = [];
            for j = 1:numel(sOrd)
                vc = candList(sOrd(j)).V;
                if ~any(abs(topV - vc) < 1e-4)
                    topV(end + 1) = vc; %#ok<AGROW>
                end
                if numel(topV) >= plan.top_k_biases; break; end
            end
            schedV = repmat(topV, 1, plan.enrich_repeats);
            schedV = schedV(randperm(ctx.rs, numel(schedV)));
            local_log_event(ctx, 'MP_ENRICH_PLAN', sprintf('Top biases %s V x %d -> order %s V (%.1f s/hold)', ...
                mat2str(topV, 3), plan.enrich_repeats, mat2str(schedV, 3), plan.enrich_hold_s));

            for idx = 1:numel(schedV)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.93 * plan.budget_s; break; end
                vH = schedV(idx);
                lbl = sprintf('mpe_%02d_%s', idx, local_vt(vH));
                [ctx, rvE, ~] = local_hold_segment(ctx, lbl, vH, plan.enrich_hold_s, plan.max_hold_comp_A);
                if ctx.stop; break; end
                if numel(rvE) >= 12
                    det = local_mp_quick_score(1 ./ max(rvE, 1e-6), 0.015);
                    local_log_event(ctx, 'MP_ENRICH_METRIC', sprintf('%s (%+.3f V): G_med=%.3g S, K=%d, plat=%d, trans=%d, H=%.2f bits', ...
                        lbl, vH, median(1 ./ max(rvE, 1e-6)), det.K, det.n_plat, det.n_trans, det.entropy));
                end
                ctx = local_rest_0v(ctx, 1.5, lbl);
                if ctx.stop; break; end
                [ctx, rAfter] = local_ref_read(ctx, ['ref_' lbl], 2.0);
                if ctx.stop; break; end
                if isfinite(rAfter) && rAfter > plan.hrs_stuck_ohm && ctx.n_recoveries < plan.max_recoveries
                    [ctx, rRec, woke] = local_handle_hrs_sticking(ctx, min(10, plan.hrs_hold_s), sprintf('p3_retrap_%02d', idx));
                    if ~woke && isfinite(rRec) && rRec > plan.hrs_stuck_ohm
                        break;
                    end
                end
            end
        end
    end

    % ====================================================================
    % Phase 4: Final Non-Disturbing State Audit
    % ====================================================================
    if ~ctx.stop && (ctx.clk() - ctx.t0 < 0.96 * plan.budget_s)
        ctx = local_set_phase(ctx, 4, 'state_audit');
        ctx = local_mini_iv(ctx, 'final_iv', [-0.05 0.05 -0.10 0.10 -0.20 0.20], 6, plan.read_comp_A);
        if ~ctx.stop
            [ctx, ~, ~] = local_hold_segment(ctx, 'final_retention', -0.10, plan.audit_hold_s, plan.read_comp_A);
            ctx = local_rest_0v(ctx, 1.5, 'final');
        end
    end

catch err
    status = 'failed';
    reason = sprintf('%s: %s', err.identifier, err.message);
    emergency_shutdown(inst, reason);
end

if ~ctx.stop && ~inst.Aborted
    local_zero(ctx);
end

if ctx.stop
    status = 'aborted';
    reason = ctx.stopWhy;
elseif inst.Aborted
    status = 'aborted';
    reason = inst.LastError;
end

summary = struct( ...
    'n_readings',       ctx.nS, ...
    'n_segments',       ctx.segIdx, ...
    'n_recoveries',     ctx.n_recoveries, ...
    'n_woken',          ctx.n_woken, ...
    'n_high_i_events',  ctx.n_high_i_events, ...
    'n_high_i_relaxed', ctx.n_high_i_relaxed, ...
    'max_abs_V',        ctx.vmax, ...
    'elapsed_s',        ctx.clk() - ctx.t0, ...
    'stop_kind',        ctx.stopKind, ...
    'stop_reason',      reason);

res = struct('test', 'van_multipillar', 'summary', summary);
finish_measurement(run, cfg, inst, res, status, reason);
if owns && isvalid(inst) && inst.Connected
    disconnect_instruments(inst);
end

out = struct( ...
    'status',     status, ...
    'reason',     reason, ...
    'run_dir',    run.dir, ...
    'summary',    summary, ...
    'candidates', candList, ...
    'sim_dir',    cfg.sim_dir);
end

% ========================================================================
function p = local_default_plan(opts)
p = struct( ...
    'ceiling_V',       1.98, ...
    'wake_comp_A',     0.060, ...
    'max_hold_comp_A', 0.080, ...
    'read_comp_A',     0.025, ...
    'high_current_A',  0.050, ...
    'high_i_wait_s',   15, ...
    'high_i_cool_s',   5, ...
    'hard_low_r_ohm',  12, ...
    'max_low_r_trips', 3, ...
    'hrs_stuck_ohm',   500e3, ...
    'wake_target_ohm', 50e3, ...
    'hrs_hold_s',      15, ...
    'neg_ladder',      [-0.25 -0.35 -0.45 -0.55 -0.65 -0.75 -0.85 -0.95], ...
    'pos_ladder',      [0.20 0.35 0.50 0.65], ...
    'neg_hold_s',      20, ...
    'pos_hold_s',      15, ...
    'top_k_biases',    3, ...
    'enrich_repeats',  2, ...
    'enrich_hold_s',   25, ...
    'audit_hold_s',    10, ...
    'wake_schedule',   [ ...
         1.40,  2.0; ...
         1.65,  3.0; ...
         1.80,  5.0; ...
         1.85,  8.0; ...
         1.90, 10.0; ...
         1.95, 12.0; ...
        -1.50,  2.0; ...
         1.95, 12.0 ], ...
    'wake_early_exit', true, ...
    'max_recoveries',  3, ...
    'short_ohm',       8.0, ...
    'short_n',         5, ...
    'zero_A',          2e-3, ...
    'zero_n',          3, ...
    'budget_s',        1800, ...
    'seed',            20261225, ...
    'quick',           false);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(p, f{k}), 'run_van_multipillar_test:UnknownOpt', 'Unknown planOpts field "%s".', f{k});
    p.(f{k}) = opts.(f{k});
end
p.quick           = logical(p.quick);
p.wake_early_exit = logical(p.wake_early_exit);
assert(p.ceiling_V > 0 && p.ceiling_V < 2.0, 'run_van_multipillar_test:BadCeiling', ...
    'plan.ceiling_V must be strictly below 2.0 V.');
assert(p.wake_comp_A > 0 && p.wake_comp_A <= 0.090, 'run_van_multipillar_test:BadWakeComp', ...
    'wake_comp_A must be <= 90 mA.');
assert(p.max_hold_comp_A > 0 && p.max_hold_comp_A <= 0.100, 'run_van_multipillar_test:BadHoldComp', ...
    'max_hold_comp_A must be <= 100 mA.');
assert(p.read_comp_A > 0 && p.read_comp_A <= 0.050, 'run_van_multipillar_test:BadReadComp', ...
    'read_comp_A must be in (0, 0.050] A.');
assert(p.high_current_A > 0 && p.high_current_A <= p.max_hold_comp_A, 'run_van_multipillar_test:BadHighI', ...
    'high_current_A must be in (0, max_hold_comp_A].');
if p.quick
    p.hrs_hold_s     = min(p.hrs_hold_s, 3);
    p.neg_hold_s     = min(p.neg_hold_s, 4);
    p.pos_hold_s     = min(p.pos_hold_s, 3);
    p.enrich_hold_s  = min(p.enrich_hold_s, 4);
    p.audit_hold_s   = min(p.audit_hold_s, 3);
    p.high_i_wait_s  = min(p.high_i_wait_s, 2.0);
    p.high_i_cool_s  = min(p.high_i_cool_s, 1.0);
    if ~isempty(p.wake_schedule)
        p.wake_schedule(:, 2) = min(p.wake_schedule(:, 2), 0.7);
    end
end
end

function cfg = local_build_cfg(dev, plan, isSim)
cfg = dev;
cfg.safety.max_abs_voltage     = min(dev.safety.max_abs_voltage, plan.ceiling_V);
cfg.safety.max_resistance      = 1e12;
cfg.safety.max_compliance_hits = 5;
cfg.safety.max_test_duration   = max(dev.safety.max_test_duration, plan.budget_s + 300);
cfg.mode.require_user_confirmation = false;
cfg.sim_dir = '';
if isSim
    cfg.mode.simulate_instrument = true;
    cfg.mode.dry_run             = true;
    simDir = tempname;
    cfg.sim_dir       = simDir;
    cfg.data_root     = simDir;
    cfg.raw_root      = fullfile(simDir, 'raw');
    cfg.metadata_root = fullfile(simDir, 'metadata');
    cfg.log_root      = fullfile(simDir, 'logs');
    cfg.safety.compliance_confirmed = true;
    cfg.safety.limits_confirmed     = true;
else
    cfg.mode.simulate_instrument = false;
    cfg.mode.dry_run             = false;
end
end

function ctx = local_init_ctx(run, cfg, plan, inst)
ctx = struct();
ctx.run   = run;
ctx.cfg   = cfg;
ctx.cfgSeg = cfg;
ctx.plan  = plan;
ctx.inst  = inst;
if inst.Simulate
    ctx.clk = @() inst.Sim.now_s();
else
    tRef = tic;
    ctx.clk = @() toc(tRef);
end
ctx.t0               = ctx.clk();
ctx.phase_id         = 0;
ctx.phase_name       = 'init';
ctx.segIdx           = 0;
ctx.segLabel         = 'init';
ctx.nS               = 0;
ctx.vmax             = 0;
ctx.Vnow             = 0;
ctx.comp             = plan.read_comp_A;
ctx.stop             = false;
ctx.stopKind         = '';
ctx.stopWhy          = '';
ctx.nShort           = 0;
ctx.nZero            = 0;
ctx.nBad             = 0;
ctx.nLowRCooldowns   = 0;
ctx.n_recoveries     = 0;
ctx.n_woken          = 0;
ctx.n_high_i_events  = 0;
ctx.n_high_i_relaxed = 0;
ctx.rs               = RandStream('mt19937ar', 'Seed', plan.seed);
ctx.events_csv       = fullfile(run.dir, 'van_events.csv');
end

function ctx = local_set_phase(ctx, pid, pname)
ctx.phase_id   = pid;
ctx.phase_name = pname;
end

function ctx = local_log_event(ctx, kind, msg, varargin)
if ~isempty(varargin)
    msg = sprintf(msg, varargin{:});
end
row = struct( ...
    't_s',        ctx.clk() - ctx.t0, ...
    'phase_id',   ctx.phase_id, ...
    'phase_name', ctx.phase_name, ...
    'event_kind', kind, ...
    'detail',     char(string(msg)));
append_measurement_row(ctx.events_csv, row);
fprintf('MP [%s] t=%.1fs: %s\n', kind, row.t_s, row.detail);
end

function [ctx, candList, rNext, holdInfo, hrsBlocked] = local_run_mp_step(ctx, lbl, vTarget, holdS, rEntry, candList)
hrsBlocked = false;
rNext = rEntry;
[ctx, rvHold, holdInfo] = local_hold_segment(ctx, lbl, vTarget, holdS, ctx.plan.max_hold_comp_A);
if ctx.stop; return; end

if numel(rvHold) >= 12
    gv  = 1 ./ max(rvHold, 1e-6);
    det = local_mp_quick_score(gv, 0.015);
    cRow = struct( ...
        'V',       vTarget, ...
        'K',       det.K, ...
        'n_plat',  det.n_plat, ...
        'n_trans', det.n_trans, ...
        'entropy', det.entropy, ...
        'g_med_S', median(gv), ...
        'r_entry', rEntry, ...
        'score',   det.score);
    if isempty(candList); candList = cRow; else; candList(end + 1) = cRow; end
    local_log_event(ctx, 'MP_HOLD_METRIC', sprintf('%s (%+.3f V): G_med=%.3g S (R=%.4g Ohm), K=%d, plat=%d, trans=%d, H=%.2f bits', ...
        lbl, vTarget, median(gv), median(rvHold), det.K, det.n_plat, det.n_trans, det.entropy));
end

ctx = local_rest_0v(ctx, 1.5, lbl);
if ctx.stop; return; end

[ctx, rAfter] = local_ref_read(ctx, ['ref_' lbl], 2.0);
rNext = rAfter;
if ctx.stop; return; end

if isfinite(rAfter) && rAfter > ctx.plan.hrs_stuck_ohm
    if ctx.n_recoveries < ctx.plan.max_recoveries
        [ctx, rRec, woke] = local_handle_hrs_sticking(ctx, min(10, ctx.plan.hrs_hold_s), ['retrap_' lbl]);
        rNext = rRec;
        if ~woke && isfinite(rRec) && rRec > ctx.plan.hrs_stuck_ohm
            local_log_event(ctx, 'MP_STUCK', 'Device re-trapped in HRS after max wakeup attempt');
            hrsBlocked = true;
        end
    else
        local_log_event(ctx, 'MP_MAX_REC', 'Reached max_recoveries during Phase 2');
        hrsBlocked = true;
    end
end
end

function [ctx, rPost, woke] = local_handle_hrs_sticking(ctx, holdS, tagPrefix)
woke = false;
ctx.n_recoveries = ctx.n_recoveries + 1;

prevP = ctx.phase_name;
ctx = local_set_phase(ctx, ctx.phase_id, 'hrs_hold');
[ctx, rvHrs, ~] = local_hold_segment(ctx, [tagPrefix '_hold'], -0.10, holdS, 0.010);
rHoldMed = median(rvHrs, 'omitnan');
ctx = local_log_event(ctx, 'HRS_HOLD', sprintf('%s_hold (-0.10 V, %.1f s): R_med = %.4g Ohm', ...
    tagPrefix, holdS, rHoldMed));
if ctx.stop || (isfinite(rHoldMed) && rHoldMed <= ctx.plan.hrs_stuck_ohm)
    rPost = rHoldMed;
    woke = isfinite(rPost) && rPost <= ctx.plan.hrs_stuck_ohm;
    ctx = local_set_phase(ctx, ctx.phase_id, prevP);
    return;
end

ctx = local_set_phase(ctx, ctx.phase_id, 'hrs_wakeup');
rBaseline = rHoldMed;
rPost = rHoldMed;
sched = double(ctx.plan.wake_schedule);
for k = 1:size(sched, 1)
    if ctx.stop; break; end
    vp = sched(k, 1);
    pd = sched(k, 2);
    if abs(vp) > ctx.plan.ceiling_V; continue; end
    lbl = sprintf('%s_wk%02d_%s', tagPrefix, k, local_vt(vp));
    [ctx, rPulse] = local_wakeup_pulse(ctx, lbl, vp, pd);
    if ctx.stop; break; end
    ctx = local_rest_0v(ctx, 1.0, lbl);
    if ctx.stop; break; end
    [ctx, rCheck] = local_ref_read(ctx, ['chk_' lbl], 2.0);
    rPost = rCheck;
    ctx = local_log_event(ctx, 'WAKE_PULSE', sprintf('%+.2f V (%.2f s) -> R_pulse=%.4g Ohm, R(-0.10V)=%.4g Ohm', ...
        vp, pd, rPulse, rCheck));
    escaped = isfinite(rCheck) && (rCheck <= ctx.plan.wake_target_ohm || ...
        (rCheck < 0.1 * rBaseline && rCheck < ctx.plan.hrs_stuck_ohm));
    if escaped
        woke = true;
        ctx.n_woken = ctx.n_woken + 1;
        ctx = local_log_event(ctx, 'WAKE_SUCCESS', sprintf('Escaped HRS at %+.2f V (%.2f s) -> R(-0.10V)=%.4g Ohm [%s]', ...
            vp, pd, rCheck, local_classify_regime(rCheck)));
        ctx = local_set_phase(ctx, ctx.phase_id, prevP);
        return;
    end
end
ctx = local_set_phase(ctx, ctx.phase_id, prevP);
end

function [ctx, rMed] = local_wakeup_pulse(ctx, label, Vp, durS)
cWake = ctx.cfg;
cWake.dc.compliance = ctx.plan.wake_comp_A;
configure_instruments(ctx.inst, cWake, 'dc');
ctx.cfgSeg = cWake;
ctx.comp   = ctx.plan.wake_comp_A;

ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = ['ramp_' label];
ctx = local_ramp_to(ctx, Vp, 0.20, 'ramp');
rMed = NaN;
if ctx.stop; return; end

ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = label;
tStart = ctx.clk();
rv = [];
nLow = 0;
while ~ctx.stop && (ctx.clk() - tStart < durS)
    [ctx, smp] = local_sample(ctx);
    if isfinite(smp.R); rv(end + 1) = abs(smp.R); end %#ok<AGROW>
    if ctx.stop; break; end
    if ctx.plan.wake_early_exit && (smp.hit || (isfinite(smp.R) && abs(smp.R) <= ctx.plan.wake_target_ohm))
        nLow = nLow + 1;
        if nLow >= 3
            ctx = local_log_event(ctx, 'WAKE_EARLY_EXIT', sprintf('%s (%+.2f V): early exit at t=%.2f s (R=%.4g Ohm, |I|=%.4g A, hit=%d)', ...
                label, Vp, ctx.clk() - tStart, abs(smp.R), abs(smp.I), double(smp.hit)));
            break;
        end
    else
        nLow = 0;
    end
    local_wait(ctx, 0.08);
end
if ~isempty(rv); rMed = median(rv); end
ctx = local_zero(ctx);
end

function ctx = local_mini_iv(ctx, label, biasesV, nPer, compA)
ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = label;
cRd = ctx.cfg;
cRd.read.compliance = compA;
configure_instruments(ctx.inst, cRd, 'read');
ctx.cfgSeg = cRd;
ctx.comp   = compA;

for v = biasesV
    if ctx.stop; break; end
    ctx = local_set(ctx, v);
    if ctx.stop; break; end
    for j = 1:nPer
        if ctx.stop; break; end
        [ctx, ~] = local_sample(ctx);
    end
end
ctx = local_zero(ctx);
end

function [ctx, rMed] = local_ref_read(ctx, label, durS)
ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = label;
cRd = ctx.cfg;
cRd.read.compliance = ctx.plan.read_comp_A;
configure_instruments(ctx.inst, cRd, 'read');
ctx.cfgSeg = cRd;
ctx.comp   = ctx.plan.read_comp_A;

ctx = local_set(ctx, -0.10);
rv = [];
tStart = ctx.clk();
while ~ctx.stop && (ctx.clk() - tStart < durS)
    [ctx, smp] = local_sample(ctx);
    if isfinite(smp.R); rv(end + 1) = abs(smp.R); end %#ok<AGROW>
end
ctx = local_zero(ctx);
if isempty(rv); rMed = NaN; else; rMed = median(rv); end
end

function [ctx, rv, holdInfo] = local_hold_segment(ctx, label, Vtarget, durS, compA)
holdInfo = struct('high_i_entered', false, 'high_i_persisted', false, 'r_ret', NaN);
cH = ctx.cfg;
cH.dc.compliance = compA;
configure_instruments(ctx.inst, cH, 'dc');
ctx.cfgSeg = cH;
ctx.comp   = compA;

rv = [];
ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = ['ramp_' label];
ctx = local_ramp_to(ctx, Vtarget, 0.10, 'ramp');
if ctx.stop; return; end

ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = label;
tStart      = ctx.clk();
inHighI     = false;
tHighIStart = 0;
nRelaxOk    = 0;

while ~ctx.stop && ((ctx.clk() - tStart < durS) || ...
        (inHighI && (ctx.clk() - tHighIStart < ctx.plan.high_i_wait_s) && ...
         (ctx.clk() - tStart < durS + ctx.plan.high_i_wait_s)))
    [ctx, smp] = local_sample(ctx);
    if isfinite(smp.R); rv(end + 1) = abs(smp.R); end %#ok<AGROW>
    if ctx.stop; break; end

    if smp.hit || abs(smp.I) >= ctx.plan.high_current_A
        nRelaxOk = 0;
        if ~inHighI
            inHighI = true;
            holdInfo.high_i_entered = true;
            ctx.n_high_i_events = ctx.n_high_i_events + 1;
            tHighIStart = ctx.clk();
            ctx = local_log_event(ctx, 'HIGH_CURRENT_ENTER', ...
                sprintf('%s (%+.3f V): |I|=%.4g A, R=%.4g Ohm, hit=%d -> waiting <= %.1f s', ...
                label, Vtarget, abs(smp.I), abs(smp.R), double(smp.hit), ctx.plan.high_i_wait_s));
        end
        if (ctx.clk() - tHighIStart) >= ctx.plan.high_i_wait_s
            holdInfo.high_i_persisted = true;
            ctx = local_log_event(ctx, 'HIGH_CURRENT_COOLDOWN', ...
                sprintf('%s (%+.3f V): persisted %.1f s -> 0 V cooldown %.1f s', ...
                label, Vtarget, ctx.clk() - tHighIStart, ctx.plan.high_i_cool_s));
            break;
        end
    elseif inHighI
        if ~smp.hit && abs(smp.I) < 0.85 * ctx.plan.high_current_A
            nRelaxOk = nRelaxOk + 1;
            if nRelaxOk >= 3
                inHighI = false;
                ctx.n_high_i_relaxed = ctx.n_high_i_relaxed + 1;
                ctx = local_log_event(ctx, 'HIGH_CURRENT_RELAXED', ...
                    sprintf('%s (%+.3f V): relaxed under bias (|I|=%.4g A, R=%.4g Ohm)', ...
                    label, Vtarget, abs(smp.I), abs(smp.R)));
            end
        end
    end
end
ctx = local_zero(ctx);

if holdInfo.high_i_persisted && ~ctx.stop
    ctx = local_rest_0v(ctx, ctx.plan.high_i_cool_s, ['cool_' label]);
    if ctx.stop; return; end
    [ctx, rRet] = local_ref_read(ctx, ['ret_' label], 2.0);
    holdInfo.r_ret = rRet;
    ctx = local_log_event(ctx, 'HIGH_CURRENT_RETURN', ...
        sprintf('%s cooldown R(-0.10 V) = %.4g Ohm [%s]', label, rRet, local_classify_regime(rRet)));
    if isfinite(rRet) && rRet < ctx.plan.hard_low_r_ohm
        ctx.nLowRCooldowns = ctx.nLowRCooldowns + 1;
        if ctx.nLowRCooldowns >= ctx.plan.max_low_r_trips
            ctx.stop     = true;
            ctx.stopKind = 'unexpected';
            ctx.stopWhy  = sprintf('unexpected repeated < %g Ohm low-R state after high-current cooldown (%d trips, R=%.3g Ohm)', ...
                ctx.plan.hard_low_r_ohm, ctx.nLowRCooldowns, rRet);
        end
    else
        ctx.nLowRCooldowns = 0;
    end
end
end

function ctx = local_rest_0v(ctx, durS, prefix)
ctx.segIdx = ctx.segIdx + 1;
ctx.segLabel = ['rest_' prefix];
ctx = local_zero(ctx);
tEnd = ctx.clk() + durS;
while ~ctx.stop && ctx.clk() < tEnd
    tn = ctx.clk();
    [ctx, ~] = local_sample(ctx);
    local_wait(ctx, min(0.5 - (ctx.clk() - tn), tEnd - ctx.clk()));
end
end

function ctx = local_ramp_to(ctx, Vt, stepV, ~)
V0 = ctx.Vnow;
n = max(1, ceil(abs(Vt - V0) / stepV - 1e-9));
for j = 1:n
    if ctx.stop; return; end
    v = V0 + (Vt - V0) * j / n;
    if j == n; v = Vt; end
    ctx = local_set(ctx, v);
    if ctx.stop; return; end
    [ctx, ~] = local_sample(ctx);
end
end

function ctx = local_set(ctx, V)
if ctx.stop; return; end
ok = set_voltage(ctx.inst, ctx.cfgSeg, V);
if ~ok
    ctx.stop = true;
    ctx.stopKind = 'aborted';
    ctx.stopWhy  = sprintf('set_voltage(%+.3f V) refused: %s', V, ctx.inst.LastError);
    return;
end
ctx.Vnow = V;
ctx.vmax = max(ctx.vmax, abs(V));
end

function ctx = local_zero(ctx)
if ctx.inst.Aborted
    ctx.Vnow = 0;
    return;
end
if ctx.Vnow ~= 0 || ctx.inst.LastVoltage ~= 0
    ok = set_voltage(ctx.inst, ctx.cfgSeg, 0);
    if ok
        ctx.Vnow = 0;
    else
        ctx.stop = true;
        ctx.stopKind = 'aborted';
        ctx.stopWhy  = sprintf('set_voltage(0 V) refused: %s', ctx.inst.LastError);
    end
end
end

function [ctx, smp] = local_sample(ctx)
t0m = ctx.clk();
[iA, info] = measure_current(ctx.inst, ctx.cfgSeg, 1);
ts = ctx.clk();
if ctx.inst.Simulate && ts <= t0m
    ctx.inst.Sim.advance(ctx.inst.Sim.P.dt_read_s, ctx.Vnow);
    ts = ctx.clk();
end
V = ctx.Vnow;
st = char(string(info.status));
hit = logical(info.compliance_hit);
R = NaN;
if abs(V) >= 0.005 && isfinite(iA)
    if iA ~= 0; R = V / iA; else; R = Inf; end
end
reg = local_classify_regime(abs(R));

ctx.nS = ctx.nS + 1;
row = struct( ...
    'sample_index',   ctx.nS, ...
    't_s',            ts - ctx.t0, ...
    'phase_id',       ctx.phase_id, ...
    'phase_name',     ctx.phase_name, ...
    'seg_index',      ctx.segIdx, ...
    'seg_label',      ctx.segLabel, ...
    'state_regime',   reg, ...
    'V_set_V',        V, ...
    'I_A',            iA, ...
    'R_ohm',          R, ...
    'compliance_A',   ctx.comp, ...
    'compliance_hit', double(hit), ...
    'status',         st);
append_measurement_row(ctx.run.data_csv, row);
smp = struct('t', ts - ctx.t0, 'I', iA, 'V', V, 'R', R, 'hit', hit, 'ok', strcmp(st, 'ok'));

if strcmp(st, 'aborted') || ctx.inst.Aborted
    ctx.stop = true;
    ctx.stopKind = 'aborted';
    ctx.stopWhy  = sprintf('kit abort at %+.3f V: %s', V, ctx.inst.LastError);
    return;
end
if ~strcmp(st, 'ok') || ~isfinite(iA)
    ctx.nBad = ctx.nBad + 1;
    if ctx.nBad >= 3
        ctx.stop = true;
        ctx.stopKind = 'safety';
        ctx.stopWhy  = sprintf('3 bad instrument readings in a row (%s)', st);
    end
    return;
end
ctx.nBad = 0;

if V == 0 && abs(iA) > ctx.plan.zero_A
    ctx.nZero = ctx.nZero + 1;
    if ctx.nZero >= ctx.plan.zero_n
        ctx.stop = true;
        ctx.stopKind = 'safety';
        ctx.stopWhy  = sprintf('0 V rest current |I|=%.4g A exceeded limit', abs(iA));
        return;
    end
else
    ctx.nZero = 0;
end

if abs(V) >= 0.05 && isfinite(R) && abs(R) < ctx.plan.short_ohm
    ctx.nShort = ctx.nShort + 1;
    if ctx.nShort >= ctx.plan.short_n
        ctx.stop = true;
        ctx.stopKind = 'safety';
        ctx.stopWhy  = sprintf('hard short: |R|=%.3g Ohm < %g Ohm on %d readings', ...
            abs(R), ctx.plan.short_ohm, ctx.nShort);
        return;
    end
else
    ctx.nShort = 0;
end

if (ts - ctx.t0) > ctx.plan.budget_s
    ctx.stop = true;
    ctx.stopKind = 'budget';
    ctx.stopWhy  = sprintf('time budget %.0f s reached', ctx.plan.budget_s);
end
end

function local_wait(ctx, dt)
if dt <= 0; return; end
if ctx.inst.Simulate
    ctx.inst.Sim.advance(dt, ctx.Vnow);
else
    pause(dt);
end
end

function reg = local_classify_regime(R)
if ~isfinite(R)
    reg = 'Unknown';
elseif R < 100
    reg = 'Metallic_LR';
elseif R <= 50e3
    reg = 'Intermediate_Nanogap';
elseif R <= 5e6
    reg = 'Tunneling_HR';
else
    reg = 'Deep_Trapped_HRS';
end
end

function det = local_mp_quick_score(gv, minRelSep)
n = numel(gv);
useLin = (max(gv) / max(min(gv), 1e-12) <= 4.0);
if useLin
    yScale = max(median(gv), 1e-12);
    y = gv(:) / yScale;
else
    y = log10(max(gv(:), 1e-12));
end
sigY = max(1.4826 * median(abs(diff(y))) / sqrt(2), 1e-6);

S1 = [0; cumsum(y)];
S2 = [0; cumsum(y.^2)];
pen = 3.5 * (sigY^2) * log(max(n, 4));
segs = [1, n];
cps  = [];
while size(segs, 1) < 60
    bestGain = -Inf; bestRow = 0; bestSp = 0;
    for r = 1:size(segs, 1)
        a = segs(r, 1); b = segs(r, 2);
        if (b - a + 1) < 4; continue; end
        s1All = S1(b + 1) - S1(a);
        s2All = S2(b + 1) - S2(a);
        sseAll = s2All - (s1All^2) / (b - a + 1);
        spVec = (a + 1):(b - 2);
        s1L = S1(spVec + 1) - S1(a);
        s1R = s1All - s1L;
        sseSp = s2All - (s1L.^2) ./ (spVec - a + 1)' - (s1R.^2) ./ (b - spVec)';
        [mxG, iM] = max(sseAll - sseSp);
        if mxG > bestGain
            sp = spVec(iM);
            gL = median(gv(a:sp)); gR = median(gv((sp + 1):b));
            if mxG > pen && abs(mean(y((sp+1):b)) - mean(y(a:sp))) >= 2.2 * sigY && ...
                    abs(gR - gL) / max(min(gL, gR), 1e-12) >= minRelSep
                bestGain = mxG; bestRow = r; bestSp = sp;
            end
        end
    end
    if bestRow == 0; break; end
    a0 = segs(bestRow, 1); b0 = segs(bestRow, 2);
    segs(bestRow, :) = [a0, bestSp];
    segs(end + 1, :) = [bestSp + 1, b0]; %#ok<AGROW>
    cps(end + 1) = bestSp; %#ok<AGROW>
end
cps = sort(cps);
bounds = [1; cps(:) + 1; n + 1];
nPlat  = numel(bounds) - 1;
if nPlat < 2
    det = struct('K', 1, 'n_plat', 1, 'n_trans', 0, 'entropy', 0, 'score', 0);
    return;
end
platY = zeros(nPlat, 1);
for p = 1:nPlat
    platY(p) = median(y(bounds(p):(bounds(p + 1) - 1)));
end

mu1 = mean(y); s1 = max(std(y), 1e-6);
bic1 = -2 * sum(-0.5 * log(2 * pi * s1^2) - 0.5 * ((y - mu1) ./ s1).^2) + 2 * log(n);
bestBic = bic1 - 10;
bestMu  = [];
xs = sort(y);
for K = 2:min([8, nPlat, max(2, floor(n / 6))])
    q = linspace(0, 1, K + 2);
    mu = xs(max(1, min(n, round(q(2:end-1) * n))))';
    sig = repmat(max(std(y) / K, 1e-5), 1, K);
    w   = repmat(1 / K, 1, K);
    minSig = max(sigY * 0.35, 1e-5);
    llOld = -Inf;
    for it = 1:50
        lp = zeros(n, K);
        for k = 1:K
            lp(:, k) = log(max(w(k), 1e-12)) - 0.5 * log(2 * pi * sig(k)^2) - 0.5 * ((y - mu(k)) ./ sig(k)).^2;
        end
        mx = max(lp, [], 2); P = exp(lp - mx); sP = sum(P, 2);
        ll = sum(mx + log(sP)); gam = P ./ sP; nk = sum(gam, 1); w = nk / n;
        for k = 1:K
            if nk(k) > 1
                mu(k)  = sum(gam(:, k) .* y) / nk(k);
                sig(k) = max(sqrt(sum(gam(:, k) .* (y - mu(k)).^2) / nk(k)), minSig);
            end
        end
        if abs(ll - llOld) < 1e-5; break; end
        llOld = ll;
    end
    [mu, ord] = sort(mu); sig = sig(ord); w = w(ord);
    bicK = -2 * llOld + (3 * K - 1) * log(n);
    if useLin; gC = mu * yScale; else; gC = 10.^mu; end
    sepSig = diff(mu) ./ sqrt(0.5 * (sig(1:end-1).^2 + sig(2:end).^2));
    if all(w >= 0.005) && all(diff(gC) > 0) && all(diff(gC) ./ max(gC(1:end-1), 1e-12) >= minRelSep) && ...
            all(sepSig >= 1.8) && bicK < bestBic
        bestBic = bicK;
        bestMu  = mu;
    end
end

if isempty(bestMu)
    det = struct('K', 1, 'n_plat', nPlat, 'n_trans', 0, 'entropy', 0, 'score', 0.1 * nPlat);
    return;
end
platSt = zeros(nPlat, 1);
for p = 1:nPlat
    [~, platSt(p)] = min(abs(platY(p) - bestMu));
end
uIds = unique(platSt, 'sorted');
Kact = numel(uIds);
stSeq = zeros(n, 1);
for p = 1:nPlat
    stSeq(bounds(p):(bounds(p + 1) - 1)) = find(uIds == platSt(p), 1);
end
nTrans = nnz(diff(stSeq) ~= 0);
occ = accumarray(stSeq, 1, [Kact, 1]) / n;
occ = occ(occ > 0);
ent = -sum(occ .* log2(occ));
if Kact < 2 || nTrans < 2
    sc = 0.1 * nPlat;
    Kact = 1;
else
    sc = double(Kact >= 3) * 10 + 2 * Kact + 3 * ent + 0.1 * nTrans;
end
det = struct('K', Kact, 'n_plat', nPlat, 'n_trans', nTrans, 'entropy', ent, 'score', sc);
end

function t = local_vt(v)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.3f', abs(v)), '.', 'p')];
end
