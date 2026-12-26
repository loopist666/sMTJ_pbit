function out = run_van_multistate_test(runMode, planOpts, simOpts)
%RUN_VAN_MULTISTATE_TEST  Closed-loop HRS-recovery & multi-state p-bit test (018S R4C4 BTO-NiFe VAN).
%
%   out = RUN_VAN_MULTISTATE_TEST(runMode)
%   out = RUN_VAN_MULTISTATE_TEST(runMode, planOpts, simOpts)
%
%   Addresses high-resistance sticking ("滞留"), relaxed compliance with
%   non-aborting high-current wait/state-return, and discrete multi-state
%   switching grounded in the BTO-NiFe VAN microstructure (SI HAADF 340 kx
%   combine.tif):
%       1. Phase 1 (init_audit / hrs_hold / hrs_wakeup): measures -0.10 V &
%          +-0.20 V mini-ladder; if trapped in HRS (> hrs_stuck_ohm), holds
%          without aborting to log HRS noise/escape, then runs < 2 V SMU
%          wakeup pulses (+0.80..+1.80 V, then -0.80..-1.80 V if needed, in
%          'dc' mode up to wake_comp_A) until R escapes HRS.
%       2. Phase 2 (s2_neg_ladder -> s2_nanogap_pos -> s2_pos_ladder ->
%          s2_fine_bracket): runs holds in 'dc' mode (up to max_hold_comp_A)
%          with separate ramp_ segments, bidirectional switching detection
%          (n_up >= 2 && n_dn >= 2), high-current wait & 0 V cooldown return
%          (never aborting on expected compliance hits), and HRS recovery.
%       3. Phase 3 (s3_sustain): randomized 5-point fine-window holds around
%          the strongest switching bias V_star (sustain_hold_s = 60 s each)
%          to sustain discrete switching and collect transition matrices.
%       4. Phase 4 (state_audit): final non-disturbing +-0.20 V I-V and
%          10 s retention hold to characterize the final state.
%
%   Inputs:
%       runMode   'sim' (VanSimDevice in tempname) or 'real' (4200A-SCS)
%       planOpts  optional struct overriding defaults (quick disallowed in real)
%       simOpts   optional VanSimDevice struct ('sim' only)

narginchk(1, 3);
if nargin < 2 || isempty(planOpts); planOpts = struct(); end
if nargin < 3 || isempty(simOpts);  simOpts  = struct(); end

runMode = validatestring(runMode, {'sim', 'real'});
isSim   = strcmp(runMode, 'sim');
assert(isstruct(planOpts) && isscalar(planOpts), 'run_van_multistate_test:BadPlanOpts', ...
    'planOpts must be a scalar struct.');
assert(isstruct(simOpts) && isscalar(simOpts) && (isSim || isempty(fieldnames(simOpts))), ...
    'run_van_multistate_test:BadSimOpts', 'simOpts is for the simulator only.');

plan = local_default_plan(planOpts);
if ~isSim && plan.quick
    error('run_van_multistate_test:QuickReal', ...
        'quick mode is for simulator rehearsals only and cannot run on the 4200A.');
end

dev = device_018S_R4C4_smtj();
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && ...
               isequal(dev.safety.limits_confirmed, true))
    error('run_van_multistate_test:GatesClosed', ...
        ['Confirmation gates of device_018S_R4C4_smtj are closed. A real run ' ...
         'requires explicit approval of the specification table before setting ' ...
         'compliance_confirmed and limits_confirmed to true.']);
end

cfg = local_build_cfg(dev, plan, isSim);

[run, inst, guard, owns] = begin_measurement(cfg, 'van_multistate', []); %#ok<ASGLU>
if isSim
    inst.Sim = VanSimDevice(simOpts);
end

ctx = local_init_ctx(run, cfg, plan, inst);
local_log_event(ctx, 'INIT', 'run started mode=%s ceiling=%.2f V wake_comp=%.3g A hold_comp=%.3g A high_i=%.3g A', ...
    runMode, plan.ceiling_V, plan.wake_comp_A, plan.max_hold_comp_A, plan.high_current_A);

status   = 'completed';
reason   = '';
candList = struct('V', {}, 'K', {}, 'n_trans', {}, 'n_up', {}, 'n_dn', {}, ...
    'dBIC', {}, 'cv_pct', {}, 'used_tail', {}, 'r_entry', {}, 'r_med', {}, ...
    'score', {}, 'is_multistate', {});

try
    % ====================================================================
    % Phase 1: Initial State Audit & Non-Destructive HRS Hold / Wakeup
    % ====================================================================
    ctx = local_set_phase(ctx, 1, 'init_audit');
    ctx = local_mini_iv(ctx, 'init_iv', [-0.05 0.05 -0.10 0.10 -0.20 0.20], 5, plan.read_comp_A);
    if ~ctx.stop
        [ctx, rInit] = local_ref_read(ctx, 'ref_init', 3.0);
        ctx = local_log_event(ctx, 'AUDIT_INIT', sprintf('R(-0.10 V) = %.4g Ohm [%s]', ...
            rInit, local_classify_regime(rInit)));
        if isfinite(rInit) && rInit > plan.hrs_stuck_ohm
            [ctx, rPostWake, woke] = local_handle_hrs_sticking(ctx, plan.hrs_hold_s, 'init_hrs');
            rInit = rPostWake;
            if ~woke
                local_log_event(ctx, 'HRS_PERSISTENT', sprintf('Remained in HRS (R = %.4g Ohm) after wakeup ladder', rPostWake));
            end
        end
    else
        rInit = NaN;
    end

    % ====================================================================
    % Phase 2: Multi-Regime Incremental Search (Neg -> Nanogap+ -> Pos -> Fine)
    % ====================================================================
    if ~ctx.stop && isfinite(rInit) && rInit <= plan.hrs_stuck_ohm
        ctx = local_set_phase(ctx, 2, 's2_search');
        rCur = rInit;

        % Phase 2A: Unidirectional negative ladder (opens/modulates metallic filament smoothly)
        negLadder = plan.neg_ladder;
        if ~isempty(negLadder)
            local_log_event(ctx, 'S2_NEG_LADDER', sprintf('Starting R=%.4g Ohm -> neg ladder %s V', rCur, mat2str(negLadder, 2)));
        end
        for idx = 1:numel(negLadder)
            if ctx.stop || ctx.clk() - ctx.t0 > 0.72 * plan.budget_s; break; end
            vT = negLadder(idx);
            if abs(vT) > plan.ceiling_V; continue; end
            lbl = sprintf('s2n_%02d_%s', idx, local_vt(vT));
            [ctx, candList, rCur, holdInfo, hrsBlocked] = local_run_sweep_step(ctx, lbl, vT, plan.search_hold_s, rCur, candList);
            if ctx.stop || hrsBlocked; break; end
            if holdInfo.high_i_persisted && isfinite(holdInfo.r_ret) && holdInfo.r_ret < 40
                local_log_event(ctx, 'S2_NEG_SKIP_HIGH_I', sprintf('Skipping higher |V| neg steps after persisted high current (R_ret=%.3g Ohm)', holdInfo.r_ret));
                break;
            end
        end

        % Phase 2A-bis: Gentle positive probing while still in Intermediate_Nanogap
        if plan.run_nanogap_pos && ~ctx.stop && isfinite(rCur) && rCur >= 100 && rCur <= 50e3 && (ctx.clk() - ctx.t0 <= 0.72 * plan.budget_s)
            nanoPos = [0.15 0.20 0.25 0.30];
            local_log_event(ctx, 'S2_NANOGAP_POS', sprintf('In nanogap (R=%.4g Ohm) -> gentle pos %s V', rCur, mat2str(nanoPos, 2)));
            for idx = 1:numel(nanoPos)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.72 * plan.budget_s; break; end
                vT = nanoPos(idx);
                if abs(vT) > plan.ceiling_V; continue; end
                lbl = sprintf('s2g_%02d_%s', idx, local_vt(vT));
                [ctx, candList, rCur, ~, hrsBlocked] = local_run_sweep_step(ctx, lbl, vT, plan.nanogap_pos_hold_s, rCur, candList);
                if ctx.stop || hrsBlocked; break; end
                if isfinite(rCur) && rCur < 80
                    local_log_event(ctx, 'S2_NANOGAP_CLOSED', sprintf('Returned to Metallic_LR (R=%.3g Ohm) during nanogap pos probe', rCur));
                    break;
                end
            end
        end

        % Phase 2B: Positive ladder with relaxed compliance & high-current wait/return
        posLadder = plan.pos_ladder;
        if ~isempty(posLadder) && ~ctx.stop && (ctx.clk() - ctx.t0 <= 0.75 * plan.budget_s)
            local_log_event(ctx, 'S2_POS_LADDER', sprintf('Starting R=%.4g Ohm -> pos ladder %s V', rCur, mat2str(posLadder, 2)));
            for idx = 1:numel(posLadder)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.75 * plan.budget_s; break; end
                vT = posLadder(idx);
                if abs(vT) > plan.ceiling_V; continue; end
                lbl = sprintf('s2p_%02d_%s', idx, local_vt(vT));
                [ctx, candList, rCur, holdInfo, hrsBlocked] = local_run_sweep_step(ctx, lbl, vT, plan.search_hold_s, rCur, candList);
                if ctx.stop || hrsBlocked; break; end
                if holdInfo.high_i_persisted && isfinite(holdInfo.r_ret) && holdInfo.r_ret < 40
                    local_log_event(ctx, 'S2_POS_SKIP_HIGH_I', sprintf('Skipping higher +V steps after persisted high current (R_ret=%.3g Ohm)', holdInfo.r_ret));
                    break;
                end
            end
        end

        % Phase 2C: Fine-step bracket around best candidate if no multistate found yet
        if ~ctx.stop && ~isempty(candList) && ~any([candList.is_multistate]) && (ctx.clk() - ctx.t0 < 0.65 * plan.budget_s)
            [~, critIdx] = max([candList.score]);
            vCrit = candList(critIdx).V;
            vLim  = min(1.80, plan.ceiling_V);
            bWin  = vCrit + [-0.08 -0.04 0.00 0.04 0.08];
            bWin  = max(-vLim, min(vLim, bWin));
            if abs(vCrit) >= 0.10
                sKeep = sign(vCrit);
                bWin(sign(bWin) ~= sKeep) = sKeep * 0.05;
            end
            bWin = unique(round(bWin, 3), 'stable');
            local_log_event(ctx, 'S2_FINE_BRACKET', sprintf('No >=2 up/dn switching yet -> bracketing V_crit=%+.3f V with %s V', ...
                vCrit, mat2str(bWin, 3)));
            for idx = 1:numel(bWin)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.75 * plan.budget_s; break; end
                vT = bWin(idx);
                lbl = sprintf('s2f_%02d_%s', idx, local_vt(vT));
                [ctx, candList, rCur, ~, hrsBlocked] = local_run_sweep_step(ctx, lbl, vT, plan.bracket_hold_s, rCur, candList);
                if ctx.stop || hrsBlocked; break; end
                if candList(end).is_multistate
                    break;
                end
            end
        end
    end

    % ====================================================================
    % Phase 3: Sustain Discrete Switching & Record Multi-State Matrix
    % ====================================================================
    if ~ctx.stop && ~isempty(candList)
        ctx = local_set_phase(ctx, 3, 's3_sustain');
        msMask = [candList.is_multistate];
        if any(msMask)
            msIdx = find(msMask);
            [~, j] = max([candList(msIdx).n_trans]);
            vStar = candList(msIdx(j)).V;
        else
            [~, bestIdx] = max([candList.score]);
            vStar = candList(bestIdx).V;
        end
        [ctx, rNow] = local_ref_read(ctx, 'ref_pre_s3', 2.0);
        if ~ctx.stop && isfinite(rNow) && rNow <= plan.hrs_stuck_ohm
            win = vStar + [-0.06 -0.03 0.00 0.03 0.06];
            vLim = min(1.80, plan.ceiling_V);
            win = max(-vLim, min(vLim, win));
            if abs(vStar) >= 0.10
                sKeep = sign(vStar);
                win(sign(win) ~= sKeep) = sKeep * 0.05;
            end
            win = unique(round(win, 3), 'stable');
            ord = win(randperm(ctx.rs, numel(win)));
            local_log_event(ctx, 'S3_WINDOW', sprintf('V_star=%+.3f V -> sustain order %s V (hold=%.1f s, comp=%.3g A)', ...
                vStar, mat2str(ord, 3), plan.sustain_hold_s, plan.max_hold_comp_A));

            for idx = 1:numel(ord)
                if ctx.stop || ctx.clk() - ctx.t0 > 0.92 * plan.budget_s; break; end
                vHold = ord(idx);
                lbl = sprintf('s3_%02d_%s', idx, local_vt(vHold));
                [ctx, rvS3, ~] = local_hold_segment(ctx, lbl, vHold, plan.sustain_hold_s, plan.max_hold_comp_A);
                if ctx.stop; break; end
                if numel(rvS3) >= 12
                    det = local_quick_detect(rvS3, 0.015);
                    local_log_event(ctx, 'S3_HOLD_METRIC', sprintf('%s (%+.3f V): R_med=%.4g Ohm, K=%d, up=%d, dn=%d, dBIC=%.1f, tail=%d', ...
                        lbl, vHold, median(rvS3), det.K, det.n_up, det.n_dn, det.dBIC, double(det.used_tail)));
                end
                ctx = local_rest_0v(ctx, 2.0, lbl);
                if ctx.stop; break; end
                [ctx, rAfter] = local_ref_read(ctx, ['ref_' lbl], 3.0);
                if ctx.stop; break; end
                if isfinite(rAfter) && rAfter > plan.hrs_stuck_ohm && ctx.n_recoveries < plan.max_recoveries
                    [ctx, rRec, woke] = local_handle_hrs_sticking(ctx, min(15, plan.hrs_hold_s), sprintf('s3_retrap_%02d', idx));
                    if ~woke && isfinite(rRec) && rRec > plan.hrs_stuck_ohm
                        break;
                    end
                end
            end
        end
    end

    % ====================================================================
    % Phase 4: Other-State Characterization Mini-Audit
    % ====================================================================
    if ~ctx.stop && (ctx.clk() - ctx.t0 < 0.95 * plan.budget_s)
        ctx = local_set_phase(ctx, 4, 'state_audit');
        ctx = local_mini_iv(ctx, 'final_iv', [-0.05 0.05 -0.10 0.10 -0.20 0.20], 8, plan.read_comp_A);
        if ~ctx.stop
            [ctx, ~, ~] = local_hold_segment(ctx, 'final_retention', -0.10, plan.audit_hold_s, plan.read_comp_A);
            ctx = local_rest_0v(ctx, 2.0, 'final');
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

res = struct('test', 'van_multistate', 'summary', summary);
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
    'ceiling_V',          1.90, ...
    'wake_comp_A',        0.060, ...
    'max_hold_comp_A',    0.080, ...
    'read_comp_A',        0.025, ...
    'high_current_A',     0.050, ...
    'high_i_wait_s',      15, ...
    'high_i_cool_s',      5, ...
    'hard_low_r_ohm',     12, ...
    'max_low_r_trips',    3, ...
    'hrs_stuck_ohm',      500e3, ...
    'wake_target_ohm',    50e3, ...
    'hrs_hold_s',         30, ...
    'search_hold_s',      25, ...
    'nanogap_pos_hold_s', 20, ...
    'bracket_hold_s',     30, ...
    'sustain_hold_s',     60, ...
    'audit_hold_s',       10, ...
    'wake_pos_V',         [0.80 1.00 1.20 1.40 1.60 1.80], ...
    'wake_neg_V',         [-0.80 -1.00 -1.20 -1.40 -1.60 -1.80], ...
    'wake_pulse_s',       1.0, ...
    'wake_schedule',      [], ...
    'wake_early_exit',    true, ...
    'neg_ladder',         [-0.20 -0.30 -0.35 -0.40 -0.45 -0.50 -0.60 -0.75 -0.90 -1.05], ...
    'pos_ladder',         [0.25 0.35 0.45 0.60 0.75 0.90 1.05 1.20], ...
    'run_nanogap_pos',    true, ...
    'max_recoveries',     4, ...
    'short_ohm',          8.0, ...
    'short_n',            5, ...
    'zero_A',             2e-3, ...
    'zero_n',             3, ...
    'budget_s',           2400, ...
    'seed',               20261225, ...
    'quick',              false);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(p, f{k}), 'run_van_multistate_test:UnknownOpt', 'Unknown planOpts field "%s".', f{k});
    p.(f{k}) = opts.(f{k});
end
p.quick           = logical(p.quick);
p.wake_early_exit = logical(p.wake_early_exit);
p.run_nanogap_pos = logical(p.run_nanogap_pos);
assert(isempty(p.wake_schedule) || (isnumeric(p.wake_schedule) && ismatrix(p.wake_schedule) && size(p.wake_schedule, 2) == 2), ...
    'run_van_multistate_test:BadWakeSchedule', 'wake_schedule must be empty or an Nx2 [V, dur_s] matrix.');
assert(p.ceiling_V > 0 && p.ceiling_V < 2.0, 'run_van_multistate_test:BadCeiling', ...
    'plan.ceiling_V must be strictly below 2.0 V.');
assert(p.wake_comp_A > 0 && p.wake_comp_A <= 0.090, 'run_van_multistate_test:BadWakeComp', ...
    'wake_comp_A must be <= 90 mA.');
assert(p.max_hold_comp_A > 0 && p.max_hold_comp_A <= 0.100, 'run_van_multistate_test:BadHoldComp', ...
    'max_hold_comp_A must be <= 100 mA (0.8 * 135 mA = 108 mA ceiling).');
assert(p.read_comp_A > 0 && p.read_comp_A <= 0.050, 'run_van_multistate_test:BadReadComp', ...
    'read_comp_A must be in (0, 0.050] A.');
assert(p.high_current_A > 0 && p.high_current_A <= p.max_hold_comp_A, 'run_van_multistate_test:BadHighI', ...
    'high_current_A must be in (0, max_hold_comp_A].');
if p.quick
    p.hrs_hold_s         = min(p.hrs_hold_s, 4);
    p.search_hold_s      = min(p.search_hold_s, 4);
    p.nanogap_pos_hold_s = min(p.nanogap_pos_hold_s, 3);
    p.bracket_hold_s     = min(p.bracket_hold_s, 4);
    p.sustain_hold_s     = min(p.sustain_hold_s, 6);
    p.audit_hold_s       = min(p.audit_hold_s, 3);
    p.high_i_wait_s      = min(p.high_i_wait_s, 2.5);
    p.high_i_cool_s      = min(p.high_i_cool_s, 1.0);
    p.wake_pulse_s       = min(p.wake_pulse_s, 0.5);
    if ~isempty(p.wake_schedule)
        p.wake_schedule(:, 2) = min(p.wake_schedule(:, 2), 0.8);
    end
end
end

function cfg = local_build_cfg(dev, plan, isSim)
cfg = dev;
cfg.safety.max_abs_voltage     = min(dev.safety.max_abs_voltage, plan.ceiling_V);
cfg.safety.max_resistance      = 1e12;   % NEVER flag GOhm trapped HRS as an abort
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
ctx.t0              = ctx.clk();
ctx.phase_id        = 0;
ctx.phase_name      = 'init';
ctx.segIdx          = 0;
ctx.segLabel        = 'init';
ctx.nS              = 0;
ctx.vmax            = 0;
ctx.Vnow            = 0;
ctx.comp            = plan.read_comp_A;
ctx.stop            = false;
ctx.stopKind        = '';
ctx.stopWhy         = '';
ctx.nShort          = 0;
ctx.nZero           = 0;
ctx.nBad            = 0;
ctx.nLowRCooldowns  = 0;
ctx.n_recoveries    = 0;
ctx.n_woken         = 0;
ctx.n_high_i_events = 0;
ctx.n_high_i_relaxed = 0;
ctx.rs              = RandStream('mt19937ar', 'Seed', plan.seed);
ctx.events_csv      = fullfile(run.dir, 'van_events.csv');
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
fprintf('VAN [%s] t=%.1fs: %s\n', kind, row.t_s, row.detail);
end

function [ctx, candList, rNext, holdInfo, hrsBlocked] = local_run_sweep_step(ctx, lbl, vTarget, holdS, rEntry, candList)
hrsBlocked = false;
rNext = rEntry;
[ctx, rvHold, holdInfo] = local_hold_segment(ctx, lbl, vTarget, holdS, ctx.plan.max_hold_comp_A);
if ctx.stop; return; end

if numel(rvHold) >= 12
    det = local_quick_detect(rvHold, 0.015);
    candList(end + 1) = struct( ...
        'V',             vTarget, ...
        'K',             det.K, ...
        'n_trans',       det.n_trans, ...
        'n_up',          det.n_up, ...
        'n_dn',          det.n_dn, ...
        'dBIC',          det.dBIC, ...
        'cv_pct',        det.cv_pct, ...
        'used_tail',     det.used_tail, ...
        'r_entry',       rEntry, ...
        'r_med',         median(rvHold), ...
        'score',         det.score, ...
        'is_multistate', det.is_multistate);
    local_log_event(ctx, 'S2_HOLD_METRIC', sprintf('%s (%+.3f V): R_med=%.4g Ohm, CV=%.2f%%, K=%d, up=%d, dn=%d, dBIC=%.1f, tail=%d', ...
        lbl, vTarget, median(rvHold), det.cv_pct, det.K, det.n_up, det.n_dn, det.dBIC, double(det.used_tail)));
end

ctx = local_rest_0v(ctx, 2.0, lbl);
if ctx.stop; return; end

[ctx, rAfter] = local_ref_read(ctx, ['ref_' lbl], 3.0);
rNext = rAfter;
if ctx.stop; return; end

if isfinite(rAfter) && rAfter > ctx.plan.hrs_stuck_ohm
    if ctx.n_recoveries < ctx.plan.max_recoveries
        [ctx, rRec, woke] = local_handle_hrs_sticking(ctx, min(15, ctx.plan.hrs_hold_s), ['retrap_' lbl]);
        rNext = rRec;
        if ~woke && isfinite(rRec) && rRec > ctx.plan.hrs_stuck_ohm
            local_log_event(ctx, 'S2_STUCK', 'Device re-trapped in HRS after max wakeup attempt');
            hrsBlocked = true;
        end
    else
        local_log_event(ctx, 'S2_MAX_REC', 'Reached max_recoveries during S2');
        hrsBlocked = true;
    end
end
end

function [ctx, rPost, woke] = local_handle_hrs_sticking(ctx, holdS, tagPrefix)
woke = false;
ctx.n_recoveries = ctx.n_recoveries + 1;

prevP = ctx.phase_name;
ctx = local_set_phase(ctx, ctx.phase_id, 'hrs_hold');
% Use 'dc' mode for HRS hold so spontaneous self-wakeup never triggers a read-mode abort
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

if ~isempty(ctx.plan.wake_schedule)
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
        elseif isfinite(rCheck) && rCheck < 0.1 * rBaseline
            ctx = local_log_event(ctx, 'WAKE_PARTIAL', sprintf('Partial HRS drop after %+.2f V: R(-0.10V)=%.4g Ohm (baseline %.4g Ohm)', ...
                vp, rCheck, rBaseline));
        end
    end
    ctx = local_set_phase(ctx, ctx.phase_id, prevP);
    return;
end

pulseLists = {ctx.plan.wake_pos_V, ctx.plan.wake_neg_V, [1.85, -1.85]};
pulseDurs  = [ctx.plan.wake_pulse_s, ctx.plan.wake_pulse_s, min(2.0, 2 * ctx.plan.wake_pulse_s)];

for g = 1:numel(pulseLists)
    pv = pulseLists{g};
    pd = pulseDurs(g);
    for k = 1:numel(pv)
        if ctx.stop; break; end
        vp = pv(k);
        if abs(vp) > ctx.plan.ceiling_V; continue; end
        lbl = sprintf('%s_wk_%s', tagPrefix, local_vt(vp));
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
            ctx = local_log_event(ctx, 'WAKE_SUCCESS', sprintf('Escaped HRS at %+.2f V -> R(-0.10V)=%.4g Ohm [%s]', ...
                vp, rCheck, local_classify_regime(rCheck)));
            ctx = local_set_phase(ctx, ctx.phase_id, prevP);
            return;
        elseif isfinite(rCheck) && rCheck < 0.1 * rBaseline
            ctx = local_log_event(ctx, 'WAKE_PARTIAL', sprintf('Partial HRS drop after %+.2f V: R(-0.10V)=%.4g Ohm (baseline %.4g Ohm)', ...
                vp, rCheck, rBaseline));
        end
    end
    if ctx.stop; break; end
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
                sprintf('%s (%+.3f V): |I|=%.4g A, R=%.4g Ohm, hit=%d -> waiting <= %.1f s for state return', ...
                label, Vtarget, abs(smp.I), abs(smp.R), double(smp.hit), ctx.plan.high_i_wait_s));
        end
        if (ctx.clk() - tHighIStart) >= ctx.plan.high_i_wait_s
            holdInfo.high_i_persisted = true;
            ctx = local_log_event(ctx, 'HIGH_CURRENT_COOLDOWN', ...
                sprintf('%s (%+.3f V): high current persisted %.1f s -> 0 V cooldown %.1f s', ...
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
                    sprintf('%s (%+.3f V): relaxed back under bias (|I|=%.4g A, R=%.4g Ohm)', ...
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

% Safety stop checks (NOTE: NO open-circuit abort on high-R / GOhm sticking!)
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

function det = local_quick_detect(rv, minRelSep)
det = local_detect_window(rv, minRelSep, false);
if ~det.is_multistate && numel(rv) >= 40
    i0 = floor(0.25 * numel(rv)) + 1;
    detTail = local_detect_window(rv(i0:end), minRelSep, true);
    if detTail.is_multistate
        det = detTail;
    else
        det.score = max(det.score, detTail.score);
    end
end
end

function det = local_detect_window(rv, minRelSep, isTail)
n = numel(rv);
cvPct = 100 * std(rv) / max(mean(rv), 1e-12);
x = log10(max(rv(:), 1e-6));
t = (1:n)';
t = t - mean(t);
sl = (t' * (x - mean(x))) / max(t' * t, 1e-12);
xd = x - sl * t + mean(x);

mu1 = mean(xd);
s1  = max(std(xd), 1e-6);
bic1 = -2 * sum(-0.5 * log(2 * pi * s1^2) - 0.5 * ((xd - mu1) ./ s1).^2) + 2 * log(n);

bestK = 1;
bestBic = bic1 - 10;
dBIC2 = -Inf;
bestMu = mu1;

for K = 2:3
    if n < 15 * K; break; end
    xs = sort(xd);
    q  = linspace(0, 1, K + 2);
    mu = xs(max(1, min(n, round(q(2:end-1) * n))))';
    sig = repmat(max(std(xd) / K, 1e-5), 1, K);
    w   = repmat(1 / K, 1, K);
    minSig = max(1.4826 * median(abs(diff(xd))) / sqrt(2) * 0.35, 1e-5);
    llOld = -Inf;
    for it = 1:50
        lp = zeros(n, K);
        for k = 1:K
            lp(:, k) = log(max(w(k), 1e-12)) - 0.5 * log(2 * pi * sig(k)^2) - 0.5 * ((xd - mu(k)) ./ sig(k)).^2;
        end
        mx = max(lp, [], 2);
        P  = exp(lp - mx);
        sP = sum(P, 2);
        ll = sum(mx + log(sP));
        gam = P ./ sP;
        nk  = sum(gam, 1);
        w   = nk / n;
        for k = 1:K
            if nk(k) > 1
                mu(k)  = sum(gam(:, k) .* xd) / nk(k);
                sig(k) = max(sqrt(sum(gam(:, k) .* (xd - mu(k)).^2) / nk(k)), minSig);
            end
        end
        if abs(ll - llOld) < 1e-5; break; end
        llOld = ll;
    end
    [mu, ord] = sort(mu);
    sig = sig(ord);
    w   = w(ord);
    bicK = -2 * llOld + (3 * K - 1) * log(n);
    if K == 2; dBIC2 = bic1 - bicK; end
    relStep = 10.^diff(mu) - 1;
    sepSig  = diff(mu) ./ sqrt(0.5 * (sig(1:end-1).^2 + sig(2:end).^2));
    if all(w >= 0.03) && all(relStep >= minRelSep) && all(sepSig >= 2.8) && bicK < bestBic
        bestBic = bicK;
        bestK   = K;
        bestMu  = mu;
    end
end

nTrans = 0;
nUp    = 0;
nDn    = 0;
ordOk  = false;
if bestK >= 2
    st = ones(n, 1);
    [~, st(1)] = min(abs(xd(1) - bestMu));
    for i = 2:n
        c = st(i - 1);
        [~, nr] = min(abs(xd(i) - bestMu));
        if nr > c && xd(i) >= bestMu(c) + 0.625 * (bestMu(c + 1) - bestMu(c))
            c = nr;
        elseif nr < c && xd(i) <= bestMu(c) - 0.625 * (bestMu(c) - bestMu(c - 1))
            c = nr;
        end
        st(i) = c;
    end
    ds = diff(st);
    nTrans = nnz(ds ~= 0);
    nUp    = nnz(ds > 0);
    nDn    = nnz(ds < 0);
    stateR = nan(1, bestK);
    for k = 1:bestK
        mk = (st == k);
        if any(mk); stateR(k) = median(rv(mk)); end
    end
    ordOk = all(isfinite(stateR)) && all(diff(stateR) > 0) && ...
            all(diff(stateR) ./ stateR(1:end-1) >= minRelSep);
end

isMs = (bestK >= 2 && nUp >= 2 && nDn >= 2 && dBIC2 >= 10 && ordOk);
if ~isMs && bestK >= 2 && (~ordOk || dBIC2 < 10)
    bestK = 1;
end
detCv = 100 * (10^std(xd) - 1);
sc = nTrans * double(isMs) + 0.05 * detCv + 0.02 * max(dBIC2, 0);
det = struct('K', bestK, 'n_trans', nTrans, 'n_up', nUp, 'n_dn', nDn, ...
    'dBIC', dBIC2, 'cv_pct', cvPct, 'is_multistate', isMs, ...
    'used_tail', isTail, 'score', sc);
end

function t = local_vt(v)
if v < 0; sg = 'm'; else; sg = 'p'; end
t = [sg strrep(sprintf('%.3f', abs(v)), '.', 'p')];
end
