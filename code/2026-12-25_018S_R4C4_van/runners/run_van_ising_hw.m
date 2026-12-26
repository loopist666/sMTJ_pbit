function out = run_van_ising_hw(runMode, planOpts, simOpts)
%RUN_VAN_ISING_HW  Closed-loop repeatable-entry HITL Ising Machine on 018S R4C4.
%
%   out = RUN_VAN_ISING_HW(runMode)
%   out = RUN_VAN_ISING_HW(runMode, planOpts, simOpts)
%
%   Time-multiplexes physical device 018S R4C4 as a repeatable-entry
%   stochastic write p-bit:
%     1. Repeatable Entry (Phase 1 & before every spin update): apply +set_V
%        (default +0.40 V, 'dc' 80 mA) to bridge nanopillars into R_pre (~30-80 Ohm),
%        measured at -0.10 V ('read' 25 mA). Recovers HRS automatically if needed.
%     2. Live Logistic Calibration (Phase 1): randomized V_cal attempts
%        [-0.20 -0.28 -0.35 -0.42 -0.50] V -> fit (V50_V, w_V) from P(R_post/R_pre > theta).
%     3. Causal Ising Contrast Blocks (Phase 2): maxcut_4 (J = -cycle_4) and
%        ferro_4 (J = +cycle_4), applying V_a = clip(V50 + 2*beta*w_V*I_i, v_lo, v_hi),
%        updating spin m_i in {-1, +1} and logging multi-state band + energy.
%
%   Outputs van_ising_updates.csv, van_ising_block_<k>_<name>.json,
%   van_events.csv, and measurement_data.csv inside the kit run directory.

narginchk(1, 3);
if nargin < 2 || isempty(planOpts); planOpts = struct(); end
if nargin < 3 || isempty(simOpts);  simOpts  = struct(); end

runMode = validatestring(runMode, {'sim', 'real'});
isSim   = strcmp(runMode, 'sim');
assert(isstruct(planOpts) && isscalar(planOpts), 'run_van_ising_hw:BadPlanOpts', 'planOpts must be a scalar struct.');
assert(isstruct(simOpts) && isscalar(simOpts) && (isSim || isempty(fieldnames(simOpts))), ...
    'run_van_ising_hw:BadSimOpts', 'simOpts is for the simulator only.');

plan = local_default_plan(planOpts);
if ~isSim && plan.quick
    error('run_van_ising_hw:QuickReal', 'quick mode is for simulator rehearsals only.');
end

dev = device_018S_R4C4_smtj();
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && isequal(dev.safety.limits_confirmed, true))
    error('run_van_ising_hw:GatesClosed', ...
        'Confirmation gates of device_018S_R4C4_smtj are closed. Approve spec table before setting true.');
end

cfg = local_build_cfg(dev, plan, isSim);
[run, inst, guard, owns] = begin_measurement(cfg, 'van_ising', []); %#ok<ASGLU>
if isSim
    inst.Sim = VanIsingSim(simOpts);
end

ctx = local_init_ctx(run, cfg, plan, inst);
local_log_event(ctx, 'INIT', 'started mode=%s ceiling=%.2fV set_V=+%.2fV dc_comp=%.3gA', ...
    runMode, plan.ceiling_V, plan.set_V, plan.dc_comp_A);

status = 'completed';
reason = '';
calRes = struct('V50_V', 0.35, 'w_V', 0.06, 'n_valid', 0);

try
    % ====================================================================
    % Phase 1: Initial Audit & Repeatable Entry Calibration
    % ====================================================================
    ctx = local_set_phase(ctx, 1, 'ising_cal');
    [ctx, r0] = local_ref_read(ctx, 'init_ref', 1.0);
    local_log_event(ctx, 'AUDIT_INIT', sprintf('R(-0.10V)=%.4g Ohm', r0));
    if ~ctx.stop && isfinite(r0) && r0 > plan.hrs_stuck_ohm
        [ctx, r0] = local_wakeup(ctx, 'init');
    end

    if ~ctx.stop && (~isfinite(r0) || r0 <= plan.hrs_stuck_ohm)
        calOrder = repmat(plan.cal_V(:).', 1, plan.cal_repeats);
        calOrder = calOrder(randperm(ctx.rs, numel(calOrder)));
        calVa = []; calUp = []; calVal = [];
        local_log_event(ctx, 'CAL_START', sprintf('%d cycles across %s V', numel(calOrder), mat2str(plan.cal_V, 2)));
        for c = 1:numel(calOrder)
            if ctx.stop || (ctx.clk() - ctx.t0 > 0.40 * plan.budget_s); break; end
            va = abs(calOrder(c));
            [ctx, rPre, rPost, valid, ~] = local_entry_attempt_cycle(ctx, sprintf('cal_%02d', c), va);
            if ctx.stop; break; end
            up = double(valid && isfinite(rPost) && isfinite(rPre) && (rPost > plan.theta_ratio * max(rPre, 1)));
            calVa(end + 1)  = va; %#ok<AGROW>
            calUp(end + 1)  = up; %#ok<AGROW>
            calVal(end + 1) = double(valid); %#ok<AGROW>
        end
        if any(calVal == 1)
            [V50f, wf] = local_fit_logistic(calVa(calVal == 1), calUp(calVal == 1));
            calRes.V50_V   = min(max(V50f, plan.v_lo + 0.03), plan.v_hi - 0.03);
            calRes.w_V     = min(max(wf, 0.025), 0.16);
            calRes.n_valid = nnz(calVal == 1);
            local_log_event(ctx, 'CAL_DONE', sprintf('V50=%.4f V, w=%.4f V (%d/%d valid)', ...
                calRes.V50_V, calRes.w_V, calRes.n_valid, numel(calVal)));
        end
    end

    % ====================================================================
    % Phase 2: Causal Contrast Ising Blocks (maxcut_4 vs ferro_4)
    % ====================================================================
    if ~ctx.stop
        ctx = local_set_phase(ctx, 2, 'ising_gibbs');
        J4 = [0 1 0 1; 1 0 1 0; 0 1 0 1; 1 0 1 0];
        blocks = { ...
            struct('name', 'maxcut_4', 'J', -J4, 'h', [0 0 0 0], 'n_sweeps', plan.maxcut_sweeps), ...
            struct('name', 'ferro_4',  'J',  J4, 'h', [0 0 0 0], 'n_sweeps', plan.ferro_sweeps) ...
        };
        updPath = fullfile(run.dir, 'van_ising_updates.csv');

        for bIdx = 1:numel(blocks)
            if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
            blk = blocks{bIdx};
            nS  = numel(blk.h);
            mVec = 2 * (rand(ctx.rs, 1, nS) > 0.5) - 1;
            if bIdx == 2; mVec = [1 -1 1 -1]; end   % Start ferro from anti-aligned state to prove causal convergence!

            spec = struct( ...
                'block_index',  bIdx, ...
                'name',         blk.name, ...
                'n',            nS, ...
                'J',            blk.J, ...
                'h',            blk.h, ...
                'beta',         plan.beta, ...
                'V50_V',        calRes.V50_V, ...
                'w_V',          calRes.w_V, ...
                'set_V',        plan.set_V, ...
                'v_lo',         plan.v_lo, ...
                'v_hi',         plan.v_hi, ...
                'theta_ratio',  plan.theta_ratio, ...
                'n_sweeps',     blk.n_sweeps, ...
                'm0',           mVec);
            fJson = fullfile(run.dir, sprintf('van_ising_block_%d_%s.json', bIdx, blk.name));
            fidJ = fopen(fJson, 'w');
            if fidJ > 0; fprintf(fidJ, '%s\n', jsonencode(spec)); fclose(fidJ); end

            local_log_event(ctx, 'BLOCK_START', sprintf('Block %d %s: n=%d, sweeps=%d, beta=%.2f, V50=%.3fV, w=%.3fV', ...
                bIdx, blk.name, nS, blk.n_sweeps, plan.beta, calRes.V50_V, calRes.w_V));

            uIdx = 0;
            for sw = 1:blk.n_sweeps
                if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
                for sp = 1:nS
                    if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
                    uIdx = uIdx + 1;
                    Iloc = blk.h(sp) + mVec * blk.J(:, sp);
                    Va   = round(min(max(calRes.V50_V + 2 * plan.beta * calRes.w_V * Iloc, plan.v_lo), plan.v_hi), 3);
                    mOld = mVec(sp);
                    lbl  = sprintf('b%d_u%03d', bIdx, uIdx);
                    [ctx, rPre, rPost, valid, rAtV] = local_entry_attempt_cycle(ctx, lbl, Va);
                    if ctx.stop; break; end

                    if valid && isfinite(rPost) && isfinite(rPre)
                        if rPost > plan.theta_ratio * max(rPre, 1)
                            mNew = +1;
                        else
                            mNew = -1;
                        end
                    else
                        mNew = mOld;
                    end
                    mVec(sp) = mNew;
                    cd   = sum((mVec + 1) / 2 .* 2.^(0:nS-1));
                    stTx = local_state_txt(cd, nS);
                    Enow = -0.5 * (mVec * blk.J * mVec.') - mVec * blk.h(:);
                    band = local_band3(rPost);
                    ctx.nUpdates = ctx.nUpdates + 1;

                    uRow = struct( ...
                        't_s',          ctx.clk() - ctx.t0, ...
                        'block_index',  bIdx, ...
                        'block',        blk.name, ...
                        'update_index', uIdx, ...
                        'sweep',        sw, ...
                        'spin',         sp, ...
                        'I_field',      Iloc, ...
                        'V_abs_V',      Va, ...
                        'R_pre_ohm',    rPre, ...
                        'R_attempt_ohm', rAtV, ...
                        'R_post_ohm',   rPost, ...
                        'valid',        double(valid), ...
                        'm_old',        mOld, ...
                        'm_new',        mNew, ...
                        'band_k',       band, ...
                        'code',         cd, ...
                        'state',        stTx, ...
                        'energy_E',     Enow);
                    append_measurement_row(updPath, uRow);
                end
            end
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
    status = 'aborted'; reason = ctx.stopWhy;
elseif inst.Aborted
    status = 'aborted'; reason = inst.LastError;
end

summary = struct( ...
    'n_readings',  ctx.nS, ...
    'n_updates',   ctx.nUpdates, ...
    'V50_V',       calRes.V50_V, ...
    'w_V',         calRes.w_V, ...
    'n_woken',     ctx.nWoken, ...
    'max_abs_V',   ctx.vmax, ...
    'elapsed_s',   ctx.clk() - ctx.t0, ...
    'stop_kind',   ctx.stopKind, ...
    'stop_reason', reason);

res = struct('test', 'van_ising', 'summary', summary);
finish_measurement(run, cfg, inst, res, status, reason);
if owns && isvalid(inst) && inst.Connected
    disconnect_instruments(inst);
end

out = struct('status', status, 'reason', reason, 'run_dir', run.dir, ...
    'summary', summary, 'cal', calRes, 'sim_dir', cfg.sim_dir);
end

% ========================================================================
function p = local_default_plan(opts)
p = struct( ...
    'ceiling_V',      1.95, ...
    'dc_comp_A',      0.080, ...
    'wake_comp_A',    0.060, ...
    'read_comp_A',    0.025, ...
    'set_V',          0.40, ...
    'set_backup_V',   0.55, ...
    'set_s',          1.0, ...
    'attempt_s',      1.2, ...
    'ref_s',          0.5, ...
    'r_pre_max_ohm',  150, ...
    'hrs_stuck_ohm',  500e3, ...
    'theta_ratio',    1.80, ...
    'cal_V',          [0.20 0.28 0.35 0.42 0.50], ...
    'cal_repeats',    4, ...
    'v_lo',           0.18, ...
    'v_hi',           0.65, ...
    'beta',           0.85, ...
    'maxcut_sweeps',  12, ...
    'ferro_sweeps',   10, ...
    'short_ohm',      8.0, ...
    'short_n',        5, ...
    'zero_A',         2e-3, ...
    'zero_n',         3, ...
    'budget_s',       1800, ...
    'seed',           20261225, ...
    'quick',          false);
fn = fieldnames(opts);
for k = 1:numel(fn)
    assert(isfield(p, fn{k}), 'run_van_ising_hw:UnknownOpt', 'Unknown option "%s".', fn{k});
    p.(fn{k}) = opts.(fn{k});
end
p.quick = logical(p.quick);
assert(p.ceiling_V > 0 && p.ceiling_V < 2.0, 'run_van_ising_hw:BadCeiling', 'ceiling_V < 2.0 V required.');
assert(p.dc_comp_A > 0 && p.dc_comp_A <= 0.100, 'run_van_ising_hw:BadComp', 'dc_comp_A <= 0.100 A required.');
if p.quick
    p.set_s         = min(p.set_s, 0.25);
    p.attempt_s     = min(p.attempt_s, 0.25);
    p.ref_s         = min(p.ref_s, 0.20);
    p.cal_repeats   = min(p.cal_repeats, 3);
    p.maxcut_sweeps = min(p.maxcut_sweeps, 10);
    p.ferro_sweeps  = min(p.ferro_sweeps, 10);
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
ctx = struct('run', run, 'cfg', cfg, 'cfgSeg', cfg, 'plan', plan, 'inst', inst);
if inst.Simulate
    ctx.clk = @() inst.Sim.now_s();
else
    tR = tic;
    ctx.clk = @() toc(tR);
end
ctx.t0 = ctx.clk();
ctx.phase_id = 0; ctx.phase_name = 'init'; ctx.segIdx = 0; ctx.segLabel = 'init';
ctx.nS = 0; ctx.nUpdates = 0; ctx.nWoken = 0; ctx.vmax = 0; ctx.Vnow = 0;
ctx.comp = plan.read_comp_A;
ctx.stop = false; ctx.stopKind = ''; ctx.stopWhy = '';
ctx.nShort = 0; ctx.nZero = 0; ctx.nBad = 0;
ctx.rs = RandStream('mt19937ar', 'Seed', plan.seed);
ctx.events_csv = fullfile(run.dir, 'van_events.csv');
end

function ctx = local_set_phase(ctx, pid, pnm)
ctx.phase_id = pid; ctx.phase_name = pnm;
end

function ctx = local_log_event(ctx, kind, msg, varargin)
if ~isempty(varargin); msg = sprintf(msg, varargin{:}); end
row = struct('t_s', ctx.clk() - ctx.t0, 'phase_id', ctx.phase_id, ...
    'phase_name', ctx.phase_name, 'event_kind', kind, 'detail', char(string(msg)));
append_measurement_row(ctx.events_csv, row);
fprintf('ISING [%s] t=%.1fs: %s\n', kind, row.t_s, row.detail);
end

function [ctx, rPre, rPost, valid, rAtV] = local_entry_attempt_cycle(ctx, tag, Va)
rPre = NaN; rPost = NaN; rAtV = NaN; valid = false;
[ctx, ~] = local_dc_pulse(ctx, ['set_' tag], ctx.plan.set_V, ctx.plan.set_s, ctx.plan.dc_comp_A);
if ctx.stop; return; end
[ctx, rPre] = local_ref_read(ctx, ['pre_' tag], ctx.plan.ref_s);
if ctx.stop; return; end

if isfinite(rPre) && rPre > ctx.plan.r_pre_max_ohm && rPre <= ctx.plan.hrs_stuck_ohm
    [ctx, ~] = local_dc_pulse(ctx, ['setb_' tag], ctx.plan.set_backup_V, ctx.plan.set_s, ctx.plan.dc_comp_A);
    if ctx.stop; return; end
    [ctx, rPre] = local_ref_read(ctx, ['preb_' tag], ctx.plan.ref_s);
    if ctx.stop; return; end
elseif isfinite(rPre) && rPre > ctx.plan.hrs_stuck_ohm
    [ctx, rPre] = local_wakeup(ctx, tag);
    if ctx.stop; return; end
end

valid = isfinite(rPre) && rPre <= ctx.plan.r_pre_max_ohm;
[ctx, rAtV] = local_dc_pulse(ctx, ['att_' tag], -abs(Va), ctx.plan.attempt_s, ctx.plan.dc_comp_A);
if ctx.stop; return; end
[ctx, rPost] = local_ref_read(ctx, ['post_' tag], ctx.plan.ref_s);
end

function [ctx, rMed] = local_dc_pulse(ctx, lbl, Vp, durS, compA)
cP = ctx.cfg;
cP.dc.compliance = compA;
configure_instruments(ctx.inst, cP, 'dc');
ctx.cfgSeg = cP; ctx.comp = compA;
ctx.segIdx = ctx.segIdx + 1; ctx.segLabel = lbl;
ctx = local_set(ctx, Vp);
rMed = NaN;
if ctx.stop; return; end
rv = [];
tStart = ctx.clk();
while ~ctx.stop && (ctx.clk() - tStart < durS)
    [ctx, smp] = local_sample(ctx);
    if isfinite(smp.R); rv(end + 1) = abs(smp.R); end %#ok<AGROW>
end
if ~isempty(rv); rMed = median(rv); end
ctx = local_zero(ctx);
end

function [ctx, rMed] = local_ref_read(ctx, lbl, durS)
cR = ctx.cfg;
cR.read.compliance = ctx.plan.read_comp_A;
configure_instruments(ctx.inst, cR, 'read');
ctx.cfgSeg = cR; ctx.comp = ctx.plan.read_comp_A;
ctx.segIdx = ctx.segIdx + 1; ctx.segLabel = lbl;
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

function [ctx, rPost] = local_wakeup(ctx, tag)
rPost = NaN;
sched = [1.40 2.0; 1.75 3.0; 1.85 5.0; 1.90 8.0];
if ctx.plan.quick; sched(:, 2) = min(sched(:, 2), 0.5); end
for k = 1:size(sched, 1)
    if ctx.stop; break; end
    [ctx, ~] = local_dc_pulse(ctx, sprintf('wk_%s_%d', tag, k), sched(k, 1), sched(k, 2), ctx.plan.wake_comp_A);
    if ctx.stop; break; end
    [ctx, rPost] = local_ref_read(ctx, sprintf('wkchk_%s_%d', tag, k), ctx.plan.ref_s);
    if isfinite(rPost) && rPost <= ctx.plan.hrs_stuck_ohm
        ctx.nWoken = ctx.nWoken + 1;
        local_log_event(ctx, 'WAKE_SUCCESS', sprintf('Woken at +%.2f V -> R=%.4g Ohm', sched(k, 1), rPost));
        return;
    end
end
end

function ctx = local_set(ctx, V)
if ctx.stop; return; end
ok = set_voltage(ctx.inst, ctx.cfgSeg, V);
if ~ok
    ctx.stop = true; ctx.stopKind = 'aborted';
    ctx.stopWhy = sprintf('set_voltage(%+.3f V) refused: %s', V, ctx.inst.LastError);
    return;
end
ctx.Vnow = V; ctx.vmax = max(ctx.vmax, abs(V));
end

function ctx = local_zero(ctx)
if ctx.inst.Aborted; ctx.Vnow = 0; return; end
if ctx.Vnow ~= 0 || ctx.inst.LastVoltage ~= 0
    ok = set_voltage(ctx.inst, ctx.cfgSeg, 0);
    if ok; ctx.Vnow = 0; else; ctx.stop = true; ctx.stopKind = 'aborted'; ctx.stopWhy = ctx.inst.LastError; end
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
V = ctx.Vnow; st = char(string(info.status)); hit = logical(info.compliance_hit);
R = NaN; if abs(V) >= 0.005 && isfinite(iA); if iA ~= 0; R = V / iA; else; R = Inf; end; end
ctx.nS = ctx.nS + 1;
row = struct('sample_index', ctx.nS, 't_s', ts - ctx.t0, 'phase_id', ctx.phase_id, ...
    'phase_name', ctx.phase_name, 'seg_index', ctx.segIdx, 'seg_label', ctx.segLabel, ...
    'V_set_V', V, 'I_A', iA, 'R_ohm', R, 'compliance_A', ctx.comp, ...
    'compliance_hit', double(hit), 'status', st);
append_measurement_row(ctx.run.data_csv, row);
smp = struct('I', iA, 'V', V, 'R', R, 'hit', hit);

if strcmp(st, 'aborted') || ctx.inst.Aborted
    ctx.stop = true; ctx.stopKind = 'aborted'; ctx.stopWhy = ctx.inst.LastError; return;
end
if ~strcmp(st, 'ok') || ~isfinite(iA)
    ctx.nBad = ctx.nBad + 1;
    if ctx.nBad >= 3; ctx.stop = true; ctx.stopKind = 'safety'; ctx.stopWhy = '3 bad reads'; end
    return;
end
ctx.nBad = 0;
if V == 0 && abs(iA) > ctx.plan.zero_A
    ctx.nZero = ctx.nZero + 1;
    if ctx.nZero >= ctx.plan.zero_n; ctx.stop = true; ctx.stopKind = 'safety'; ctx.stopWhy = '0V leakage exceeded'; return; end
else; ctx.nZero = 0;
end
if abs(V) >= 0.05 && isfinite(R) && abs(R) < ctx.plan.short_ohm
    ctx.nShort = ctx.nShort + 1;
    if ctx.nShort >= ctx.plan.short_n
        ctx.stop = true; ctx.stopKind = 'safety';
        ctx.stopWhy = sprintf('hard short: |R|=%.3g Ohm < %g Ohm on %d readings', abs(R), ctx.plan.short_ohm, ctx.nShort);
        return;
    end
else; ctx.nShort = 0;
end
if (ts - ctx.t0) > ctx.plan.budget_s
    ctx.stop = true; ctx.stopKind = 'budget'; ctx.stopWhy = 'time budget reached';
end
end

function [V50, w] = local_fit_logistic(va, up)
vG = linspace(min(va), max(va), 31);
wG = linspace(0.025, 0.16, 25);
bestNll = Inf; V50 = median(va); w = 0.06;
for vv = vG
    for ww = wG
        q = min(max(1 ./ (1 + exp(-(va - vv) ./ ww)), 1e-6), 1 - 1e-6);
        nll = -mean(up .* log(q) + (1 - up) .* log(1 - q));
        if nll < bestNll; bestNll = nll; V50 = vv; w = ww; end
    end
end
end

function t = local_state_txt(c, n)
t = repmat('d', 1, n);
t(bitget(c, 1:n) == 1) = 'u';
end

function k = local_band3(R)
if ~isfinite(R) || R <= 0; k = 0; elseif R < 150; k = 3; elseif R < 450; k = 2; else; k = 1; end
end
