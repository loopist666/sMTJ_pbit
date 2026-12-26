function out = run_van_potts_hw(runMode, planOpts, simOpts)
%RUN_VAN_POTTS_HW  Adaptive-K* HITL Multi-State Potts Machine on 018S R4C4.
%
%   out = RUN_VAN_POTTS_HW(runMode)
%   out = RUN_VAN_POTTS_HW(runMode, planOpts, simOpts)
%
%   Discovers optimal state count K* in {2..5} directly from live hardware
%   calibration measurements via 1D log(R_post/R_pre) K-means + Gaussian BIC +
%   physical admissibility, then evaluates every discovered state across:
%     - Block 1: coloringK_prism (2*K*-node K*-chromatic prism graph)
%     - Blocks 2..(K*+1): target_s1..target_sK (4-node consensus per state s*)
%   Uses pure hardware-native state updates with zero software rejection filter.

narginchk(1, 3);
if nargin < 2 || isempty(planOpts); planOpts = struct(); end
if nargin < 3 || isempty(simOpts);  simOpts  = struct(); end

runMode = validatestring(runMode, {'sim', 'real'});
isSim   = strcmp(runMode, 'sim');
assert(isstruct(planOpts) && isscalar(planOpts), 'run_van_potts_hw:BadPlanOpts', 'planOpts must be a scalar struct.');
assert(isstruct(simOpts) && isscalar(simOpts) && (isSim || isempty(fieldnames(simOpts))), ...
    'run_van_potts_hw:BadSimOpts', 'simOpts is for the simulator only.');

plan = local_default_plan(planOpts);
if ~isSim && plan.quick
    error('run_van_potts_hw:QuickReal', 'quick mode is for simulator rehearsals only.');
end

dev = device_018S_R4C4_smtj();
if ~isSim && ~(isequal(dev.safety.compliance_confirmed, true) && isequal(dev.safety.limits_confirmed, true))
    error('run_van_potts_hw:GatesClosed', ...
        'Confirmation gates of device_018S_R4C4_smtj are closed. Approve spec table before setting true.');
end

cfg = local_build_cfg(dev, plan, isSim);
[run, inst, guard, owns] = begin_measurement(cfg, 'van_potts', []); %#ok<ASGLU>
if isSim
    inst.Sim = VanPottsSim(simOpts);
end

ctx = local_init_ctx(run, cfg, plan, inst);
local_log_event(ctx, 'INIT', 'started mode=%s ceiling=%.2fV set_V=+%.2fV dc_comp=%.3gA', ...
    runMode, plan.ceiling_V, plan.set_V, plan.dc_comp_A);

status = 'completed';
reason = '';
calRes = struct('K_star', 2, 'th_ratios', 2.0, 'cen_ratios', [1.1 4.0], 'method', 'default', ...
    'V_grid', linspace(plan.v_lo, plan.v_hi, 13)', ...
    'P_grid', repmat([0.5 0.5], 13, 1), 'cal_V', plan.cal_V(:), ...
    'P_cal', zeros(numel(plan.cal_V), 2), 'counts', zeros(numel(plan.cal_V), 2), ...
    'n_valid', 0, 'bic', []);

try
    % ====================================================================
    % Phase 1: Initial Audit & Adaptive K* Calibration
    % ====================================================================
    ctx = local_set_phase(ctx, 1, 'potts_cal');
    [ctx, r0] = local_ref_read(ctx, 'init_ref', 1.0);
    local_log_event(ctx, 'AUDIT_INIT', sprintf('R(-0.10V)=%.4g Ohm', r0));
    if ~ctx.stop && isfinite(r0) && r0 > plan.hrs_stuck_ohm
        [ctx, r0] = local_wakeup(ctx, 'init');
    end

    if ~ctx.stop && (~isfinite(r0) || r0 <= plan.hrs_stuck_ohm)
        calOrder = repmat(plan.cal_V(:).', 1, plan.cal_repeats);
        calOrder = calOrder(randperm(ctx.rs, numel(calOrder)));
        calLog   = repmat(struct('cycle', 0, 'V_abs_V', 0, 'R_pre_ohm', NaN, ...
            'R_attempt_ohm', NaN, 'R_post_ohm', NaN, 'ratio_post_pre', NaN, ...
            'valid', 0, 's_state', 0, 'K_star', 0, 'thresholds_str', ''), numel(calOrder), 1);

        local_log_event(ctx, 'CAL_START', sprintf('%d cycles across %s V', numel(calOrder), mat2str(plan.cal_V, 2)));
        nCalRun = 0;
        for c = 1:numel(calOrder)
            if ctx.stop || (ctx.clk() - ctx.t0 > 0.40 * plan.budget_s); break; end
            va = abs(calOrder(c));
            [ctx, rPre, rPost, valid, rAtV] = local_entry_attempt_cycle(ctx, sprintf('cal_%02d', c), va);
            if ctx.stop; break; end
            rat = NaN;
            if valid && isfinite(rPost) && isfinite(rPre) && rPre > 0
                rat = rPost / max(rPre, 1.0);
            end
            nCalRun = nCalRun + 1;
            calLog(nCalRun).cycle          = c;
            calLog(nCalRun).V_abs_V        = va;
            calLog(nCalRun).R_pre_ohm      = rPre;
            calLog(nCalRun).R_attempt_ohm  = rAtV;
            calLog(nCalRun).R_post_ohm     = rPost;
            calLog(nCalRun).ratio_post_pre = rat;
            calLog(nCalRun).valid          = double(valid && isfinite(rat));
        end
        calLog = calLog(1:nCalRun);

        vMask = [calLog.valid] == 1;
        if nnz(vMask) >= 8
            vValid = [calLog(vMask).V_abs_V];
            rValid = [calLog(vMask).ratio_post_pre];
            [Kstar, thStar, bicTab, cenStar, mtd] = local_discover_K(vValid, rValid, plan.k_candidates);

            calRes.K_star    = Kstar;
            calRes.th_ratios = thStar;
            calRes.cen_ratios = cenStar;
            calRes.method    = mtd;
            calRes.n_valid   = nnz(vMask);
            calRes.bic       = bicTab;

            vCalU = sort(unique(abs(plan.cal_V(:))));
            M     = numel(vCalU);
            cnt   = zeros(M, Kstar);
            Psm   = zeros(M, Kstar);
            thStr = mat2str(thStar, 3);
            for c = 1:nCalRun
                calLog(c).K_star         = Kstar;
                calLog(c).thresholds_str = thStr;
                if calLog(c).valid == 1
                    sLbl = local_assign_state(calLog(c).ratio_post_pre, thStar);
                    calLog(c).s_state = sLbl;
                    [~, mi] = min(abs(vCalU - calLog(c).V_abs_V));
                    cnt(mi, sLbl) = cnt(mi, sLbl) + 1;
                end
            end
            for mi = 1:M
                Psm(mi, :) = (cnt(mi, :) + plan.laplace_alpha) / (sum(cnt(mi, :)) + Kstar * plan.laplace_alpha);
            end

            vg = sort(unique([vCalU; 0.5 * (vCalU(1:end-1) + vCalU(2:end))]));
            vg = round(vg / 0.005) * 0.005;
            vg = unique(min(max(vg, plan.v_lo), plan.v_hi));
            Pg = zeros(numel(vg), Kstar);
            for sIdx = 1:Kstar
                Pg(:, sIdx) = interp1(vCalU, Psm(:, sIdx), vg, 'linear', 'extrap');
            end
            Pg = max(Pg, 1e-6);
            Pg = Pg ./ sum(Pg, 2);

            calRes.cal_V  = vCalU;
            calRes.counts = cnt;
            calRes.P_cal  = Psm;
            calRes.V_grid = vg;
            calRes.P_grid = Pg;

            writetable(struct2table(calLog), fullfile(run.dir, 'van_potts_cal.csv'));
            writetable(struct2table(bicTab), fullfile(run.dir, 'van_potts_bic.csv'));

            local_log_event(ctx, 'CAL_DONE', sprintf('K*=%d th=%s (%s, %d/%d valid)', ...
                Kstar, thStr, mtd, calRes.n_valid, nCalRun));
        elseif nCalRun > 0
            writetable(struct2table(calLog), fullfile(run.dir, 'van_potts_cal.csv'));
        end
    end

    % ====================================================================
    % Phase 2: Adaptive-K* Coloring + Per-State Consensus Problem Set
    % ====================================================================
    if ~ctx.stop
        ctx = local_set_phase(ctx, 2, 'potts_gibbs');
        Kstar = calRes.K_star;
        [nCol, edCol, adjCol] = local_prism_graph(Kstar);

        blocks = cell(1, 1 + Kstar);
        blocks{1} = struct( ...
            'name',         sprintf('coloring%d_prism', Kstar), ...
            'n_nodes',      nCol, ...
            'edges',        edCol, ...
            'adj',          adjCol, ...
            'sign',         +1, ...
            'target_state', 0, ...
            'h_pin',        0, ...
            'n_sweeps',     plan.coloring_sweeps, ...
            's0',           ones(1, nCol));

        edT = [1 2; 2 3; 3 4; 4 1];
        adjT = zeros(4);
        for e = 1:size(edT, 1); adjT(edT(e,1), edT(e,2)) = 1; adjT(edT(e,2), edT(e,1)) = 1; end
        for sIdx = 1:Kstar
            blocks{1 + sIdx} = struct( ...
                'name',         sprintf('target_s%d', sIdx), ...
                'n_nodes',      4, ...
                'edges',        edT, ...
                'adj',          adjT, ...
                'sign',         -1, ...
                'target_state', sIdx, ...
                'h_pin',        plan.target_pin, ...
                'n_sweeps',     plan.target_sweeps, ...
                's0',           mod(0:3, Kstar) + 1);
        end

        updPath = fullfile(run.dir, 'van_potts_updates.csv');

        for bIdx = 1:numel(blocks)
            if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
            blk  = blocks{bIdx};
            nN   = blk.n_nodes;
            sVec = blk.s0;

            spec = struct( ...
                'block_index',  bIdx, ...
                'name',         blk.name, ...
                'n_nodes',      nN, ...
                'K',            Kstar, ...
                'target_state', blk.target_state, ...
                'edges',        blk.edges, ...
                'sign',         blk.sign, ...
                'h_pin',        blk.h_pin, ...
                'beta',         plan.beta, ...
                'th_ratios',    calRes.th_ratios, ...
                'set_V',        plan.set_V, ...
                'v_lo',         plan.v_lo, ...
                'v_hi',         plan.v_hi, ...
                'V_grid',       calRes.V_grid, ...
                'P_grid',       calRes.P_grid, ...
                'n_sweeps',     blk.n_sweeps, ...
                's0',           sVec);
            fJson = fullfile(run.dir, sprintf('van_potts_block_%d_%s.json', bIdx, blk.name));
            fidJ = fopen(fJson, 'w');
            if fidJ > 0; fprintf(fidJ, '%s\n', jsonencode(spec)); fclose(fidJ); end

            local_log_event(ctx, 'BLOCK_START', sprintf('Block %d %s: n=%d, K=%d, sweeps=%d, target=%d, s0=%s', ...
                bIdx, blk.name, nN, Kstar, blk.n_sweeps, blk.target_state, mat2str(sVec)));

            uIdx = 0;
            for sw = 1:blk.n_sweeps
                if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
                ord = randperm(ctx.rs, nN);
                for kN = 1:nN
                    if ctx.stop || (ctx.clk() - ctx.t0 > 0.94 * plan.budget_s); break; end
                    uIdx = uIdx + 1;
                    nd   = ord(kN);
                    nb   = sVec(blk.adj(nd, :) == 1);
                    eLoc = zeros(1, Kstar);
                    for c = 1:Kstar
                        eLoc(c) = blk.sign * nnz(nb == c);
                        if blk.target_state == c
                            eLoc(c) = eLoc(c) - blk.h_pin;
                        end
                    end
                    minEl = min(eLoc);
                    if nnz(eLoc == minEl) == 1
                        [~, optSt] = min(eLoc);
                    else
                        optSt = 0;
                    end
                    qRaw = exp(-plan.beta * (eLoc - minEl));
                    qLoc = qRaw / sum(qRaw);

                    Va   = local_select_variational_bias(calRes.V_grid, calRes.P_grid, qLoc, plan.kl_tol_nats, ctx.rs);
                    sOld = sVec(nd);
                    lbl  = sprintf('b%d_u%03d', bIdx, uIdx);
                    [ctx, rPre, rPost, valid, rAtV] = local_entry_attempt_cycle(ctx, lbl, Va);
                    if ctx.stop; break; end

                    rat = NaN;
                    if valid && isfinite(rPost) && isfinite(rPre) && rPre > 0
                        rat  = rPost / max(rPre, 1.0);
                        sNew = local_assign_state(rat, calRes.th_ratios);
                    else
                        sNew = sOld;
                    end
                    sVec(nd) = sNew;

                    nSame = 0;
                    for e = 1:size(blk.edges, 1)
                        if sVec(blk.edges(e, 1)) == sVec(blk.edges(e, 2))
                            nSame = nSame + 1;
                        end
                    end
                    nDiff = size(blk.edges, 1) - nSame;
                    Enow  = blk.sign * nSame;
                    if blk.target_state >= 1
                        Enow = Enow - blk.h_pin * nnz(sVec == blk.target_state);
                    end
                    stStr = char('0' + sVec);
                    ctx.nUpdates = ctx.nUpdates + 1;

                    uRow = struct( ...
                        't_s',            ctx.clk() - ctx.t0, ...
                        'block_index',    bIdx, ...
                        'block',          blk.name, ...
                        'K_star',         Kstar, ...
                        'target_state',   blk.target_state, ...
                        'update_index',   uIdx, ...
                        'sweep',          sw, ...
                        'node',           nd, ...
                        'opt_state',      optSt, ...
                        'e_min',          minEl, ...
                        'e_chosen',       eLoc(sNew), ...
                        'q_opt',          max(qLoc), ...
                        'V_abs_V',        Va, ...
                        'R_pre_ohm',      rPre, ...
                        'R_attempt_ohm',  rAtV, ...
                        'R_post_ohm',     rPost, ...
                        'ratio_post_pre', rat, ...
                        'valid',          double(valid), ...
                        's_old',          sOld, ...
                        's_new',          sNew, ...
                        'n_same_edges',   nSame, ...
                        'n_diff_edges',   nDiff, ...
                        'energy_E',       Enow, ...
                        'state_str',      stStr);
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
    'K_star',      calRes.K_star, ...
    'th_ratios',   calRes.th_ratios, ...
    'cal_method',  calRes.method, ...
    'n_woken',     ctx.nWoken, ...
    'max_abs_V',   ctx.vmax, ...
    'elapsed_s',   ctx.clk() - ctx.t0, ...
    'stop_kind',   ctx.stopKind, ...
    'stop_reason', reason);

res = struct('test', 'van_potts', 'summary', summary);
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
    'ceiling_V',       1.95, ...
    'dc_comp_A',       0.080, ...
    'wake_comp_A',     0.060, ...
    'read_comp_A',     0.025, ...
    'set_V',           0.40, ...
    'set_backup_V',    0.55, ...
    'set_s',           1.0, ...
    'attempt_s',       1.2, ...
    'ref_s',           0.5, ...
    'r_pre_max_ohm',   150, ...
    'hrs_stuck_ohm',   500e3, ...
    'cal_V',           [0.18 0.21 0.26 0.32 0.40 0.52 0.66], ...
    'cal_repeats',     4, ...
    'k_candidates',    2:5, ...
    'laplace_alpha',   0.25, ...
    'v_lo',            0.18, ...
    'v_hi',            0.66, ...
    'beta',            2.0, ...
    'kl_tol_nats',     0.015, ...
    'coloring_sweeps', 8, ...
    'target_sweeps',   3, ...
    'target_pin',      1.2, ...
    'short_ohm',       8.0, ...
    'short_n',         5, ...
    'zero_A',          2e-3, ...
    'zero_n',          3, ...
    'budget_s',        1800, ...
    'seed',            20261226, ...
    'quick',           false);
fn = fieldnames(opts);
for k = 1:numel(fn)
    assert(isfield(p, fn{k}), 'run_van_potts_hw:UnknownOpt', 'Unknown option "%s".', fn{k});
    p.(fn{k}) = opts.(fn{k});
end
p.quick = logical(p.quick);
assert(p.ceiling_V > 0 && p.ceiling_V < 2.0, 'run_van_potts_hw:BadCeiling', 'ceiling_V < 2.0 V required.');
assert(p.dc_comp_A > 0 && p.dc_comp_A <= 0.100, 'run_van_potts_hw:BadComp', 'dc_comp_A <= 0.100 A required.');
if p.quick
    p.set_s     = min(p.set_s, 0.25);
    p.attempt_s = min(p.attempt_s, 0.25);
    p.ref_s     = min(p.ref_s, 0.20);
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
fprintf('POTTS [%s] t=%.1fs: %s\n', kind, row.t_s, row.detail);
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

function [Kstar, thStar, bicTab, cenStar, method] = local_discover_K(vAll, ratAll, kList)
mk = isfinite(ratAll) & (ratAll > 0);
vAll   = vAll(mk);
ratAll = ratAll(mk);
lr = log(ratAll(:));
n  = numel(lr);
[xs, ord] = sort(lr);
uV = unique(round(vAll, 3));

P1 = [0; cumsum(xs)];
P2 = [0; cumsum(xs.^2)];
kMax = max(kList);
dp   = inf(kMax, n);
prev = zeros(kMax, n);
for j = 1:n
    dp(1, j) = max(0, (P2(j + 1) - P2(1)) - (P1(j + 1) - P1(1))^2 / j);
end
for k = 2:kMax
    for j = k:n
        bestC = inf; bestT = k - 1;
        for t = (k - 1):(j - 1)
            segC = (P2(j + 1) - P2(t + 1)) - (P1(j + 1) - P1(t + 1))^2 / (j - t);
            tot  = dp(k - 1, t) + max(0, segC);
            if tot < bestC
                bestC = tot;
                bestT = t;
            end
        end
        dp(k, j)   = bestC;
        prev(k, j) = bestT;
    end
end

bicTab = repmat(struct('K', 0, 'BIC', NaN, 'dBIC_vs_prev', 0, 'min_sep', NaN, ...
    'min_cnt', 0, 'min_peakP', NaN, 'admissible', 0, 'selected', 0, 'ratios_str', ''), numel(kList), 1);
allTh  = cell(numel(kList), 1);
allCen = cell(numel(kList), 1);

for i = 1:numel(kList)
    K = kList(i);
    lbSorted = zeros(n, 1);
    cen = zeros(K, 1);
    cnt = zeros(1, K);
    hi = n;
    for k = K:-1:1
        if k == 1; lo = 1; else; lo = prev(k, hi) + 1; end
        lbSorted(lo:hi) = k;
        cen(k) = (P1(hi + 1) - P1(lo)) / (hi - lo + 1);
        cnt(k) = hi - lo + 1;
        hi = lo - 1;
    end
    lb = zeros(n, 1);
    lb(ord) = lbSorted;
    sse = dp(K, n);

    bicVal = n * log(max(sse / n, 1e-9)) + (2 * K - 1) * log(n);
    ratios = exp(cen(:)');
    minSep = min(ratios(2:end) ./ ratios(1:end-1));
    minCnt = min(cnt);

    pkP = zeros(1, K);
    for k = 1:K
        pk = 0;
        for vi = 1:numel(uV)
            mV = abs(vAll(:) - uV(vi)) < 5e-4;
            if nnz(mV) >= 3
                pk = max(pk, mean(lb(mV) == k));
            end
        end
        pkP(k) = pk;
    end
    minPk = min(pkP);
    adm   = (minCnt >= max(2, floor(0.04 * n))) && (minSep >= 1.22) && (minPk >= 0.50);

    dBic = 0;
    if i > 1; dBic = bicVal - bicTab(i - 1).BIC; end

    bicTab(i).K            = K;
    bicTab(i).BIC          = bicVal;
    bicTab(i).dBIC_vs_prev = dBic;
    bicTab(i).min_sep      = minSep;
    bicTab(i).min_cnt      = minCnt;
    bicTab(i).min_peakP    = minPk;
    bicTab(i).admissible   = double(adm);
    bicTab(i).ratios_str   = mat2str(ratios, 3);

    allTh{i}  = exp(0.5 * (cen(1:end-1) + cen(2:end)))';
    allCen{i} = ratios;
end

admIdx = find([bicTab.admissible] == 1);
if isempty(admIdx)
    bestIdx = 1;
    method  = 'fallback_k2';
else
    bestIdx = admIdx(1);
    for idx = admIdx(2:end)
        if bicTab(idx).BIC <= bicTab(bestIdx).BIC - 6.0
            bestIdx = idx;
        end
    end
    method = sprintf('bic_k%d', bicTab(bestIdx).K);
end
bicTab(bestIdx).selected = 1;
Kstar   = bicTab(bestIdx).K;
thStar  = allTh{bestIdx};
cenStar = allCen{bestIdx};
end

function s = local_assign_state(ratVal, th)
s = 1 + sum(ratVal >= th(:)');
end

function [nN, edges, adj] = local_prism_graph(K)
nN = 2 * K;
edges = zeros(0, 2);
for a = 1:(K - 1)
    for b = (a + 1):K
        edges(end + 1, :) = [a, b]; %#ok<AGROW>
        edges(end + 1, :) = [K + a, K + b]; %#ok<AGROW>
    end
end
for a = 1:K
    edges(end + 1, :) = [a, K + a]; %#ok<AGROW>
end
adj = zeros(nN);
for e = 1:size(edges, 1)
    adj(edges(e, 1), edges(e, 2)) = 1;
    adj(edges(e, 2), edges(e, 1)) = 1;
end
end

function Va = local_select_variational_bias(Vgrid, Pgrid, qLoc, klTol, rs)
J = zeros(numel(Vgrid), 1);
for g = 1:numel(Vgrid)
    p  = max(Pgrid(g, :), 0);
    nz = p > 1e-12;
    J(g) = sum(p(nz) .* log(p(nz) ./ max(qLoc(nz), 1e-6)));
end
cand = find(J <= min(J) + klTol);
Va   = Vgrid(cand(randi(rs, numel(cand))));
end
