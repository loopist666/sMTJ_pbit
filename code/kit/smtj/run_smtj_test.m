function result = run_smtj_test(cfg, plan, inst, simOverrides)
%RUN_SMTJ_TEST  Execute an sMTJ p-bit plan (check, hold, pcurve, gibbs segments) on the 4200A.
%
%   result = RUN_SMTJ_TEST(cfg, plan) runs a plan of SMTJ_PLANS. RUN_SMTJ is
%   the usual entry point: it sets the mode flags, the gates and the plan
%   ceiling, then analyses the run.
%   result = RUN_SMTJ_TEST(cfg, plan, inst, simOverrides) reuses an open
%   session (inst may be []) and, in simulator mode, passes simOverrides to
%   SMTJSIMDEVICE.
%
%   Every segment: SMU compliance set (configure_instruments, mode 'read', or
%   'dc' for the clamped +-2 V preps), ramp up from 0 V in steps of at most
%   plan.ramp_step_V with one reading per step, the segment itself, a direct
%   step to 0 V, then a 0 V rest sampled every 0.5 s.
%       check   kit CHECK_CONTACT (at comp_start_A), then a ladder; each
%               step's compliance is comp_factor x |V| / R(previous step),
%               at least comp_start_A, capped at plan.max_comp_A (and at
%               params.comp_max_A if given); any hit, R < short_ohm or
%               R > open_ohm stops
%       hold    readings back to back (or every sample_period_s) at V
%       pcurve  blocks: n_ref readings at V_ref (baseline B), then n_test at
%               V_ref + sign(V_ref) delta/1000 (delta > 0 raises |I|);
%               bit = (x_dec > B), x = sign(V_ref) I, x_dec = mean of the last
%               n_avg test readings; deltas in random order (plan seed);
%               online logistic fit P = 1 / (1 + exp(-(delta - d0) / w))
%       gibbs   calibration as pcurve, then sequential sweeps over the spins:
%               I_i = h_i + J(i,:) m, delta = clip(d0 + c 2 beta w I_i, +-dmax),
%               one block per update, m_i = 2 bit - 1. The spins share the
%               one cell in time (the other p-bits' outputs set its bias).
%               chop = true draws c = +-1 at random per block and inverts
%               the comparator output when c = -1, so P(bit) = 1 / (1 +
%               exp(-2 beta I_i)) either way while the noise of consecutive
%               blocks (correlated by the slow device noise) no longer acts
%               as a coupling between consecutive spins, and a d0 error
%               cancels to first order; chop = false: c = 1.
%               Recalibration every recal_every sweeps; an accepted one is
%               pooled with the earlier blocks (one fit gives the (w, d0) in
%               use) unless it differs by more than pool_z standard errors
%               (drift: restart from it). A first calibration with w outside
%               [w_min, w_max] or |d0| > d0_max skips the segment (not a
%               safety stop); such a recalibration is ignored.
%   Stop rules (every reading; plan.stop): kit abort; bad status bad_n times
%   in a row; compliance hit hit_n times in a row (not on clamped preps);
%   at V_set = 0 (rests): |I| > zero_A zero_n times in a row (the 0 V command
%   did not take effect); at |V| >= r_min_V: |R| < short_ohm short_n times,
%   R < 0 neg_n times, |R| > open_ohm for open_s; optional rule 7 (only if
%   plan.stop has drop_rel and drop_n): on hold segments with role prep,
%   write or reset, the median |R| of the first 5 hold readings is the
%   reference and |R| < (1 - drop_rel) x reference on drop_n readings in a
%   row stops (sudden fall of R during a preparation or write); elapsed
%   time > plan.budget_s. A stop steps to 0 V and ends the run with status
%   'aborted'.
%
%   Files in the run directory:
%       measurement_data.csv  one row per reading: sample_index, t_s,
%                             seg_index, seg_label, seg_kind, seg_role, phase
%                             (contact ramp step hold rest ref test), t_seg_s,
%                             V_set_V, I_A, R_ohm (V/I, signed), compliance_A,
%                             compliance_hit, status, delta_mV, block
%       smtj_decisions.csv    one row per p-bit decision: seg_index,
%                             seg_label, kind (cal gibbs), cal_index, block,
%                             sweep, spin, t_s, V_ref_V, delta_mV, input,
%                             baseline_A, xdec_A, bit, state_code,
%                             w_used_mV, d0_used_mV, chop (gibbs rows: the
%                             (w, d0) that set delta, cal_index = latest
%                             calibration in it, chop = c, bit = the spin
%                             bit, i.e. (xdec > B) inverted when c = -1;
%                             cal rows: chop = 1, bit = (xdec > B))
%       smtj_plan.mat, smtj_plan.txt   the plan as run
%       smtj_online.mat       per-segment online summary (after each segment)
%
%   See also RUN_SMTJ, SMTJ_PLANS, SMTJ_PLAN_CHECK, SMTJ_ANALYZE, SMTJSIMDEVICE.

if nargin < 3; inst = []; end
if nargin < 4 || isempty(simOverrides); simOverrides = struct(); end
plan = smtj_plan_check(plan, cfg);

[run, inst, guard, owns] = begin_measurement(cfg, ['smtj_' plan.name], inst); %#ok<ASGLU>
if inst.Simulate
    inst.Sim = SmtjSimDevice(simOverrides);
end
result = struct('test', 'smtj', 'plan', plan.name);
ctx = local_ctx(run, cfg, plan, inst);
local_save_plan(ctx);

if ~confirm_step(cfg, sprintf('sMTJ plan %s', plan.name), smtj_plan_text(plan))
    result.summary = local_summary(ctx);
    result = finish_measurement(run, cfg, inst, result, 'stopped_by_user', 'operator declined the plan');
    return;
end

try
    for k = 1:numel(plan.segs)
        if ctx.stop || inst.Aborted; break; end
        ctx = local_begin_seg(ctx, k);
        switch ctx.seg.kind
            case 'check'
                ctx = local_check(ctx);
            case 'hold'
                ctx = local_hold(ctx);
            case 'pcurve'
                ctx = local_pcurve(ctx);
            otherwise
                ctx = local_gibbs(ctx);
        end
        ctx = local_zero(ctx);
        if ~ctx.stop
            ctx = local_rest(ctx, ctx.seg.rest_after_s);
        end
        ctx = local_end_seg(ctx);
    end
catch err
    emergency_shutdown(inst, sprintf('run_smtj_test error: %s', err.message));
    try
        result.summary = local_summary(ctx);
        finish_measurement(run, cfg, inst, result, 'failed', err.message);
    catch
    end
    rethrow(err);
end

status = 'completed';
reason = '';
if ctx.stop || inst.Aborted
    status = 'aborted';
    reason = ctx.stopWhy;
    if isempty(reason); reason = inst.LastError; end
end
result.summary = local_summary(ctx);
result.online = ctx.online;
result.stop_kind = ctx.stopKind;
result = finish_measurement(run, cfg, inst, result, status, reason);
end

% ======================================================================== setup
function ctx = local_ctx(run, cfg, plan, inst)
ctx.run = run;
ctx.cfg = cfg;
ctx.cfgSeg = cfg;
ctx.plan = plan;
ctx.inst = inst;
if inst.Simulate
    ctx.clk = @() inst.Sim.now_s();          % simulated time: no real waiting
else
    t0 = tic;
    ctx.clk = @() toc(t0);
end
ctx.t0 = ctx.clk();
ctx.stop = false;
ctx.stopKind = '';
ctx.stopWhy = '';
ctx.stopSeg = 0;
ctx.nS = 0;
ctx.nS0 = 0;
ctx.nDec = 0;
ctx.k = 0;
ctx.seg = plan.segs(1);
ctx.tSeg0 = ctx.t0;
ctx.Vnow = 0;
ctx.vmax = 0;
ctx.comp = cfg.read.compliance;
ctx.nHit = 0;
ctx.nBad = 0;
ctx.nShort = 0;
ctx.nNeg = 0;
ctx.nZero = 0;
ctx.tOpen0 = NaN;
ctx.dropRef = NaN;
ctx.dropBuf = [];
ctx.nDrop = 0;
ctx.delta = 0;
ctx.block = 0;
ctx.inBlock = false;
ctx.calIndex = 0;
ctx.ema = struct('B', NaN, 't', NaN);
ctx.rs = RandStream('mt19937ar', 'Seed', plan.seed + 1);
ctx.dec_csv = fullfile(run.dir, 'smtj_decisions.csv');
ctx.segInfo = struct();
ctx.online = struct('index', {}, 'label', {}, 'kind', {}, 'role', {}, 'tag', {}, 'cycle', {}, ...
    'V', {}, 't_start_s', {}, 't_end_s', {}, 'n_samples', {}, 'stop', {}, 'info', {});
end

function local_save_plan(ctx)
plan = ctx.plan;
save(fullfile(ctx.run.dir, 'smtj_plan.mat'), 'plan');
fid = fopen(fullfile(ctx.run.dir, 'smtj_plan.txt'), 'w');
if fid < 0; return; end
c = onCleanup(@() fclose(fid));
L = smtj_plan_text(ctx.plan);
fprintf(fid, '%s\n', L{:});
end

function ctx = local_begin_seg(ctx, k)
ctx.k = k;
ctx.seg = ctx.plan.segs(k);
ctx.tSeg0 = ctx.clk();
ctx.nS0 = ctx.nS;
ctx.delta = 0;
ctx.inBlock = false;
ctx.segInfo = struct();
ctx.ema = struct('B', NaN, 't', NaN);
ctx.nHit = 0;
ctx.nBad = 0;
ctx.nShort = 0;
ctx.nNeg = 0;
ctx.nZero = 0;
ctx.tOpen0 = NaN;
ctx.dropRef = NaN;
ctx.dropBuf = [];
ctx.nDrop = 0;
s = ctx.seg;
fprintf('SMTJ seg %d/%d %s: %s %s, V %+.3f V, %s, t = %.1f s\n', k, numel(ctx.plan.segs), ...
    s.label, s.kind, s.role, s.V, local_amp(s.compliance_A), ctx.tSeg0 - ctx.t0);
log_message(ctx.run, 'INFO', 'smtj segment %d %s (%s, %s) V %+.3f V compliance %.4g A', k, s.label, ...
    s.kind, s.role, s.V, s.compliance_A);
if ~strcmp(s.kind, 'check')
    ctx = local_configure(ctx, s.compliance_A, s.allow_compliance);
end
end

function ctx = local_configure(ctx, comp, allow)
% Compliance and mode for what follows; only called at 0 V.
c = ctx.cfg;
c.read.compliance = comp;
c.dc.compliance = comp;
mode = 'read';
if allow; mode = 'dc'; end
configure_instruments(ctx.inst, c, mode);
ctx.cfgSeg = c;
ctx.comp = comp;
ctx.nHit = 0;
end

function ctx = local_end_seg(ctx)
s = ctx.seg;
why = '';
if ctx.stop && ctx.stopSeg == ctx.k; why = ctx.stopWhy; end
o = struct('index', ctx.k, 'label', s.label, 'kind', s.kind, 'role', s.role, 'tag', s.tag, ...
    'cycle', s.cycle, 'V', s.V, 't_start_s', ctx.tSeg0 - ctx.t0, 't_end_s', ctx.clk() - ctx.t0, ...
    'n_samples', ctx.nS - ctx.nS0, 'stop', why, 'info', ctx.segInfo);
ctx.online(end + 1) = o;
online = ctx.online;
save(fullfile(ctx.run.dir, 'smtj_online.mat'), 'online');
end

function s = local_summary(ctx)
% Scalars and strings only (FINISH_MEASUREMENT writes them to run_summary.txt).
s = struct('plan', ctx.plan.name, 'n_segments_planned', numel(ctx.plan.segs), ...
    'n_segments_done', numel(ctx.online), 'n_readings', ctx.nS, 'n_decisions', ctx.nDec, ...
    'max_abs_V', ctx.vmax, 'est_s', ctx.plan.est_s, 'budget_s', ctx.plan.budget_s, ...
    'stopped', double(ctx.stop), 'stop_kind', ctx.stopKind, 'stop_reason', ctx.stopWhy);
end

% ======================================================================== bias and readings
function ctx = local_set(ctx, V)
% SET_VOLTAGE (always sent, so every block has the same timing).
if ctx.stop; return; end
if abs(V) > ctx.plan.ceiling_V + 1e-9
    ctx = local_stop(ctx, 'safety', sprintf('refused %+.4f V above the plan ceiling %.3f V', V, ctx.plan.ceiling_V));
    return;
end
ok = set_voltage(ctx.inst, ctx.cfgSeg, V);
if ~ok
    if ctx.inst.Aborted
        ctx = local_stop(ctx, 'aborted', sprintf('set_voltage %+.4f V refused: %s', V, ctx.inst.LastError));
    else
        ctx = local_stop(ctx, 'dry_run', sprintf('set_voltage %+.4f V not applied (dry run)', V));
    end
    return;
end
ctx.Vnow = V;
ctx.vmax = max(ctx.vmax, abs(V));
end

function ctx = local_zero(ctx)
% Direct step to 0 V (also after a stop, unless the kit already shut down).
if ctx.inst.Aborted
    ctx.Vnow = 0;
    return;
end
if ctx.Vnow ~= 0 || ctx.inst.LastVoltage ~= 0
    ok = set_voltage(ctx.inst, ctx.cfgSeg, 0);
    if ok
        ctx.Vnow = 0;
    else
        ctx = local_stop(ctx, 'aborted', sprintf('set_voltage 0 V refused: %s', ctx.inst.LastError));
    end
end
end

function ctx = local_ramp(ctx, Vt)
% Ramp from the present bias to Vt in steps of at most ramp_step_V, one reading per step.
V0 = ctx.Vnow;
n = max(1, ceil(abs(Vt - V0) / ctx.plan.ramp_step_V - 1e-9));
for j = 1:n
    if ctx.stop; return; end
    V = V0 + (Vt - V0) * j / n;
    if j == n; V = Vt; end
    ctx = local_set(ctx, V);
    if ctx.stop; return; end
    ctx = local_sample(ctx, 'ramp');
end
end

function local_wait(ctx, dt)
if dt <= 0; return; end
if ctx.inst.Simulate
    ctx.inst.Sim.advance(dt, ctx.inst.LastVoltage);
else
    pause(dt);
end
end

function [ctx, smp] = local_sample(ctx, phase)
% One reading at the present bias, logged, then the stop rules.
inst = ctx.inst;
t0m = ctx.clk();
[iA, info] = measure_current(inst, ctx.cfgSeg, 1);
ts = ctx.clk();
if inst.Simulate && ts <= t0m                % a reading must take time
    inst.Sim.advance(inst.Sim.P.dt_read_s, inst.LastVoltage);
    ts = ctx.clk();
end
V = ctx.Vnow;
st = char(string(info.status));
hit = logical(info.compliance_hit);
R = NaN;
if abs(V) >= 0.005 && isfinite(iA)
    if iA ~= 0; R = V / iA; else; R = Inf; end
end
blk = NaN;
if ctx.inBlock; blk = ctx.block; end
ctx = local_row(ctx, phase, ts, V, iA, R, hit, st, blk);
smp = struct('t', ts - ctx.t0, 'I', iA, 'V', V, 'R', R, 'hit', hit, 'ok', strcmp(st, 'ok'), ...
    'phase', phase);
ctx = local_rules(ctx, smp, st);
end

function ctx = local_row(ctx, phase, ts, V, iA, R, hit, st, blk)
ctx.nS = ctx.nS + 1;
row = struct('sample_index', ctx.nS, 't_s', ts - ctx.t0, 'seg_index', ctx.k, ...
    'seg_label', ctx.seg.label, 'seg_kind', ctx.seg.kind, 'seg_role', ctx.seg.role, ...
    'phase', phase, 't_seg_s', ts - ctx.tSeg0, 'V_set_V', V, 'I_A', iA, 'R_ohm', R, ...
    'compliance_A', ctx.comp, 'compliance_hit', double(hit), 'status', st, ...
    'delta_mV', ctx.delta, 'block', blk);
append_measurement_row(ctx.run.data_csv, row);
end

function ctx = local_rules(ctx, smp, st)
p = ctx.plan.stop;
if strcmp(st, 'aborted') || ctx.inst.Aborted
    ctx = local_stop(ctx, 'aborted', sprintf('kit abort at %+.3f V: %s', smp.V, ctx.inst.LastError));
    return;
end
if ~strcmp(st, 'ok') || ~isfinite(smp.I)
    ctx.nBad = ctx.nBad + 1;
    if ctx.nBad >= p.bad_n
        ctx = local_stop(ctx, 'safety', sprintf('%d readings in a row with status %s at %+.3f V', ...
            ctx.nBad, st, smp.V));
    end
    return;
end
ctx.nBad = 0;
if smp.hit && ~ctx.seg.allow_compliance
    ctx.nHit = ctx.nHit + 1;
    if ctx.nHit >= p.hit_n
        ctx = local_stop(ctx, 'safety', sprintf('%d compliance hits in a row at %+.3f V (|I| = %.4g A, compliance %.4g A)', ...
            ctx.nHit, smp.V, abs(smp.I), ctx.comp));
        return;
    end
else
    ctx.nHit = 0;
end
% 0 V commanded: the only readings at V_set = 0 are the rests, so a current
% there means the 0 V command did not take effect (the kit cannot see an
% instrument error, docs/07_bring_up.md item I)
if smp.V == 0 && abs(smp.I) > p.zero_A
    ctx.nZero = ctx.nZero + 1;
    if ctx.nZero >= p.zero_n
        ctx = local_stop(ctx, 'safety', sprintf(['output not at 0 V: |I| = %.4g A > %g A at V_set = 0 on %d ' ...
            'readings in a row (0 V command not applied?)'], abs(smp.I), p.zero_A, ctx.nZero));
        return;
    end
else
    ctx.nZero = 0;
end
if abs(smp.V) >= p.r_min_V
    R = smp.R;
    if abs(R) < p.short_ohm
        ctx.nShort = ctx.nShort + 1;
        if ctx.nShort >= p.short_n
            ctx = local_stop(ctx, 'safety', sprintf('short: |R| = %.3g Ohm < %g Ohm on %d readings at %+.3f V', ...
                abs(R), p.short_ohm, ctx.nShort, smp.V));
            return;
        end
    else
        ctx.nShort = 0;
    end
    if R < 0
        ctx.nNeg = ctx.nNeg + 1;
        if ctx.nNeg >= p.neg_n
            ctx = local_stop(ctx, 'safety', sprintf('current against the bias (R = %.3g Ohm) on %d readings at %+.3f V', ...
                R, ctx.nNeg, smp.V));
            return;
        end
    else
        ctx.nNeg = 0;
    end
    if abs(R) > p.open_ohm
        if isnan(ctx.tOpen0)
            ctx.tOpen0 = smp.t;
        elseif smp.t - ctx.tOpen0 >= p.open_s
            ctx = local_stop(ctx, 'safety', sprintf('open: |R| > %g Ohm for %.1f s at %+.3f V (I = %.3g A)', ...
                p.open_ohm, smp.t - ctx.tOpen0, smp.V, smp.I));
            return;
        end
    else
        ctx.tOpen0 = NaN;
    end
    if isfield(p, 'drop_rel')
        ctx = local_drop(ctx, smp, p);
        if ctx.stop; return; end
    end
else
    ctx.tOpen0 = NaN;
end
if smp.t > ctx.plan.budget_s
    ctx = local_stop(ctx, 'budget', sprintf('time budget %.0f s reached', ctx.plan.budget_s));
end
end

function ctx = local_drop(ctx, smp, p)
% Rule 7: sudden fall of |R| at the bias of a prep, write or reset hold.
s = ctx.seg;
if ~strcmp(s.kind, 'hold') || ~any(strcmp(s.role, {'prep', 'write', 'reset'})) ...
        || ~strcmp(smp.phase, 'hold') || ~isfinite(smp.R)
    return;
end
r = abs(smp.R);
if isnan(ctx.dropRef)
    ctx.dropBuf(end + 1) = r;
    if numel(ctx.dropBuf) >= 5
        ctx.dropRef = median(ctx.dropBuf);
    end
    return;
end
if r < (1 - p.drop_rel) * ctx.dropRef
    ctx.nDrop = ctx.nDrop + 1;
    if ctx.nDrop >= p.drop_n
        ctx = local_stop(ctx, 'safety', sprintf(['resistance drop: |R| = %.4g Ohm below %.0f %% of the ' ...
            'reference %.4g Ohm (median of the first 5 hold readings) on %d readings in a row at %+.3f V'], ...
            r, 100 * (1 - p.drop_rel), ctx.dropRef, ctx.nDrop, smp.V));
    end
else
    ctx.nDrop = 0;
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

function ctx = local_stop(ctx, kind, why)
% The first stop wins.
if ctx.stop; return; end
ctx.stop = true;
ctx.stopKind = kind;
ctx.stopWhy = why;
ctx.stopSeg = ctx.k;
if strcmp(kind, 'budget'); lvl = 'WARN'; else; lvl = 'SAFETY'; end
log_message(ctx.run, lvl, 'smtj stop (%s) in segment %d %s: %s', kind, ctx.k, ctx.seg.label, why);
fprintf('SMTJ STOP (%s) in segment %d %s: %s\n', kind, ctx.k, ctx.seg.label, why);
end

function ctx = local_rest(ctx, dur)
% 0 V rest, one reading every 0.5 s.
if dur <= 0 || ctx.stop; return; end
ctx.delta = 0;
tEnd = ctx.clk() + dur;
while ~ctx.stop
    tn = ctx.clk();
    if tn >= tEnd; break; end
    ctx = local_sample(ctx, 'rest');
    t2 = ctx.clk();
    local_wait(ctx, min(0.5 - (t2 - tn), tEnd - t2));
end
end

% ======================================================================== segments
function ctx = local_check(ctx)
s = ctx.seg;
p = s.params;
st = ctx.plan.stop;
c = ctx.cfg;
c.read.compliance = p.comp_start_A;
c.dc.compliance = p.comp_start_A;
c.safety.contact_check.voltage = p.contact_V;
ctx.cfgSeg = c;
ctx.comp = p.comp_start_A;
try
    info = check_contact(ctx.inst, c);
catch ex
    if strcmp(ex.identifier, 'check_resistance_limit:SuspectedShort')
        ctx = local_stop(ctx, 'safety', ['contact check: ' ex.message]);
        return;
    end
    rethrow(ex);
end
ctx.Vnow = ctx.inst.LastVoltage;
I0 = local_field(info, 'current_A');
R0 = local_field(info, 'resistance_Ohm');
passed = isfield(info, 'passed') && info.passed;
stTxt = 'ok';
if ~passed; stTxt = char(string(info.verdict)); end
ctx = local_row(ctx, 'contact', ctx.clk(), p.contact_V, I0, R0, false, stTxt, NaN);
fprintf('SMTJ contact %+.3f V at %s: I = %.4g A, R = %.4g Ohm, %s\n', p.contact_V, ...
    local_amp(p.comp_start_A), I0, R0, char(string(info.verdict)));
ctx.segInfo.contact = struct('V', p.contact_V, 'I_A', I0, 'R_ohm', R0, 'verdict', char(string(info.verdict)));
if ctx.inst.Aborted
    ctx = local_stop(ctx, 'aborted', sprintf('kit abort during the contact check: %s', ctx.inst.LastError));
    return;
end
if ~passed
    msg = '';
    if isfield(info, 'message'); msg = char(string(info.message)); end
    ctx = local_stop(ctx, 'safety', sprintf('contact check %s at %+.3f V: I = %.3g A, R = %.3g Ohm. %s', ...
        char(string(info.verdict)), p.contact_V, I0, R0, msg));
    return;
end

Rprev = abs(R0);
lad = struct('V', {}, 'comp_A', {}, 'R_med_ohm', {}, 'I_med_A', {}, 'n', {}, 'hits', {});
for v = p.biases_V
    if ctx.stop; break; end
    comp = min(ctx.plan.max_comp_A, max(p.comp_start_A, p.comp_factor * abs(v) / Rprev));
    if isfield(p, 'comp_max_A'); comp = min(comp, p.comp_max_A); end
    ctx = local_configure(ctx, comp, false);
    ctx = local_ramp(ctx, v);
    I = NaN(p.n_samples, 1);
    hits = 0;
    for j = 1:p.n_samples
        if ctx.stop; break; end
        [ctx, smp] = local_sample(ctx, 'step');
        I(j) = smp.I;
        hits = hits + smp.hit;
    end
    ctx = local_zero(ctx);
    if ctx.stop; break; end
    Rm = median(v ./ I, 'omitnan');
    lad(end + 1) = struct('V', v, 'comp_A', comp, 'R_med_ohm', Rm, 'I_med_A', median(I, 'omitnan'), ...
        'n', nnz(isfinite(I)), 'hits', hits); %#ok<AGROW>
    fprintf('SMTJ ladder %+.3f V: compliance %.4g A, R_med %.4g Ohm, I_med %.4g A, hits %d\n', v, comp, ...
        Rm, median(I, 'omitnan'), hits);
    if hits > 0
        ctx = local_stop(ctx, 'safety', sprintf('ladder %+.3f V: %d compliance hit(s) at %.4g A (expected |I| %.3g A)', ...
            v, hits, comp, abs(v) / Rprev));
        break;
    end
    if ~(Rm >= st.short_ohm)
        ctx = local_stop(ctx, 'safety', sprintf('ladder %+.3f V: R_med = %.3g Ohm below %g Ohm (or against the bias)', ...
            v, Rm, st.short_ohm));
        break;
    end
    if Rm > st.open_ohm
        ctx = local_stop(ctx, 'safety', sprintf('ladder %+.3f V: R_med = %.3g Ohm above %g Ohm (open)', ...
            v, Rm, st.open_ohm));
        break;
    end
    if abs(Rm - Rprev) / Rprev > p.change_warn
        log_message(ctx.run, 'WARN', 'smtj ladder %+.3f V: R changed by %.0f %% (%.3g -> %.3g Ohm)', v, ...
            100 * abs(Rm - Rprev) / Rprev, Rprev, Rm);
    end
    Rprev = Rm;
end
ctx.segInfo.ladder = lad;
end

function ctx = local_hold(ctx)
s = ctx.seg;
ctx = local_ramp(ctx, s.V);
if ctx.stop; return; end
tH0 = ctx.clk();
cap = ceil(s.duration_s / 0.05) + 16;
t = NaN(cap, 1);
I = NaN(cap, 1);
hit = false(cap, 1);
n = 0;
tNext = tH0;
while ~ctx.stop
    tn = ctx.clk();
    if tn - tH0 >= s.duration_s; break; end
    if s.sample_period_s > 0 && tn < tNext
        local_wait(ctx, min(tNext - tn, tH0 + s.duration_s - tn));
        continue;
    end
    [ctx, smp] = local_sample(ctx, 'hold');
    n = n + 1;
    if n > cap
        t(end + cap) = NaN;
        I(end + cap) = NaN;
        hit(end + cap) = false;
        cap = numel(t);
    end
    t(n) = smp.t - (tH0 - ctx.t0);
    I(n) = smp.I;
    hit(n) = smp.hit;
    if s.sample_period_s > 0; tNext = tNext + s.sample_period_s; end
end
t = t(1:n);
I = I(1:n);
win = local_window(s.role);
m = smtj_trace_metrics(t, abs(I), win);
ctx.segInfo = struct('n', n, 'window', [m.t_lo m.t_hi], 'mean_abs_I_A', m.mean_A, ...
    'sigma_resid_A', m.sigma_resid_A, 'std_A', m.std_A, 'ac1_resid', m.ac1_resid, ...
    'drift_A_per_s', m.drift_A_per_s, 'hit_frac', mean(hit(1:n)), 'R_med_ohm', median(s.V ./ I, 'omitnan'));
fprintf('SMTJ hold %s: %+.3f V, %d readings, mean|I| %s, sigma_resid %s, R_med %.4g Ohm, hits %d\n', ...
    s.label, s.V, n, local_amp(m.mean_A), local_amp(m.sigma_resid_A), ctx.segInfo.R_med_ohm, nnz(hit(1:n)));
end

function w = local_window(role)
ref = smtj_reference();
switch role
    case 'read_long'
        w = ref.window_long_s;
    case 'read_short'
        w = ref.window_short_s;
    otherwise
        w = ref.window_other_s;
end
end

function ctx = local_pcurve(ctx)
s = ctx.seg;
p = s.params;
ctx = local_ramp(ctx, s.V);
ctx = local_settle(ctx, p);
[ctx, cal] = local_calibrate(ctx, p, p.delta_mV, p.n_rep);
ctx.segInfo = struct('cal', cal);
end

function ctx = local_settle(ctx, p)
% settle_s at V_ref (phase 'ref', outside any block); seeds the EMA baseline.
if ctx.stop || p.settle_s <= 0; return; end
pol = sign(ctx.seg.V);
tEnd = ctx.clk() + p.settle_s;
while ~ctx.stop && ctx.clk() < tEnd
    [ctx, smp] = local_sample(ctx, 'ref');
    ctx = local_ema(ctx, smp.t, pol * smp.I, p.tau_B_s);
end
end

function ctx = local_ema(ctx, t, x, tau)
if ~isfinite(x); return; end
if ~isfinite(ctx.ema.B)
    ctx.ema.B = x;
else
    ctx.ema.B = ctx.ema.B + (1 - exp(-(t - ctx.ema.t) / tau)) * (x - ctx.ema.B);
end
ctx.ema.t = t;
end

function [ctx, B, xdec] = local_block(ctx, p, d)
% n_ref readings at V_ref, then n_test at V_ref + sign(V_ref) d / 1000.
Vref = ctx.seg.V;
pol = sign(Vref);
B = NaN;
xdec = NaN;
if ctx.stop; return; end
ctx.block = ctx.block + 1;
ctx.inBlock = true;
ctx.delta = 0;
ctx = local_set(ctx, Vref);
xr = NaN(p.n_ref, 1);
for j = 1:p.n_ref
    if ctx.stop; break; end
    [ctx, smp] = local_sample(ctx, 'ref');
    xr(j) = pol * smp.I;
    ctx = local_ema(ctx, smp.t, xr(j), p.tau_B_s);
end
if strcmp(p.baseline, 'ema')
    B = ctx.ema.B;
else
    B = mean(xr, 'omitnan');
end
xt = NaN(p.n_test, 1);
if ~ctx.stop
    ctx.delta = d;
    ctx = local_set(ctx, Vref + pol * d / 1000);
    for j = 1:p.n_test
        if ctx.stop; break; end
        [ctx, smp] = local_sample(ctx, 'test');
        xt(j) = pol * smp.I;
    end
end
ctx.delta = 0;
ctx.inBlock = false;
xdec = mean(xt(end - p.n_avg + 1:end));
end

function [ctx, cal, D, Y] = local_calibrate(ctx, p, deltas, nRep)
% Randomized P(bit | delta) blocks and the online logistic fit (D, Y: the blocks).
ctx.calIndex = ctx.calIndex + 1;
nd = numel(deltas);
order = zeros(1, nd * nRep);
for r = 1:nRep
    order((r - 1) * nd + (1:nd)) = deltas(randperm(ctx.rs, nd));
end
D = NaN(numel(order), 1);
Y = NaN(numel(order), 1);
G = NaN(numel(order), 1);
for j = 1:numel(order)
    if ctx.stop; break; end
    [ctx, B, xdec] = local_block(ctx, p, order(j));
    if ~isfinite(xdec) || ~isfinite(B); continue; end
    bit = double(xdec > B);
    ctx = local_decision(ctx, 'cal', NaN, NaN, order(j), NaN, B, xdec, bit, NaN, ctx.calIndex, NaN, NaN, 1);
    D(j) = order(j);
    Y(j) = bit;
    G(j) = xdec - B;
end
fit = smtj_logit_fit(D, Y);
k = isfinite(D) & isfinite(G);
gain = NaN;
if nnz(k) > 2 && numel(unique(D(k))) > 1
    pc = polyfit(D(k), G(k), 1);
    gain = pc(1);
end
cal = struct('index', ctx.calIndex, 'ok', fit.ok, 'w_mV', fit.w, 'd0_mV', fit.d0, 'se_w_mV', fit.se_w, ...
    'se_d0_mV', fit.se_d0, 'separable', fit.separable, 'gain_A_per_mV', gain, 'n', nnz(isfinite(Y)), ...
    'p_at_0', mean(Y(D == 0), 'omitnan'));
sepTxt = '';
if fit.separable; sepTxt = ' (separable: deterministic at this delta grid)'; end
fprintf('SMTJ cal %d %s: w %.3g mV (se %.2g), d0 %+.3g mV, gain %.3g uA/mV, P(0) %.2f, n %d%s\n', ...
    cal.index, ctx.seg.label, cal.w_mV, cal.se_w_mV, cal.d0_mV, 1e6 * gain, cal.p_at_0, cal.n, sepTxt);
log_message(ctx.run, 'INFO', 'smtj cal %d %s: ok %d w %.4g mV d0 %+.4g mV gain %.4g A/mV n %d separable %d', ...
    cal.index, ctx.seg.label, cal.ok, cal.w_mV, cal.d0_mV, gain, cal.n, cal.separable);
end

function [ok, why] = local_cal_ok(cal, p)
ok = false;
why = '';
if ~cal.ok
    why = 'logistic fit failed';
elseif cal.separable
    why = sprintf('bits separated by delta (w %.3g mV is not a measured width)', cal.w_mV);
elseif cal.w_mV < p.w_min_mV || cal.w_mV > p.w_max_mV
    why = sprintf('w = %.3g mV outside [%g, %g] mV', cal.w_mV, p.w_min_mV, p.w_max_mV);
elseif abs(cal.d0_mV) > p.d0_max_mV
    why = sprintf('|d0| = %.3g mV above %g mV', abs(cal.d0_mV), p.d0_max_mV);
else
    ok = true;
end
end

function ctx = local_gibbs(ctx)
s = ctx.seg;
p = s.params;
ctx = local_ramp(ctx, s.V);
ctx = local_settle(ctx, p);
[ctx, cal, poolD, poolY] = local_calibrate(ctx, p, p.cal_delta_mV, p.cal_n_rep);
cals = cal;
if ctx.stop
    ctx.segInfo = struct('skipped', false, 'skip_reason', '', 'cals', cals, 'states', []);
    return;
end
[okc, why] = local_cal_ok(cal, p);
if ~okc
    ctx.segInfo = struct('skipped', true, 'skip_reason', why, 'cals', cals, 'states', []);
    log_message(ctx.run, 'WARN', 'smtj gibbs %s skipped: %s', s.label, why);
    fprintf('SMTJ gibbs %s SKIPPED: %s\n', s.label, why);
    return;
end
use = cal;                 % (w, d0) in use: pooled accepted calibrations
J = p.J;
h = p.h(:)';
n = numel(h);
m = 2 * double(rand(ctx.rs, 1, n) > 0.5) - 1;
code = sum((m + 1) / 2 .* 2 .^ (0:n - 1));
states = NaN(p.sweeps, 1);
for sw = 1:p.sweeps
    if ctx.stop; break; end
    if p.recal_every > 0 && sw > 1 && mod(sw - 1, p.recal_every) == 0
        [ctx, c2, D2, Y2] = local_calibrate(ctx, p, p.cal_delta_mV, p.recal_n_rep);
        cals(end + 1) = c2; %#ok<AGROW>
        [ok2, why2] = local_cal_ok(c2, p);
        if ok2
            [use, poolD, poolY, how] = local_pool(use, poolD, poolY, c2, D2, Y2, p);
            fprintf('SMTJ gibbs %s: recalibration %d %s -> w %.3g mV, d0 %+.3g mV in use\n', ...
                s.label, c2.index, how, use.w_mV, use.d0_mV);
            log_message(ctx.run, 'INFO', 'smtj gibbs %s: recalibration %d %s; w %.4g mV d0 %+.4g mV in use', ...
                s.label, c2.index, how, use.w_mV, use.d0_mV);
        else
            log_message(ctx.run, 'WARN', 'smtj gibbs %s: recalibration %d rejected (%s); keeping w %.4g mV d0 %+.4g mV', ...
                s.label, c2.index, why2, use.w_mV, use.d0_mV);
        end
        if ctx.stop; break; end
    end
    for i = 1:n
        if ctx.stop; break; end
        in = h(i) + J(i, :) * m';
        c = 1;
        if p.chop; c = 2 * double(rand(ctx.rs) > 0.5) - 1; end
        d = min(max(use.d0_mV + c * 2 * p.beta * use.w_mV * in, -p.dmax_mV), p.dmax_mV);
        [ctx, B, xdec] = local_block(ctx, p, d);
        if ~isfinite(xdec) || ~isfinite(B); break; end
        bit = xor(xdec > B, c < 0);           % a chopped block inverts the comparator output
        m(i) = 2 * double(bit) - 1;
        code = sum((m + 1) / 2 .* 2 .^ (0:n - 1));
        ctx = local_decision(ctx, 'gibbs', sw, i, d, in, B, xdec, double(bit), code, use.index, ...
            use.w_mV, use.d0_mV, c);
    end
    if ~ctx.stop; states(sw) = code; end
end
done = states(isfinite(states));
info = struct('skipped', false, 'skip_reason', '', 'cals', cals, 'states', done);
if ~isempty(done)
    P = smtj_ising_exact(J, h, p.beta);
    keep = done(floor(0.1 * numel(done)) + 1:end);
    emp = accumarray(keep + 1, 1, [2^n 1]) / numel(keep);
    info.tvd = 0.5 * sum(abs(emp - P));
    info.emp = emp;
    info.boltzmann = P;
    fprintf('SMTJ gibbs %s: %d sweeps, TVD %.3f vs Boltzmann (beta %.2g), w %.3g mV, d0 %+.3g mV\n', ...
        s.label, numel(done), info.tvd, p.beta, use.w_mV, use.d0_mV);
end
ctx.segInfo = info;
end

function [use, D, Y, how] = local_pool(use, D, Y, c2, D2, Y2, p)
% Pool an accepted recalibration with the blocks behind the (w, d0) in use
% (one logistic fit of all of them), unless the recalibration alone differs
% from it by more than pool_z standard errors in w or d0 (drift): then
% restart from the recalibration. A short recalibration alone scatters w by
% 20-50 %, and delta = 2 beta w I turns that into beta_eff = beta w / w_true.
% pool_z = 0 always restarts (latest calibration only).
zd = abs(c2.d0_mV - use.d0_mV) / hypot(c2.se_d0_mV, use.se_d0_mV);
zw = abs(c2.w_mV - use.w_mV) / hypot(c2.se_w_mV, use.se_w_mV);
if ~(zd <= p.pool_z && zw <= p.pool_z)          % NaN restarts too
    use = c2;
    D = D2;
    Y = Y2;
    how = sprintf('restart (z_d0 %.1f, z_w %.1f, pool_z %g)', zd, zw, p.pool_z);
    return;
end
fit = smtj_logit_fit([D; D2], [Y; Y2]);
if fit.ok && ~fit.separable && fit.w >= p.w_min_mV && fit.w <= p.w_max_mV && abs(fit.d0) <= p.d0_max_mV
    use = c2;
    use.w_mV = fit.w;
    use.d0_mV = fit.d0;
    use.se_w_mV = fit.se_w;
    use.se_d0_mV = fit.se_d0;
    use.n = fit.n;
    D = [D; D2];
    Y = [Y; Y2];
    how = sprintf('pooled, n %d (z_d0 %.1f, z_w %.1f)', fit.n, zd, zw);
else
    use = c2;
    D = D2;
    Y = Y2;
    how = 'restart (pooled fit not usable)';
end
end

function ctx = local_decision(ctx, kind, sweep, spin, d, in, B, xdec, bit, code, calIdx, wUse, d0Use, chop)
row = struct('seg_index', ctx.k, 'seg_label', ctx.seg.label, 'kind', kind, 'cal_index', calIdx, ...
    'block', ctx.block, 'sweep', sweep, 'spin', spin, 't_s', ctx.clk() - ctx.t0, 'V_ref_V', ctx.seg.V, ...
    'delta_mV', d, 'input', in, 'baseline_A', B, 'xdec_A', xdec, 'bit', bit, 'state_code', code, ...
    'w_used_mV', wUse, 'd0_used_mV', d0Use, 'chop', chop);
append_measurement_row(ctx.dec_csv, row);
ctx.nDec = ctx.nDec + 1;
end

function v = local_field(s, f)
v = NaN;
if isfield(s, f) && isnumeric(s.(f)) && isscalar(s.(f)); v = double(s.(f)); end
end
