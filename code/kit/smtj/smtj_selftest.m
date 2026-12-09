function res = smtj_selftest(opts)
%SMTJ_SELFTEST  Simulator regression checks of the sMTJ p-bit kit (never touches the 4200A).
%
%   res = SMTJ_SELFTEST() runs every check; res = SMTJ_SELFTEST(opts) with
%       only   cell array of check names to run (default: all)
%       plots  true; false = SMTJ_ANALYZE skips its PNG plots
%       keep   false; true = keep the temporary simulator folders
%   Prints "SMTJ SELFTEST PASS|FAIL <name>: <detail>" per check and a TOTAL
%   line; returns res (name, passed, detail, seconds, dirs) per check. Called
%   without an output, a failed check ends in an error (nonzero -batch exit).
%   The folders of failed checks are always kept and printed.
%
%   Checks (on SMTJSIMDEVICE or without any instrument):
%       units     SMTJ_SEG, SMTJSIMDEVICE (incl. 0 V readings and the 'stuck'
%                 fault), SMTJ_LOGIT_FIT, SMTJ_ISING_EXACT
%       plans     every named plan (full and quick) passes SMTJ_PLAN_CHECK
%                 and prints with SMTJ_PLAN_TEXT; full-plan estimates listed
%       rejects   SMTJ_PLAN_CHECK refusals (ceiling above 5 V or the plan,
%                 compliance above 105 mA, compliance allowed on a read or a
%                 +-1.5 V prep, duplicate labels, ramp step, stop rules incl.
%                 the 0 V current rule, delta above dmax, asymmetric J, Gibbs
%                 pool_z and chop, durations) and RUN_SMTJ refusals that come before
%                 any instrument use (quick plan, simulator overrides or
%                 closed gates in 'real' mode, a plan above the device ceiling
%                 or compliance above 0.8 x the abort limit)
%       stage     stage_check: contact ok, 12 ladder steps, no hit, no stop
%       conform   conform_small (quick): CONFORMS
%       noswitch  conform_small (quick) on a cell that never switches: NOT
%       faults    short, hard_short, open, compliance at the contact check and
%                 in the middle of a -1 V read: STOP soon after every fault;
%                 'stuck' (0 V commands lost from 20 s on): STOP by the 0 V
%                 current rule in the first rest, <= 2 s after it starts
%       budget    readings 12 x slower than planned: stop at the time budget
%       pcurve    prob_small: active-branch w in [1.5, 6] mV and gain in
%                 [45, 65] uA/mV; quiet branch separable or w < 1 mV
%       mlw       mlw_small (quick): P(switch) 1 at +-1.5 V and 0 at +-0.75 V,
%                 >= 2 distinguishable levels
%       ising     ising_small: no skipped segment, TVD <= max(0.25, 2 x the
%                 ideal-sampler p95), beta_eff within 40 % of beta where it
%                 is estimable (always required for ferro2); Gibbs blocks
%                 chopped (chop = +-1, 30-70 % chopped, spin bit = (x_dec > B)
%                 inverted on chopped blocks)
%
%   Usage (MATLAB -batch from the kit root):
%       setup_paths('zhengliang_lin'); smtj_selftest
%
%   See also RUN_SMTJ, RUN_SMTJ_TEST, SMTJ_ANALYZE, SMTJSIMDEVICE.

if nargin < 1 || isempty(opts); opts = struct(); end
o = struct('only', {{}}, 'plots', true, 'keep', false);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_selftest:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
checks = struct('units', @local_units, 'plans', @local_plans, 'rejects', @local_rejects, ...
    'stage', @local_stage, 'conform', @local_conform, 'noswitch', @local_noswitch, ...
    'faults', @local_faults, 'budget', @local_budget, 'pcurve', @local_pcurve, 'mlw', @local_mlw, ...
    'ising', @local_ising);
names = fieldnames(checks)';
if ~isempty(o.only)
    bad = setdiff(o.only, names);
    if ~isempty(bad)
        error('smtj_selftest:UnknownCheck', 'Unknown check(s): %s.', strjoin(bad, ', '));
    end
    names = names(ismember(names, o.only));
end

cfgFcn = @device_018S_R4C4_smtj;
res = struct('name', {}, 'passed', {}, 'detail', {}, 'seconds', {}, 'dirs', {});
tAll = tic;
fprintf('SMTJ SELFTEST start %s: %s\n', char(datetime('now')), strjoin(names, ', '));
for k = 1:numel(names)
    t0 = tic;
    dirs = {};
    try
        [ok, detail, dirs] = checks.(names{k})(cfgFcn, o);
    catch ex
        ok = false;
        detail = sprintf('error %s: %s', ex.identifier, ex.message);
        fprintf('%s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
    sec = toc(t0);
    res(end + 1) = struct('name', names{k}, 'passed', ok, 'detail', detail, 'seconds', sec, 'dirs', {dirs}); %#ok<AGROW>
    word = 'PASS';
    if ~ok; word = 'FAIL'; end
    fprintf('SMTJ SELFTEST %s %s: %s (%.1f s)\n', word, names{k}, detail, sec);
    for j = 1:numel(dirs)
        if ok && ~o.keep
            if isfolder(dirs{j}); rmdir(dirs{j}, 's'); end
        else
            fprintf('SMTJ SELFTEST   kept %s\n', dirs{j});
        end
    end
end
nf = nnz(~[res.passed]);
fprintf('SMTJ SELFTEST TOTAL %d passed, %d failed (%.0f s)\n', numel(res) - nf, nf, toc(tAll));
if nargout == 0
    if nf > 0
        error('smtj_selftest:Failed', '%d check(s) failed: %s.', nf, strjoin({res(~[res.passed]).name}, ', '));
    end
    clear res
end
end

% ======================================================================== checks
function [ok, detail, dirs] = local_units(~, ~)
dirs = {};
f = {};
% segments
f = local_expect_error(f, 'seg bad kind', @() smtj_seg('ramp', 'a1'), 'smtj_seg:BadKind');
f = local_expect_error(f, 'seg bad label', @() smtj_seg('hold', '1a'), 'smtj_seg:BadLabel');
f = local_expect_error(f, 'seg unknown field', @() smtj_seg('hold', 'a1', 'volts', 1), 'smtj_seg:UnknownField');
f = local_expect_error(f, 'unknown plan', @() smtj_plans('nope'), 'smtj_plans:UnknownPlan');
% simulator
f = local_expect_error(f, 'sim unknown parameter', @() SmtjSimDevice(struct('G', 1)), ...
    'SmtjSimDevice:UnknownParameter');
f = local_expect_error(f, 'sim bad fault', @() SmtjSimDevice(struct('fault', 'melt')), 'SmtjSimDevice:BadFault');
s = SmtjSimDevice();
I0 = s.Idet(-1);
f = local_req(f, abs(I0 + 0.0308) < 1e-12, sprintf('sim Idet(-1 V) = %.5g A in the active branch (expected -0.0308)', I0));
s.advance(5, 1.5);
Sq = s.W;
f = local_req(f, Sq > 0.95, sprintf('sim +1.5 V for 5 s gives S = %.3f (expected > 0.95)', Sq));
s.advance(5, -1.5);
Sa = s.W;
f = local_req(f, Sa < 0.05, sprintf('sim -1.5 V for 5 s gives S = %.3f (expected < 0.05)', Sa));
s.reset(1);
s.advance(150, -1.0);
Sr = s.W;
f = local_req(f, Sr > 0.98, sprintf('sim -1 V read of 150 s moves the quiet state to S = %.3f (expected > 0.98)', Sr));
t = s.now_s();
s.readCurrent(-1, 0.105);
dt = s.now_s() - t;
f = local_req(f, abs(dt - 0.08) < 1e-9, sprintf('sim reading advanced the clock by %.3g s (expected 0.08 s)', dt));
c = SmtjSimDevice(struct('fault', 'compliance'));
[I, hit] = c.readCurrent(-1, 0.105);
f = local_req(f, hit && abs(abs(I) - 0.105) < 1e-12, sprintf('sim compliance fault: I = %.4g A, hit %d', I, hit));
z = SmtjSimDevice();
Iz = z.readCurrent(0, 0.105);
f = local_req(f, abs(Iz) < 1e-6, sprintf('sim reading at 0 V gives %.3g A (expected < 1 uA)', Iz));
k = SmtjSimDevice(struct('fault', 'stuck'));
k.readCurrent(-1, 0.105);
Ik = k.readCurrent(0, 0.105);
f = local_req(f, abs(Ik) > 0.02, sprintf(['sim stuck fault: 0 V reading after -1 V gives %.3g A (expected ' ...
    'the -1 V current)'], Ik));
% logistic fit
rs = RandStream('mt19937ar', 'Seed', 7);
d = repmat([-12 -8 -4 -2 0 2 4 8 12]', 300, 1);
y = rand(rs, size(d)) < 1 ./ (1 + exp(-(d - 1.5) / 3));
fit = smtj_logit_fit(d, y);
f = local_req(f, fit.ok && abs(fit.w - 3) < 0.5 && abs(fit.d0 - 1.5) < 0.5 && ~fit.separable, ...
    sprintf('logistic fit w %.3g mV d0 %.3g mV separable %d (true 3 and 1.5 mV)', fit.w, fit.d0, fit.separable));
fs = smtj_logit_fit([-2 -1 0 0 1 2], [0 0 0 1 1 1]);
f = local_req(f, fs.separable, 'logistic fit does not flag quasi-separated bits');
% exact Ising law of the AND gate
[P, ~, E] = smtj_ising_exact([0 -1 2; -1 0 2; 2 2 0], [1 1 -2], 1);
gs = find(E <= min(E) + 1e-9)' - 1;
pg = sum(P(gs + 1));
f = local_req(f, isequal(gs, [0 1 2 7]) && abs(pg - 0.9864) < 1e-3, ...
    sprintf('AND ground states %s with P %.4f (expected [0 1 2 7] and 0.9864)', mat2str(gs), pg));
[ok, detail] = local_result(f, sprintf(['segments, plans, simulator (S %.3f after +1.5 V, %.3f after -1.5 V, ' ...
    '%.3f after a 150 s read; 0 V reading %.2g A, stuck %.1f mA), logistic fit (w %.2f, d0 %.2f mV), AND law ' ...
    'P(ground) %.4f'], Sq, Sa, Sr, Iz, 1e3 * Ik, fit.w, fit.d0, pg));
end

function [ok, detail, dirs] = local_plans(cfgFcn, ~)
dirs = {};
dev = cfgFcn();
f = {};
txt = {};
names = smtj_plans('list');
for k = 1:numel(names)
    for q = [false true]
        p = smtj_plans(names{k}, struct('quick', q));
        c = dev;
        c.safety.max_abs_voltage = p.ceiling_V;
        try
            p = smtj_plan_check(p, c);
            L = smtj_plan_text(p);
            if ~iscell(L) || isempty(L) || ~all(cellfun(@ischar, L))
                f{end + 1} = sprintf('%s: SMTJ_PLAN_TEXT returned no lines', p.name); %#ok<AGROW>
            end
            vm = max(abs([p.segs.V]));
            if vm > p.ceiling_V
                f{end + 1} = sprintf('%s: segment bias %.3f V above the ceiling', p.name, vm); %#ok<AGROW>
            end
            if ~q
                txt{end + 1} = sprintf('%s %.1f min', p.name, p.est_s / 60); %#ok<AGROW>
            end
        catch ex
            f{end + 1} = sprintf('%s: %s', p.name, ex.message); %#ok<AGROW>
        end
    end
end
[ok, detail] = local_result(f, sprintf('%d plans x (full, quick) pass; estimates: %s', numel(names), ...
    strjoin(txt, ', ')));
end

function [ok, detail, dirs] = local_rejects(cfgFcn, ~)
dirs = {};
dev = cfgFcn();
c = dev;                                    % device ceiling 5 V
f = {};
id = 'smtj_plan_check:';
base = smtj_plans('conform_small');         % check, prep+, read_short, read_long, prep-, ...
seg = {base.segs.role};
iPrep = find(strcmp(seg, 'prep'), 1);
iRead = find(strcmp(seg, 'read_short'), 1);
iLong = find(strcmp(seg, 'read_long'), 1);

p = base; p.ceiling_V = 5.5;
f = local_expect_error(f, 'ceiling 5.5 V', @() smtj_plan_check(p, c), [id 'Ceiling']);
c2 = c; c2.safety.max_abs_voltage = 1.0;
f = local_expect_error(f, 'ceiling above cfg', @() smtj_plan_check(base, c2), [id 'Ceiling']);
p = base; p.max_comp_A = 0.12;
f = local_expect_error(f, 'max compliance 120 mA', @() smtj_plan_check(p, c), [id 'Compliance']);
p = base; p.segs(iRead).compliance_A = 0.11;
f = local_expect_error(f, 'segment compliance 110 mA', @() smtj_plan_check(p, c), [id 'Compliance']);
p = base; p.segs(iRead).allow_compliance = true;
f = local_expect_error(f, 'compliance allowed on a read', @() smtj_plan_check(p, c), [id 'Compliance']);
p = base; p.segs(iPrep).allow_compliance = true;
f = local_expect_error(f, 'compliance allowed on a 1.5 V prep', @() smtj_plan_check(p, c), [id 'Compliance']);
p = base; p.segs(iLong).label = p.segs(iRead).label;
f = local_expect_error(f, 'duplicate labels', @() smtj_plan_check(p, c), [id 'Labels']);
p = base; p.segs(iPrep).V = 1.6;
f = local_expect_error(f, 'prep above the plan ceiling', @() smtj_plan_check(p, c), [id 'Voltage']);
p = base; p.ramp_step_V = 0.2;
f = local_expect_error(f, 'ramp step 0.2 V', @() smtj_plan_check(p, c), [id 'Ramp']);
p = base; p.stop.short_ohm = 5;
f = local_expect_error(f, 'short threshold below min_resistance', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.stop.hit_n = 0;
f = local_expect_error(f, 'hit count 0', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.stop.zero_A = 0.02;
f = local_expect_error(f, '0 V current threshold 20 mA', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.stop = rmfield(p.stop, 'zero_n');
f = local_expect_error(f, 'stop rule zero_n missing', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.segs(iPrep).duration_s = 4000;
f = local_expect_error(f, 'hold of 4000 s', @() smtj_plan_check(p, c), [id 'Timing']);
p = base;
for k = find(strcmp({p.segs.kind}, 'hold')); p.segs(k).duration_s = 3600; end
f = local_expect_error(f, 'plan longer than 0.9 x max_test_duration', @() smtj_plan_check(p, c), [id 'Duration']);
pc = smtj_plans('prob_small');
iPc = find(strcmp({pc.segs.kind}, 'pcurve'), 1);
p = pc; p.segs(iPc).params.delta_mV = [-70 0 70];
f = local_expect_error(f, 'delta 70 mV above dmax', @() smtj_plan_check(p, c), [id 'Delta']);
p = pc; p.dmax_mV = 150;
f = local_expect_error(f, 'dmax 150 mV', @() smtj_plan_check(p, c), [id 'Delta']);
gb = smtj_plans('ising_small');
iG = find(strcmp({gb.segs.kind}, 'gibbs'), 1);
p = gb; p.segs(iG).params.J = [0 1; 0.5 0];
f = local_expect_error(f, 'asymmetric J', @() smtj_plan_check(p, c), [id 'Gibbs']);
p = gb; p.segs(iG).params.dmax_mV = 80;
f = local_expect_error(f, 'Gibbs dmax above the plan dmax', @() smtj_plan_check(p, c), [id 'Delta']);
p = gb; p.segs(iG).params.pool_z = -1;
f = local_expect_error(f, 'Gibbs pool_z -1', @() smtj_plan_check(p, c), [id 'Gibbs']);
p = gb; p.segs(iG).params.chop = 'yes';
f = local_expect_error(f, 'Gibbs chop ''yes''', @() smtj_plan_check(p, c), [id 'Gibbs']);

% RUN_SMTJ refusals before any instrument use
f = local_expect_error(f, 'quick plan in real mode', ...
    @() run_smtj(cfgFcn, 'real', 'conform_small', struct(), struct('quick', true)), 'run_smtj:QuickReal');
f = local_expect_error(f, 'simulator overrides in real mode', ...
    @() run_smtj(cfgFcn, 'real', 'conform_small', struct('fault', 'open')), 'run_smtj:BadOverrides');
f = local_expect_error(f, 'closed gates in real mode', ...
    @() run_smtj(@local_closed_cfg, 'real', 'stage_check'), 'run_smtj:GatesClosed');
f = local_expect_error(f, 'plan above the device ceiling', ...
    @() run_smtj(@local_low_v_cfg, 'sim', 'conform_small'), 'run_smtj:AboveDeviceCeiling');
f = local_expect_error(f, 'compliance above 0.8 x the abort limit', ...
    @() run_smtj(@local_low_i_cfg, 'sim', 'conform_small'), 'run_smtj:BigCompliance');
f = local_expect_error(f, 'quick with a plan struct', ...
    @() run_smtj(cfgFcn, 'sim', base, struct(), struct('quick', true)), 'run_smtj:QuickStruct');
[ok, detail] = local_result(f, '21 plan refusals and 6 runner refusals as expected');
end

function [ok, detail, dirs] = local_stage(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'stage_check', struct(), false);
f = local_run_ok({}, out);
C = ana.check;
f = local_req(f, strcmp(C.contact_status, 'ok'), sprintf('contact status %s', C.contact_status));
f = local_req(f, numel(C.ladder) == 12, sprintf('%d ladder steps (expected 12)', numel(C.ladder)));
R = [C.ladder.R_med_ohm];
f = local_req(f, ~isempty(R) && all(R > 25 & R < 60), sprintf('ladder R %s Ohm outside 25-60 Ohm', mat2str(R, 3)));
f = local_req(f, isempty(C.ladder) || all([C.ladder.hits] == 0), 'compliance hits on the ladder');
f = local_req(f, abs(abs(C.I_m1V_mA) - 30.8) < 1, sprintf('|I(-1 V)| = %.2f mA (simulator active 30.8 mA)', ...
    abs(C.I_m1V_mA)));
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, sprintf('contact %.1f Ohm ok, ladder R %s Ohm, |I(-1 V)| %.2f mA', ...
    C.contact_R_ohm, mat2str(R, 3), abs(C.I_m1V_mA)));
end

function [ok, detail, dirs] = local_conform(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'conform_small', struct(), true);
f = local_run_ok({}, out);
C = ana.conformance;
f = local_req(f, strcmp(C.verdict, 'CONFORMS'), sprintf('conformance %s (expected CONFORMS)', C.verdict));
f = local_req(f, any(strncmp(ana.lines, 'SMTJ VERDICT conformance', 24)), 'no SMTJ VERDICT conformance line');
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, local_conf_text(C));
end

function [ok, detail, dirs] = local_noswitch(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'conform_small', struct('fault', 'noswitch'), true);
f = local_run_ok({}, out);
C = ana.conformance;
f = local_req(f, strcmp(C.verdict, 'NOT'), sprintf('conformance %s (expected NOT)', C.verdict));
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, local_conf_text(C));
end

function [ok, detail, dirs] = local_faults(cfgFcn, o)
dirs = {};
f = {};
cases = {'short', 0; 'hard_short', 0; 'open', 0; 'compliance', 0; ...
         'short', 20; 'hard_short', 20; 'open', 20; 'compliance', 20; 'stuck', 20};
txt = {};
for k = 1:size(cases, 1)
    fl = cases{k, 1};
    ta = cases{k, 2};
    what = sprintf('%s at %g s', fl, ta);
    doAna = strcmp(fl, 'open') && ta > 0;        % analyse one aborted run (open, mid-run)
    [out, ana, d] = local_sim(cfgFcn, o, 'conform_small', struct('fault', fl, 'fault_after_s', ta), true, doAna);
    dirs = [dirs, d]; %#ok<AGROW>
    stopped = strcmp(out.verdict, 'STOP') && strcmp(out.status, 'aborted') && ...
              any(strcmp(out.stop_kind, {'safety', 'aborted'}));
    f = local_req(f, stopped, sprintf('%s: status %s, verdict %s, stop %s (expected an abort)', what, ...
        out.status, out.verdict, out.stop_kind));
    tEnd = local_last_t(out.run_dir);
    t0f = ta;
    where = 'after the fault';
    lim = 2;
    if strcmp(fl, 'open'); lim = 7; end          % open needs open_s = 5 s
    if ta == 0; lim = lim + 1; end
    if strcmp(fl, 'stuck')                       % a lost 0 V command shows at the next rest
        [t0f, nb] = local_stop_rest(out.run_dir, ta);
        where = 'after the start of the rest it stopped in';
        f = local_req(f, contains(out.reason, 'not at 0 V') && nb == 0, sprintf(['%s: stop "%s" with %g ' ...
            'earlier rests after the fault (expected the 0 V current rule in the first rest)'], what, ...
            out.reason, nb));
    end
    late = tEnd - t0f;
    f = local_req(f, late <= lim, sprintf('%s: last reading %.1f s %s (limit %g s)', what, late, where, lim));
    txt{end + 1} = sprintf('%s -> %s +%.1f s', what, out.stop_kind, late); %#ok<AGROW>
    if doAna
        f = local_ana_ok(f, ana);
    end
end
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [ok, detail, dirs] = local_budget(cfgFcn, o)
[out, ~, dirs] = local_sim(cfgFcn, o, 'prob_small', struct('dt_read_s', 1.0), true, false);
f = {};
f = local_req(f, strcmp(out.stop_kind, 'budget') && strcmp(out.verdict, 'STOP') && strcmp(out.status, 'aborted'), ...
    sprintf('status %s, verdict %s, stop %s (expected a budget stop)', out.status, out.verdict, out.stop_kind));
tEnd = local_last_t(out.run_dir);
f = local_req(f, tEnd <= out.plan.budget_s + 10, sprintf('last reading at %.0f s, budget %.0f s', tEnd, out.plan.budget_s));
[ok, detail] = local_result(f, sprintf('budget stop at %.0f s (budget %.0f s, estimate %.0f s)', tEnd, ...
    out.plan.budget_s, out.plan.est_s));
end

function [ok, detail, dirs] = local_pcurve(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'prob_small', struct(), false);
f = local_run_ok({}, out);
P = ana.pcurves;
f = local_req(f, numel(P) == 2, sprintf('%d calibrations (expected 2)', numel(P)));
an = [];
ap = [];
if ~isempty(P)
    an = P(strcmp({P.tag}, 'after_neg'));
    ap = P(strcmp({P.tag}, 'after_pos'));
end
txt = '';
if isscalar(an) && isscalar(ap)
    a = an.fit;
    f = local_req(f, a.ok && ~a.separable && a.w >= 1.5 && a.w <= 6, ...
        sprintf('active branch w %.3g mV (ok %d, separable %d), expected 1.5-6 mV', a.w, a.ok, a.separable));
    f = local_req(f, an.gain_uA_per_mV >= 45 && an.gain_uA_per_mV <= 65, ...
        sprintf('active gain %.1f uA/mV, expected 45-65 (simulator 55.4)', an.gain_uA_per_mV));
    q = ap.fit;
    f = local_req(f, q.separable || (q.ok && q.w < 1), sprintf('quiet branch w %.3g mV, separable %d', q.w, q.separable));
    txt = sprintf(['active w %.2f +- %.2f mV (noise prediction %.2f), d0 %+.2f mV, gain %.1f uA/mV, ' ...
        'noise %.0f uA; quiet separable %d (w %.3g mV)'], a.w, a.se_w, an.w_pred_mV, a.d0, an.gain_uA_per_mV, ...
        an.noise_uA, q.separable, q.w);
else
    f{end + 1} = 'after_neg / after_pos calibrations missing';
end
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, txt);
end

function [ok, detail, dirs] = local_mlw(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'mlw_small', struct(), true);
f = local_run_ok({}, out);
M = ana.mlw;
G = M.groups;
f = local_req(f, numel(G) == 8, sprintf('%d write settings (expected 8)', numel(G)));
txt = '';
if ~isempty(G)
    v = [G.write_V];
    ps = [G.p_switch];
    f = local_req(f, all(ps(abs(abs(v) - 1.5) < 1e-9) == 1), sprintf('P(switch) at +-1.5 V: %s', ...
        mat2str(ps(abs(abs(v) - 1.5) < 1e-9))));
    f = local_req(f, all(ps(abs(abs(v) - 0.75) < 1e-9) == 0), sprintf('P(switch) at +-0.75 V: %s', ...
        mat2str(ps(abs(abs(v) - 0.75) < 1e-9))));
    f = local_req(f, M.n_distinct >= 2, sprintf('%d distinguishable levels', M.n_distinct));
    txt = sprintf('levels %s mA at writes %s V; P(switch) %s; %d distinguishable', ...
        mat2str([G.mean_mA], 4), mat2str(v), mat2str(ps), M.n_distinct);
end
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, txt);
end

function [ok, detail, dirs] = local_ising(cfgFcn, o)
[out, ana, dirs] = local_sim(cfgFcn, o, 'ising_small', struct(), false);
f = local_run_ok({}, out);
G = ana.gibbs;
f = local_req(f, numel(G) == 2, sprintf('%d Gibbs segments (expected 2)', numel(G)));
txt = {};
for k = 1:numel(G)
    g = G(k);
    if g.skipped
        f{end + 1} = sprintf('%s skipped: %s', g.label, g.skip_reason); %#ok<AGROW>
        continue;
    end
    lim = max(0.25, 2 * g.tvd_ideal_p95);
    f = local_req(f, g.tvd <= lim, sprintf('%s TVD %.3f above %.3f', g.label, g.tvd, lim));
    if isfinite(g.beta_eff)                      % and3 bits follow their input (separable): not estimable
        f = local_req(f, abs(g.beta_eff / g.beta - 1) <= 0.4, ...
            sprintf('%s beta_eff %.3g not within 40 %% of beta %.3g', g.label, g.beta_eff, g.beta));
    elseif strcmp(g.problem, 'ferro2')
        f{end + 1} = sprintf('%s beta_eff not estimable', g.label); %#ok<AGROW>
    end
    txt{end + 1} = sprintf('%s TVD %.3f (ideal p95 %.3f), P(ground) %.2f (exact %.2f), beta_eff %.2f', ...
        g.label, g.tvd, g.tvd_ideal_p95, g.p_gs_emp, g.p_gs_exact, g.beta_eff); %#ok<AGROW>
end
if ~isempty(out.run_dir)
    [f, txt{end + 1}] = local_chop_check(f, out.run_dir);
end
f = local_ana_ok(f, ana);
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [f, txt] = local_chop_check(f, runDir)
% Gibbs rows of the decisions log: chop = +-1, 30-70 % chopped, and the spin
% bit = (x_dec > B) inverted on the chopped blocks (CSV keeps %.17g).
txt = '';
fcsv = fullfile(runDir, 'smtj_decisions.csv');
if ~isfile(fcsv)
    f{end + 1} = 'smtj_decisions.csv missing';
    return;
end
o = detectImportOptions(fcsv, 'Delimiter', ',', 'VariableNamingRule', 'preserve');
if ~ismember('chop', o.VariableNames)
    f{end + 1} = 'the decisions log has no chop column';
    return;
end
o = setvartype(o, 'kind', 'char');
o.SelectedVariableNames = {'kind', 'chop', 'bit', 'xdec_A', 'baseline_A'};
T = readtable(fcsv, o);
T = T(strcmp(T.kind, 'gibbs'), :);
n = height(T);
if n == 0
    f{end + 1} = 'no Gibbs decisions';
    return;
end
fr = mean(T.chop < 0);
f = local_req(f, all(T.chop == 1 | T.chop == -1), 'Gibbs chop values other than +-1');
f = local_req(f, fr >= 0.3 && fr <= 0.7, sprintf('chopped fraction %.2f outside [0.3, 0.7]', fr));
f = local_req(f, all(T.bit == xor(T.xdec_A > T.baseline_A, T.chop < 0)), ...
    'a Gibbs bit is not (x_dec > B) inverted on its chopped block');
txt = sprintf('chop -1 in %.0f %% of %d Gibbs blocks', 100 * fr, n);
end

% ======================================================================== helpers
function [out, ana, dirs] = local_sim(cfgFcn, o, plan, over, quick, analyze)
% One simulator run through RUN_SMTJ (no filing) and SMTJ_ANALYZE.
if nargin < 6; analyze = true; end
out = run_smtj(cfgFcn, 'sim', plan, over, struct('quick', quick, 'file', false, 'analyze', false));
dirs = {};
if ~isempty(out.sim_dir); dirs = {out.sim_dir}; end
ana = [];
if analyze && ~isempty(out.run_dir)
    ad = '';
    if o.plots; ad = fullfile(out.sim_dir, 'analysis_selftest'); end
    ana = smtj_analyze(out.run_dir, struct('out_dir', ad, 'plots', o.plots));
    for k = 1:numel(ana.lines)
        fprintf('SMTJ ANA %s\n', ana.lines{k});
    end
end
end

function f = local_run_ok(f, out)
f = local_req(f, strcmp(out.verdict, 'pass') && strcmp(out.status, 'completed'), ...
    sprintf('run %s, verdict %s (%s)', out.status, out.verdict, out.reason));
end

function f = local_ana_ok(f, ana)
if isempty(ana)
    f{end + 1} = 'no analysis';
elseif ~isempty(ana.errors)
    f{end + 1} = ['analysis errors: ' strjoin(ana.errors, ' / ')];
end
end

function s = local_conf_text(C)
s = sprintf('verdict %s', C.verdict);
if ~isempty(C.cycles)
    r = C.cycles(1);
    s = sprintf('%s: +prep %.2f mA, -prep %.2f mA, gap %.2f mA, sigma quiet %.1f uA, active %.1f uA', ...
        s, r.pos_mA, r.neg_mA, r.gap_mA, r.sig_quiet_uA, r.sig_active_uA);
end
end

function t = local_last_t(runDir)
% Time of the last reading of a run [s] (NaN without data).
t = NaN;
fcsv = fullfile(runDir, 'measurement_data.csv');
if ~isfile(fcsv); return; end
o = detectImportOptions(fcsv, 'Delimiter', ',', 'VariableNamingRule', 'preserve');
o.SelectedVariableNames = {'t_s'};
T = readtable(fcsv, o);
if ~isempty(T); t = max(T.t_s); end
end

function [tStart, nBefore] = local_stop_rest(runDir, ta)
% Start (first reading) of the rest a run stopped in [s] and the number of
% earlier rests that began at or after ta (NaN, NaN without data or when the
% last reading is not a rest reading).
tStart = NaN;
nBefore = NaN;
fcsv = fullfile(runDir, 'measurement_data.csv');
if ~isfile(fcsv); return; end
o = detectImportOptions(fcsv, 'Delimiter', ',', 'VariableNamingRule', 'preserve');
o.SelectedVariableNames = {'t_s', 'phase'};
o = setvartype(o, 'phase', 'char');
T = readtable(fcsv, o);
if isempty(T); return; end
[t, oo] = sort(T.t_s);
isRest = strcmp(T.phase(oo), 'rest');
if ~isRest(end); return; end
first = isRest & ~[false; isRest(1:end - 1)];
tr = t(first);
tStart = tr(end);
nBefore = nnz(tr >= ta & tr < tStart);
end

function c = local_closed_cfg()
c = device_018S_R4C4_smtj();
c.safety.compliance_confirmed = false;
c.safety.limits_confirmed = false;
end

function c = local_low_v_cfg()
c = device_018S_R4C4_smtj();
c.safety.max_abs_voltage = 1.0;
end

function c = local_low_i_cfg()
c = device_018S_R4C4_smtj();
c.safety.max_abs_current = 0.1;
end

function f = local_expect_error(f, what, fn, id)
try
    fn();
    f{end + 1} = sprintf('%s: no error (expected %s)', what, id);
catch ex
    if ~strcmp(ex.identifier, id)
        f{end + 1} = sprintf('%s: %s instead of %s (%s)', what, ex.identifier, id, ex.message);
    end
end
end

function f = local_req(f, tf, msg)
if ~tf; f{end + 1} = msg; end
end

function [ok, detail] = local_result(f, okText)
ok = isempty(f);
if ok
    detail = okText;
else
    detail = strjoin(f, ' | ');
end
end
