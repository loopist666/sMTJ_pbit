function res = smtj_hr_selftest(opts)
%SMTJ_HR_SELFTEST  Simulator regression checks of the high-resistance (HR) kit (never touches the 4200A).
%
%   res = SMTJ_HR_SELFTEST() runs every check; res = SMTJ_HR_SELFTEST(opts) with
%       only   cell array of check names to run (default: all)
%       plots  true; false = SMTJ_HR_ANALYZE skips its PNG plots
%       keep   false; true = keep the temporary simulator folders
%   Prints "SMTJ HR SELFTEST PASS|FAIL <name>: <detail>" per check and a TOTAL
%   line; returns res (name, passed, detail, seconds, dirs) per check. Called
%   without an output, a failed check ends in an error (nonzero -batch exit).
%   The folders of failed checks are always kept and printed.
%
%   Checks (SMTJSIMDEVICE with SMTJ_HR_SIM_DEFAULTS, or no instrument at all):
%       units    simulator HR numbers (R(-1 V) 142.9 kOhm, R(+0.05 V) 285
%                kOhm, 0 V reading -21 nA, telegraph levels, soft breakdown,
%                bad fault) and the SMTJ_HR_PLANS refusals
%       plans    every HR plan (full and quick; hr_prob also with a 1.5 V
%                prep) passes SMTJ_PLAN_CHECK, prints with SMTJ_PLAN_TEXT and
%                stays within the approved biases (1.0 / 1.04 / 1.06 / 1.5 V)
%                and compliances (30 uA; 50 uA for preps, resets, writes);
%                full-plan estimates listed
%       rejects  rule-7 and comp_max_A refusals of SMTJ_PLAN_CHECK; RUN_SMTJ_HR
%                and RUN_SMTJ refusals before any instrument use (quick plan
%                or overrides in 'real', closed gates, device ceilings, bad
%                arguments)
%       check    hr_check through RUN_SMTJ_HR with filing and analysis (all in
%                the temporary folder): contact ok, 10 ladder steps, no hit,
%                identity PASS, offset -21 nA, overview and ladder plots
%       noise    hr_noise_small: telegraph no on the default cell (sigma/|I|
%                about 2 %); yes with 10 % telegraph noise (no question to
%                the user)
%       prep     hr_prep (quick): programmable no on the default cell; yes
%                with a* = 1.5 V on a programmable cell (Delta about 0.2 uA,
%                no rule-7 stop); hr_prep_small on a soft breakdown: rule-7
%                STOP
%       native   hr_native (quick, 5 biases) with telegraph noise: P(high)
%                at >= 3 of 10 holds
%       prob     hr_prob_small: w in [1, 15] mV, gain 0.010-0.018 uA/mV;
%                hr_prob (quick): 3 B1 repeat pairs, 6 multi-valued repeats
%       ising    hr_ising_small: no skipped segment, TVD <= max(0.25, 2 x the
%                ideal p95), chopped Gibbs blocks; hr_ising (quick): AND
%                repeat verdict (inconclusive when the ideal p95 >= 0.9)
%       mlw      hr_mlw_small (quick, a* 1.5 V) on a programmable cell: 8
%                write settings, >= 2 distinguishable levels
%       faults   hr_noise_small (quick) with an open or a short at 0 s and
%                8 s and a stuck 0 V command from 12 s: STOP within 15 s
%                (open), 3 s (short) or 2 s (stuck) of the fault; a short at
%                0 s may stop at the contact check (kit min_resistance)
%                before any reading is logged
%
%   Usage (MATLAB -batch from the kit root):
%       setup_paths('zhengliang_lin'); smtj_hr_selftest
%
%   See also RUN_SMTJ_HR, SMTJ_HR_PLANS, SMTJ_HR_ANALYZE, SMTJ_HR_SIM_DEFAULTS,
%   SMTJ_SELFTEST.

if nargin < 1 || isempty(opts); opts = struct(); end
o = struct('only', {{}}, 'plots', true, 'keep', false);
f = fieldnames(opts);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('smtj_hr_selftest:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opts.(f{k});
end
if ischar(o.only) || isstring(o.only); o.only = cellstr(o.only); end
checks = struct('units', @local_units, 'plans', @local_plans, 'rejects', @local_rejects, ...
    'check', @local_check, 'noise', @local_noise, 'prep', @local_prep, 'native', @local_native, ...
    'prob', @local_prob, 'ising', @local_ising, 'mlw', @local_mlw, 'faults', @local_faults);
names = fieldnames(checks)';
if ~isempty(o.only)
    bad = setdiff(o.only, names);
    if ~isempty(bad)
        error('smtj_hr_selftest:UnknownCheck', 'Unknown check(s): %s.', strjoin(bad, ', '));
    end
    names = names(ismember(names, o.only));
end

res = struct('name', {}, 'passed', {}, 'detail', {}, 'seconds', {}, 'dirs', {});
tAll = tic;
fprintf('SMTJ HR SELFTEST start %s: %s\n', char(datetime('now')), strjoin(names, ', '));
for k = 1:numel(names)
    t0 = tic;
    dirs = {};
    try
        [ok, detail, dirs] = checks.(names{k})(o);
    catch ex
        ok = false;
        detail = sprintf('error %s: %s', ex.identifier, ex.message);
        fprintf('%s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
    sec = toc(t0);
    res(end + 1) = struct('name', names{k}, 'passed', ok, 'detail', detail, 'seconds', sec, 'dirs', {dirs}); %#ok<AGROW>
    word = 'PASS';
    if ~ok; word = 'FAIL'; end
    fprintf('SMTJ HR SELFTEST %s %s: %s (%.1f s)\n', word, names{k}, detail, sec);
    for j = 1:numel(dirs)
        if ok && ~o.keep
            if isfolder(dirs{j}); rmdir(dirs{j}, 's'); end
        else
            fprintf('SMTJ HR SELFTEST   kept %s\n', dirs{j});
        end
    end
end
nf = nnz(~[res.passed]);
fprintf('SMTJ HR SELFTEST TOTAL %d passed, %d failed (%.0f s)\n', numel(res) - nf, nf, toc(tAll));
if nargout == 0
    if nf > 0
        error('smtj_hr_selftest:Failed', '%d check(s) failed: %s.', nf, strjoin({res(~[res.passed]).name}, ', '));
    end
    clear res
end
end

% ======================================================================== checks
function [ok, detail, dirs] = local_units(~)
dirs = {};
f = {};
d = smtj_hr_sim_defaults();
s = SmtjSimDevice(d);
R1 = -1 / s.Idet(-1);
R05 = 0.05 / s.Idet(0.05);
f = local_req(f, abs(R1 / 142.857e3 - 1) < 1e-3, sprintf('sim R(-1 V) = %.4g Ohm (expected 142.9 kOhm)', R1));
f = local_req(f, abs(R05 / 285.0e3 - 1) < 2e-3, sprintf('sim R(+0.05 V) = %.4g Ohm (expected 285 kOhm)', R05));
Iz = s.readCurrent(0, 1e-3);
f = local_req(f, abs(Iz + 2.1e-8) < 5e-9, sprintf('sim 0 V reading %.3g A (expected -21 nA)', Iz));
% telegraph noise without the OU noise: levels 7.021 and 7.721 uA at -1 V
q = local_merge(d, local_rtn());
q.sigma_quiet_A = 1e-12;
q.sigma_active_A = 1e-12;
r = SmtjSimDevice(q);
I = zeros(600, 1);
for j = 1:numel(I)
    I(j) = r.readCurrent(-1, 1e-4);
end
a = abs(I);
hi = a > 7.37e-6;
ph = mean(hi);
ratio = mean(a(hi)) / mean(a(~hi));
f = local_req(f, ph > 0.15 && ph < 0.5 && abs(ratio - 7.721 / 7.021) < 0.005, sprintf(['sim telegraph at ' ...
    '-1 V: P(high) %.2f (stationary 0.31), level ratio %.4f (expected %.4f)'], ph, ratio, 7.721 / 7.021));
% soft breakdown after 1 s at |V| >= 0.9 V
q = d;
q.fault = 'soft_bd';
q.fault_after_s = 1;
b = SmtjSimDevice(q);
I1 = b.Idet(-1);
b.advance(2, 1.0);
rb = b.Idet(-1) / I1;
f = local_req(f, abs(rb - 2.5) < 1e-9, sprintf('sim soft breakdown: Idet ratio %.4g after 2 s at +1 V (expected 2.5)', rb));
q = d;
q.fault = 'bogus';
f = local_expect_error(f, 'sim bad fault', @() SmtjSimDevice(q), 'SmtjSimDevice:BadFault');
% plan refusals
id = 'smtj_hr_plans:';
f = local_expect_error(f, 'unknown plan', @() smtj_hr_plans('nope'), [id 'UnknownPlan']);
f = local_expect_error(f, 'unknown option', @() smtj_hr_plans('hr_check', struct('nope', 1)), [id 'UnknownOption']);
f = local_expect_error(f, 'hr_native without biases', @() smtj_hr_plans('hr_native'), [id 'NeedBiases']);
f = local_expect_error(f, 'hr_native bias 0.01 V', @() smtj_hr_plans('hr_native', struct('biases_V', 0.01)), ...
    [id 'BadBiases']);
f = local_expect_error(f, 'hr_native bias -1.2 V', @() smtj_hr_plans('hr_native', struct('biases_V', [-1.2 0.2])), ...
    [id 'BadBiases']);
f = local_expect_error(f, 'hr_mlw without a*', @() smtj_hr_plans('hr_mlw'), [id 'NeedAStar']);
f = local_expect_error(f, 'a* 1.6 V', @() smtj_hr_plans('hr_mlw_small', struct('a_star_V', 1.6)), [id 'BadAStar']);
f = local_expect_error(f, 'V_ref -1.2 V', @() smtj_hr_plans('hr_ising_small', struct('V_ref', -1.2)), [id 'BadVref']);
f = local_expect_error(f, 'prep 2.0 V', @() smtj_hr_plans('hr_prob', struct('prep_V', 2.0)), [id 'BadPrepV']);
[ok, detail] = local_result(f, sprintf(['simulator R(-1 V) %.4g kOhm, R(+0.05 V) %.4g kOhm, 0 V reading %.3g nA, ' ...
    'telegraph P(high) %.2f with level ratio %.4f, soft breakdown x%.2f; 9 plan refusals as expected'], ...
    R1 / 1e3, R05 / 1e3, 1e9 * Iz, ph, ratio, rb));
end

function [ok, detail, dirs] = local_plans(~)
dirs = {};
dev = device_018S_R4C4_hr();
f = {};
txt = {};
names = smtj_hr_plans('list');
list = [names(:)', {'hr_prob'}];              % the last case: hr_prob with a 1.5 V prep
for k = 1:numel(list)
    for q = [false true]
        po = struct('quick', q, 'biases_V', [-0.3 -0.2 -0.1 0.1 0.2], 'a_star_V', 1.5);
        pv = [];
        if k == numel(list)
            pv = 1.5;
            po.prep_V = pv;
        end
        what = [list{k} local_yes(q, ' quick', '') local_yes(isempty(pv), '', ' prep 1.5 V')];
        try
            p = smtj_hr_plans(list{k}, po);
            c = dev;
            c.safety.max_abs_voltage = p.ceiling_V;
            p = smtj_plan_check(p, c);
            L = smtj_plan_text(p);
            f = local_req(f, iscell(L) && ~isempty(L) && all(cellfun(@ischar, L)), ...
                sprintf('%s: SMTJ_PLAN_TEXT returned no lines', what));
            vm = local_plan_vmax(p);
            va = local_approved_V(list{k}, pv);
            f = local_req(f, vm <= va + 1e-9 && vm <= p.ceiling_V + 1e-9 && p.ceiling_V <= 1.55 + 1e-9, ...
                sprintf('%s: largest bias %.3f V (approved %.2f V, ceiling %.2f V)', what, vm, va, p.ceiling_V));
            cmp = [p.segs.compliance_A];
            big = ismember({p.segs.role}, {'prep', 'reset', 'write'});
            f = local_req(f, all(cmp(big) <= 50e-6 + 1e-12) && all(cmp(~big) <= 30e-6 + 1e-12) && ...
                p.max_comp_A <= 50e-6 + 1e-12, sprintf('%s: compliance up to %.3g A (approved 30 / 50 uA)', ...
                what, max(cmp)));
            f = local_req(f, abs(p.budget_s - (1.5 * p.est_s + 120)) <= 1, ...
                sprintf('%s: budget %.0f s for an estimate of %.0f s', what, p.budget_s, p.est_s));
            f = local_req(f, q == p.quick && q == endsWith(p.name, '_quick'), ...
                sprintf('%s: quick flag %d, name %s', what, p.quick, p.name));
            if ~q
                txt{end + 1} = sprintf('%s %.1f min (max %.2f V)', strrep(what, ' prep 1.5 V', '+prep'), ...
                    p.est_s / 60, vm); %#ok<AGROW>
            end
        catch ex
            f{end + 1} = sprintf('%s: %s', what, ex.message); %#ok<AGROW>
        end
    end
end
[ok, detail] = local_result(f, sprintf('%d plan variants x (full, quick) pass; full plans: %s', numel(list), ...
    strjoin(txt, ', ')));
end

function [ok, detail, dirs] = local_rejects(~)
dirs = {};
f = {};
id = 'smtj_plan_check:';
base = smtj_hr_plans('hr_check');                 % check segment, ceiling 1.05 V, 30 uA
c = device_018S_R4C4_hr();
c.safety.max_abs_voltage = base.ceiling_V;         % as RUN_SMTJ sets it for a run
p = base; p.stop.drop_rel = 1.2;
f = local_expect_error(f, 'rule 7 drop_rel 1.2', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.stop.drop_n = 0;
f = local_expect_error(f, 'rule 7 drop_n 0', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.stop = rmfield(p.stop, 'drop_n');
f = local_expect_error(f, 'rule 7 drop_rel without drop_n', @() smtj_plan_check(p, c), [id 'Stop']);
p = base; p.segs(1).params.comp_max_A = 60e-6;
f = local_expect_error(f, 'ladder compliance cap 60 uA above max_comp_A', @() smtj_plan_check(p, c), ...
    [id 'Compliance']);
pp = smtj_hr_plans('hr_prep');                    % ceiling 1.55 V
f = local_expect_error(f, 'hr_prep on a 1.05 V ceiling', @() smtj_plan_check(pp, c), [id 'Ceiling']);
c2 = c;
c2.safety.max_abs_voltage = pp.ceiling_V;
iPrep = find(strcmp({pp.segs.role}, 'prep'), 1);
pp.segs(iPrep).V = 1.6;
f = local_expect_error(f, 'prep at 1.6 V', @() smtj_plan_check(pp, c2), [id 'Voltage']);

% RUN_SMTJ_HR / RUN_SMTJ refusals before any instrument use. Every 'real' call
% has a second refusal behind the expected one (quick plan, closed gates or a
% rule-7 plan error), so a broken check still never reaches the 4200A.
pq = smtj_hr_plans('hr_check', struct('quick', true));
pq.stop.drop_rel = 1.2;
f = local_expect_error(f, 'quick plan in real mode', ...
    @() run_smtj(@local_closed_hr_cfg, 'real', pq), 'run_smtj:QuickReal');
f = local_expect_error(f, 'simulator overrides in real mode', ...
    @() run_smtj_hr('real', 'hr_check', struct('fault', 'open'), struct('quick', true)), 'run_smtj_hr:BadOverrides');
pb = base;
pb.stop.drop_rel = 1.2;
f = local_expect_error(f, 'closed gates in real mode', ...
    @() run_smtj(@local_closed_hr_cfg, 'real', pb), 'run_smtj:GatesClosed');
p = base; p.ceiling_V = 5.5;
f = local_expect_error(f, 'plan above the 5 V device ceiling', ...
    @() run_smtj(@device_018S_R4C4_hr, 'sim', p), 'run_smtj:AboveDeviceCeiling');
p = smtj_hr_plans('hr_prep_small'); p.max_comp_A = 90e-6;
f = local_expect_error(f, 'compliance above 0.8 x the 100 uA abort limit', ...
    @() run_smtj(@device_018S_R4C4_hr, 'sim', p), 'run_smtj:BigCompliance');
f = local_expect_error(f, 'unknown simulator parameter', ...
    @() run_smtj_hr('sim', 'hr_check', struct('nope', 1)), 'run_smtj_hr:BadOverrides');
f = local_expect_error(f, 'unknown option', ...
    @() run_smtj_hr('sim', 'hr_check', struct(), struct('nope', 1)), 'run_smtj_hr:UnknownOption');
f = local_expect_error(f, 'numeric plan name', @() run_smtj_hr('sim', 123), 'run_smtj_hr:BadPlan');
f = local_expect_error(f, 'unknown plan', @() run_smtj_hr('sim', 'nope'), 'smtj_hr_plans:UnknownPlan');
[ok, detail] = local_result(f, '6 plan refusals and 9 runner refusals as expected');
end

function [ok, detail, dirs] = local_check(~)
% hr_check through RUN_SMTJ_HR as a real run goes: filing (FILE_DATASET into
% <simulator folder>/analysis) and SMTJ_HR_ANALYZE with plots
out = run_smtj_hr('sim', 'hr_check');
dirs = {};
if ~isempty(out.sim_dir); dirs = {out.sim_dir}; end
f = local_run_ok({}, out);
f = local_req(f, ~isempty(out.dataset_dir) && isfolder(out.dataset_dir) && ~isempty(out.sim_dir) && ...
    startsWith(out.dataset_dir, out.sim_dir), sprintf('dataset folder "%s" missing or outside the simulator folder', ...
    out.dataset_dir));
ana = out.analysis;
f = local_ana_ok(f, ana);
txt = '';
if ~isempty(ana) && isstruct(ana.check) && ~isempty(ana.check) && ana.check.present
    C = ana.check;
    nl = numel(C.ladder);
    f = local_req(f, strcmp(C.contact_status, 'ok'), sprintf('contact status "%s"', C.contact_status));
    f = local_req(f, C.full && nl == 10, sprintf('%d ladder steps, full %d (expected 10, full)', nl, C.full));
    f = local_req(f, nl > 0 && all([C.ladder.hits] == 0), 'compliance hits on the ladder (or no ladder)');
    f = local_req(f, strcmp(C.identity, 'PASS') && any(strncmp(ana.lines, 'SMTJ VERDICT identity PASS', 26)), ...
        sprintf('identity %s (%s)', C.identity, C.identity_why));
    R1 = NaN;
    if nl > 0
        j = find(abs([C.ladder.V] + 1) < 1e-9, 1);
        if ~isempty(j); R1 = C.ladder(j).R_raw_ohm; end
    end
    f = local_req(f, abs(R1 / 142.4e3 - 1) <= 0.03, sprintf('R_raw(-1 V) %.4g Ohm (simulator 142.4 kOhm)', R1));
    off = NaN;
    if isstruct(ana.offset) && ~isempty(ana.offset); off = ana.offset.med_A; end
    f = local_req(f, abs(off + 21e-9) <= 3e-9, sprintf('0 V offset %.3g A (simulator -21 nA)', off));
    for nm = {'hr_overview.png', 'hr_ladder.png'}
        f = local_req(f, isfile(fullfile(out.dataset_dir, nm{1})), sprintf('%s missing in the dataset folder', nm{1}));
    end
    [~, dn] = fileparts(out.dataset_dir);
    txt = sprintf(['contact %s, %d ladder steps without hits, identity %s, R_raw(-1 V) %.4g kOhm, offset %.3g nA; ' ...
        'filed as %s'], C.contact_status, nl, C.identity, R1 / 1e3, 1e9 * off, dn);
else
    f{end + 1} = 'no check section in the analysis';
end
[ok, detail] = local_result(f, txt);
end

function [ok, detail, dirs] = local_noise(o)
txt = {};
[out, ana, dirs] = local_sim(o, 'hr_noise_small', struct(), struct());
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.telegraph) && ~isempty(ana.telegraph)
    TG = ana.telegraph;
    f = local_req(f, strcmp(TG.verdict, 'no') && TG.n_noise == 4, sprintf(['default cell: telegraph %s in %d ' ...
        'noise hold(s) (expected no in 4)'], TG.verdict, TG.n_noise));
    sr = [];
    if isstruct(ana.holds) && ~isempty(ana.holds)
        sr = [ana.holds(strcmp({ana.holds.role}, 'noise')).sigma_rel];
    end
    f = local_req(f, numel(sr) == 4 && all(sr > 0.01 & sr < 0.04), sprintf(['default cell: sigma/|I| %s %% ' ...
        '(expected 4 values in 1-4 %%)'], mat2str(100 * sr, 3)));
    txt{end + 1} = sprintf('default cell: telegraph %s, sigma/|I| %s %%', TG.verdict, mat2str(100 * sr, 2));
end
[out, ana, d] = local_sim(o, 'hr_noise_small', local_rtn(), struct());
dirs = [dirs, d];
f = local_run_ok(f, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.telegraph) && ~isempty(ana.telegraph)
    TG = ana.telegraph;
    f = local_req(f, strcmp(TG.verdict, 'yes') && ~TG.ask_user && ~isempty(TG.amp_rel) && ...
        all(abs(TG.amp_rel - 0.10) <= 0.04), sprintf(['10 %% telegraph: verdict %s, amplitude %s %%, ask the ' ...
        'user %d (expected yes, 6-14 %%, no)'], TG.verdict, mat2str(100 * TG.amp_rel, 3), TG.ask_user));
    txt{end + 1} = sprintf('10 %% telegraph: %s at %s V, amplitude %s %%', TG.verdict, mat2str(TG.V, 2), ...
        mat2str(100 * TG.amp_rel, 3));
end
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [ok, detail, dirs] = local_prep(o)
txt = {};
[out, ana, dirs] = local_sim(o, 'hr_prep', struct(), struct('quick', true));
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.prep) && ~isempty(ana.prep)
    f = local_req(f, strcmp(ana.prep.verdict, 'no'), sprintf('default cell: programmable %s (expected no)', ...
        ana.prep.verdict));
    txt{end + 1} = sprintf('default cell: programmable %s (pooled SD %.3g nA)', ana.prep.verdict, ...
        1e9 * ana.prep.sd_pool_A);
end
[out, ana, d] = local_sim(o, 'hr_prep', local_prog(), struct('quick', true));
dirs = [dirs, d];
f = local_run_ok(f, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.prep) && ~isempty(ana.prep)
    P = ana.prep;
    d15 = NaN;
    i15 = find(abs(P.amps - 1.5) < 1e-9, 1);
    if ~isempty(i15); d15 = mean(P.delta_A(i15, :)); end
    f = local_req(f, strcmp(P.verdict, 'yes') && abs(P.a_star_V - 1.5) < 1e-9, sprintf(['programmable cell: ' ...
        'programmable %s, a* %.2f V (expected yes, 1.5 V)'], P.verdict, P.a_star_V));
    f = local_req(f, abs(d15 / 208e-9 - 1) <= 0.15, sprintf(['programmable cell: Delta(+-1.5 V) %.3g nA ' ...
        '(simulator about 208 nA)'], 1e9 * d15));
    txt{end + 1} = sprintf('programmable cell: %s, a* %.2f V, Delta(+-1.5 V) %.0f nA, pooled SD %.2g nA', ...
        P.verdict, P.a_star_V, 1e9 * d15, 1e9 * P.sd_pool_A);
end
[out, ana, d] = local_sim(o, 'hr_prep_small', struct('fault', 'soft_bd', 'fault_after_s', 5), struct());
dirs = [dirs, d];
f = local_req(f, strcmp(out.verdict, 'STOP') && strcmp(out.stop_kind, 'safety') && ...
    contains(out.reason, 'resistance drop'), sprintf(['soft breakdown: verdict %s, stop %s, reason "%s" ' ...
    '(expected the rule-7 resistance-drop stop)'], out.verdict, out.stop_kind, out.reason));
f = local_ana_ok(f, ana);
txt{end + 1} = sprintf('soft breakdown: %s (%s)', out.verdict, local_cut(out.reason, 90));
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [ok, detail, dirs] = local_native(o)
b = [-1.0 -0.7 -0.4 -0.2 0.2];
[out, ana, dirs] = local_sim(o, 'hr_native', local_rtn(), struct('quick', true, 'biases_V', b));
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
txt = '';
if ~isempty(ana) && isstruct(ana.native) && ~isempty(ana.native) && ana.native.present
    N = ana.native;
    nf = nnz(isfinite(N.p_high));
    f = local_req(f, numel(N.V) == 10 && nf >= 3, sprintf('%d native holds, P(high) at %d (expected 10, >= 3)', ...
        numel(N.V), nf));
    f = local_req(f, any(strncmp(ana.lines, 'SMTJ VERDICT native', 19)), 'no SMTJ VERDICT native line');
    pst = 1 ./ (1 + exp(-(b + 0.6) / 0.5));
    txt = sprintf('P(high) %s at V %s (simulator stationary %s at %s V); %s', mat2str(N.p_high, 2), ...
        mat2str(N.V, 2), mat2str(pst, 2), mat2str(b, 2), N.verdict);
else
    f{end + 1} = 'no native holds in the analysis';
end
[ok, detail] = local_result(f, txt);
end

function [ok, detail, dirs] = local_prob(o)
txt = {};
[out, ana, dirs] = local_sim(o, 'hr_prob_small', struct(), struct());
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
P = [];
if ~isempty(ana) && isstruct(ana.pbit) && ~isempty(ana.pbit); P = ana.pbit.pcurves; end
f = local_req(f, isscalar(P), sprintf('%d p-curves (expected 1)', numel(P)));
if isscalar(P)
    a = P.fit;
    f = local_req(f, a.ok && ~a.separable && a.w >= 1 && a.w <= 15, sprintf(['w %.3g mV (ok %d, separable %d), ' ...
        'expected 1-15 mV'], a.w, a.ok, a.separable));
    f = local_req(f, P.gain_uA_per_mV >= 0.010 && P.gain_uA_per_mV <= 0.018, sprintf(['gain %.4f uA/mV, ' ...
        'expected 0.010-0.018 (simulator 0.014)'], P.gain_uA_per_mV));
    txt{end + 1} = sprintf('w %.2f +- %.2f mV (noise prediction %.2f mV), d0 %+.2f mV, gain %.4f uA/mV', a.w, ...
        a.se_w, P.w_pred_mV, a.d0, P.gain_uA_per_mV);
end
[out, ana, d] = local_sim(o, 'hr_prob', struct(), struct('quick', true));
dirs = [dirs, d];
f = local_run_ok(f, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.b1) && ~isempty(ana.b1) && isstruct(ana.multi) && ~isempty(ana.multi)
    B = ana.b1;
    M = ana.multi;
    f = local_req(f, B.n_pairs == 3, sprintf('%d B1 repeat pairs (expected 3)', B.n_pairs));
    f = local_req(f, numel(M.curves) == 6 && numel(M.repeats) == 6, sprintf(['%d multi-valued curves, %d ' ...
        'repeats (expected 6, 6)'], numel(M.curves), numel(M.repeats)));
    f = local_req(f, any(strncmp(ana.lines, 'SMTJ VERDICT B1', 15)) && ...
        any(strncmp(ana.lines, 'SMTJ VERDICT multi-valued', 25)), 'SMTJ VERDICT B1 / multi-valued line missing');
    txt{end + 1} = sprintf('hr_prob quick: B1 %s; multi-valued %s', B.verdict, M.verdict);
end
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [ok, detail, dirs] = local_ising(o)
txt = {};
[out, ana, dirs] = local_sim(o, 'hr_ising_small', struct(), struct());
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
G = [];
if ~isempty(ana) && isstruct(ana.pbit) && ~isempty(ana.pbit); G = ana.pbit.gibbs; end
f = local_req(f, numel(G) == 2, sprintf('%d Gibbs segments (expected 2)', numel(G)));
for k = 1:numel(G)
    g = G(k);
    if g.skipped
        f{end + 1} = sprintf('%s skipped: %s', g.label, g.skip_reason); %#ok<AGROW>
        continue;
    end
    lim = max(0.25, 2 * g.tvd_ideal_p95);
    f = local_req(f, g.tvd <= lim, sprintf('%s TVD %.3f above %.3f', g.label, g.tvd, lim));
    txt{end + 1} = sprintf('%s TVD %.3f (ideal p95 %.3f), beta_eff %.2f +- %.2f (beta %.2g)', g.label, g.tvd, ...
        g.tvd_ideal_p95, g.beta_eff, g.se_beta_eff, g.beta); %#ok<AGROW>
end
if ~isempty(out.run_dir)
    [f, txt{end + 1}] = local_chop_check(f, out.run_dir);
end
[out, ana, d] = local_sim(o, 'hr_ising', struct(), struct('quick', true));
dirs = [dirs, d];
f = local_run_ok(f, out);
f = local_ana_ok(f, ana);
if ~isempty(ana) && isstruct(ana.ising) && ~isempty(ana.ising)
    R = ana.ising.repeat;
    okStatus = any(strcmp(R.status, {'reproducible', 'NOT reproducible', 'inconclusive'})) && ...
        (R.p95 < 0.9 || strcmp(R.status, 'inconclusive'));
    f = local_req(f, okStatus && any(strncmp(ana.lines, 'SMTJ VERDICT ising repeat and3', 30)), ...
        sprintf(['AND repeat status "%s" at p95 %.3f (expected a verdict and its line; inconclusive ' ...
        'when p95 >= 0.9)'], R.status, R.p95));
    txt{end + 1} = sprintf('hr_ising quick: AND repeat TVD %.3f vs p95 %.3f -> %s', R.tvd, R.p95, R.status);
end
[ok, detail] = local_result(f, strjoin(txt, '; '));
end

function [ok, detail, dirs] = local_mlw(o)
[out, ana, dirs] = local_sim(o, 'hr_mlw_small', local_prog(), struct('quick', true, 'a_star_V', 1.5));
f = local_run_ok({}, out);
f = local_ana_ok(f, ana);
txt = '';
if ~isempty(ana) && isstruct(ana.mlw) && ~isempty(ana.mlw) && ana.mlw.present
    W = ana.mlw;
    f = local_req(f, W.n_levels == 8 && W.n_dist >= 2, sprintf(['%d write settings, %d distinguishable ' ...
        'level(s) (expected 8, >= 2)'], W.n_levels, W.n_dist));
    f = local_req(f, any(strncmp(ana.lines, 'SMTJ VERDICT mlw', 16)), 'no SMTJ VERDICT mlw line');
    v = [];
    m = [];
    if ~isempty(W.levels)
        v = [W.levels.write_V];
        m = [W.levels.mean_A];
    end
    jp = find(abs(v - 1.5) < 1e-9, 1);
    jn = find(abs(v + 1.5) < 1e-9, 1);
    dl = NaN;
    if ~isempty(jp) && ~isempty(jn); dl = m(jp) - m(jn); end
    f = local_req(f, dl > 0.15e-6, sprintf('level(+1.5 V) - level(-1.5 V) = %.3g nA (expected > 150 nA)', 1e9 * dl));
    txt = sprintf('%s; level(+1.5 V) - level(-1.5 V) %.0f nA; levels %s nA at %s V', W.verdict, 1e9 * dl, ...
        mat2str(1e9 * m, 3), mat2str(v, 3));
else
    f{end + 1} = 'no multi-level write reads in the analysis';
end
[ok, detail] = local_result(f, txt);
end

function [ok, detail, dirs] = local_faults(o)
% Fault timeline of hr_noise_small (quick): lite check 0-6 s, -0.2 V hold
% 6-9.4 s, rest to 14.4 s, +0.2 V hold 14.4-17.6 s. With the -21 nA offset an
% open reads about 4.9 MOhm at -0.2 V (below open_ohm 5 MOhm) and shows at
% the next ladder step or +0.2 V hold (current against the bias), hence 15 s.
dirs = {};
f = {};
txt = {};
cases = {'open', 0, 15; 'short', 0, 3; 'open', 8, 15; 'short', 8, 3; 'stuck', 12, 2};
for k = 1:size(cases, 1)
    [fl, ta, lim] = cases{k, :};
    what = sprintf('%s at %g s', fl, ta);
    doAna = strcmp(fl, 'open') && ta > 0;          % analyse one aborted run (open, mid-run)
    [out, ana, d] = local_sim(o, 'hr_noise_small', struct('fault', fl, 'fault_after_s', ta), ...
        struct('quick', true), doAna);
    dirs = [dirs, d]; %#ok<AGROW>
    stopped = strcmp(out.verdict, 'STOP') && strcmp(out.status, 'aborted') && ...
        any(strcmp(out.stop_kind, {'safety', 'aborted'}));
    f = local_req(f, stopped, sprintf('%s: status %s, verdict %s, stop %s (expected an abort)', what, ...
        out.status, out.verdict, out.stop_kind));
    t0f = ta;
    where = 'after the fault';
    if strcmp(fl, 'stuck')                         % a lost 0 V command shows in the rest it happens in
        t0f = max(ta, local_stop_rest(out.run_dir));
        where = 'after the fault (or the start of the rest it stopped in)';
        f = local_req(f, contains(out.reason, 'not at 0 V'), sprintf(['%s: stop "%s" (expected the 0 V ' ...
            'current rule)'], what, out.reason));
    end
    tl = local_last_t(out.run_dir);
    nr = NaN;
    if isstruct(out.summary) && isfield(out.summary, 'n_readings'); nr = out.summary.n_readings; end
    atContact = isnan(tl) && nr == 0 && strcmp(out.stop_kind, 'safety') && contains(out.reason, 'contact check');
    if atContact                                   % kit min_resistance stop before the first logged reading
        late = 0;
        where = 'after the fault (contact check, 0 readings)';
    else
        late = tl - t0f;
    end
    f = local_req(f, late <= lim, sprintf('%s: last reading %.1f s %s (limit %g s)', what, late, where, lim));
    txt{end + 1} = sprintf('%s -> %s +%.1f s%s', what, out.stop_kind, late, ...
        local_yes(atContact, ' (contact check, 0 readings)', '')); %#ok<AGROW>
    if doAna
        f = local_ana_ok(f, ana);
    end
end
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
function [out, ana, dirs] = local_sim(o, plan, over, ropts, analyze)
% One simulator run through RUN_SMTJ_HR (no filing) and SMTJ_HR_ANALYZE.
if nargin < 5; analyze = true; end
ropts.file = false;
ropts.analyze = false;
out = run_smtj_hr('sim', plan, over, ropts);
dirs = {};
if ~isempty(out.sim_dir); dirs = {out.sim_dir}; end
ana = [];
if analyze && ~isempty(out.run_dir)
    ad = '';
    if o.plots; ad = fullfile(out.sim_dir, 'analysis_selftest'); end
    ana = smtj_hr_analyze(out.run_dir, struct('out_dir', ad, 'plots', o.plots));
    for k = 1:numel(ana.lines)
        fprintf('SMTJ HR ANA %s\n', ana.lines{k});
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

function tStart = local_stop_rest(runDir)
% Start (first reading) of the rest a run stopped in [s]; NaN without data or
% when the last reading is not a rest reading.
tStart = NaN;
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
end

function c = local_closed_hr_cfg()
c = device_018S_R4C4_hr();
c.safety.compliance_confirmed = false;
c.safety.limits_confirmed = false;
end

function v = local_plan_vmax(p)
% Largest |bias| a plan applies: check ladders and contact, holds, V_ref plus
% the largest p-curve delta or Gibbs dmax / calibration delta.
v = 0;
for k = 1:numel(p.segs)
    s = p.segs(k);
    switch s.kind
        case 'check'
            x = max([abs(s.params.biases_V(:)); abs(s.params.contact_V)]);
        case 'pcurve'
            x = abs(s.V) + max(abs(s.params.delta_mV)) / 1e3;
        case 'gibbs'
            x = abs(s.V) + max(s.params.dmax_mV, max(abs(s.params.cal_delta_mV))) / 1e3;
        otherwise
            x = abs(s.V);
    end
    v = max(v, x);
end
end

function v = local_approved_V(name, prepV)
% Largest approved bias per plan (smtj_hr_spec_table, approved 2026-12-06 21:34).
switch name
    case {'hr_prob_small', 'hr_prob'}
        v = 1.04;
        if ~isempty(prepV); v = max(v, prepV); end
    case {'hr_ising_small', 'hr_ising', 'hr_ising_beta'}
        v = 1.06;
    case {'hr_prep', 'hr_mlw_small', 'hr_mlw'}
        v = 1.5;
    otherwise
        v = 1.0;
end
end

function p = local_rtn()
% 10 % telegraph noise, tau 1 s, stationary P(high) = 1 / (1 + exp(-(V + 0.6) / 0.5))
p = struct('rtn_rel', 0.1, 'rtn_tau_s', 1, 'rtn_V0', -0.6, 'rtn_Vs', 0.5);
end

function p = local_prog()
% A programmable cell: the two branches differ (8 and 6 uS at |V| = 1 V).
p = struct('G_quiet_S', 8e-6, 'G_active_S', 6e-6);
end

function a = local_merge(a, b)
f = fieldnames(b);
for k = 1:numel(f)
    a.(f{k}) = b.(f{k});
end
end

function s = local_yes(tf, a, b)
if tf; s = a; else; s = b; end
end

function s = local_cut(s, n)
if numel(s) > n; s = [s(1:n - 3) '...']; end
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
