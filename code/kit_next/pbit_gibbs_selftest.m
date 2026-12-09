function ok = pbit_gibbs_selftest(opt)
%PBIT_GIBBS_SELFTEST  Self-test of the gibbs phase (time-multiplexed Ising) and PBIT_GIBBS_REPORT.
%
%   ok = PBIT_GIBBS_SELFTEST()     runs every check
%   ok = PBIT_GIBBS_SELFTEST(opt)  options (struct; an unknown field is an
%                                  error): checks (default all of 'report',
%                                  'plans', 'refusal', 'sim', 'open', 'drop')
%
%   Checks (never the instrument: every run is 'sim', on the R4C5 stand-in):
%     report   PBIT_GIBBS_REPORT on a synthetic run written here (ideal Gibbs
%              chains, 300 sweeps): the 2-spin F block is 'match' or 'near' to
%              Boltzmann, P_cal = P_B (no clipping), |<m1 m2> - tanh 1| < 0.1;
%              the AF block has <m1 m2> < -0.6; F vs AF is 'clear'; a block
%              whose updates always go up is 'off'; the AND problem's P_B puts
%              0.986 on its four valid states; the files are written.
%     plans    PBIT_R4C5_PLANS('ising'): 'aba' gives check, F1, check, AF,
%              check, F2, check with ceiling 1.30 V, budget 3200 s, seed 51;
%              'and3' a 3-spin block; refusals: no w_V, V50_V outside [v_lo,
%              v_hi], w_V too small, set_V too high, a plan above 3200 s, an
%              ising option with another plan.
%     refusal  RUN_PBIT_PLAN refuses before any bias: asymmetric J, a nonzero
%              diagonal, set_V with the RESET sign, v_lo >= v_hi, n = 9,
%              detect not rise / drop, detect drop with theta 1,
%              r_pre_min_Ohm < 0, r_pre_min_Ohm >= r_pre_max_Ohm; v_hi
%              above plan.ceiling_V (run_pbit_plan:AboveCeiling).
%     sim      plan 'ising' 'aba' with 20 sweeps on the stand-in with the
%              calibration V50 (0.95 V, w 0.08 V): completes, 120 updates,
%              <m1 m2> > 0.3 in F1 and F2 and < -0.3 in AF, F1 vs AF 'clear',
%              run files and report files written.
%     open     an open fault 60 s into the first block: the run ends on the
%              open stop criterion with the rows written so far, the last one
%              invalid.
%     drop     detect 'drop' on a SET-type stand-in (SET above 0.90 V at
%              0.4 Hz, so P = 0.55 in a 2 s attempt; RESET at negative bias):
%              block D1 (J 0, h [3 -3], reset_sign +1, set_V -1.30 V, pre_V
%              +1.20 V, theta 0.25, m0 [-1 +1], 16 sweeps) completes with 32
%              valid updates, spin 2 (attempt at v_lo 0.60 V) is never up,
%              spin 1 (at v_hi 1.20 V) is up in 20 to 90 % of its updates,
%              up means R_post / R_pre < 0.75; the report prints detect drop;
%              block D2 with r_pre_min_Ohm 1e4 keeps every spin (valid 0).
%   Prints GSELFTEST PASS|FAIL <check>: <details> and the total.
%
%   See also RUN_PBIT_TEST, RUN_PBIT_PLAN, PBIT_R4C5_PLANS, PBIT_GIBBS_REPORT.

narginchk(0, 1);
if nargin < 1 || isempty(opt); opt = struct(); end
o = struct('checks', {{'report', 'plans', 'refusal', 'sim', 'open', 'drop'}});
f = fieldnames(opt);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'pbit_gibbs_selftest:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opt.(f{k});
end
if ischar(o.checks) || isstring(o.checks); o.checks = cellstr(o.checks); end
t0 = tic;
fprintf('GSELFTEST started %s\n', char(datetime('now')));
C = struct('name', {}, 'pass', {}, 'details', {});
fns = struct('report', @local_report, 'plans', @local_plans, 'refusal', @local_refusal, ...
             'sim', @local_sim, 'open', @local_open, 'drop', @local_drop);
for k = 1:numel(o.checks)
    nm = char(o.checks{k});
    assert(isfield(fns, nm), 'pbit_gibbs_selftest:UnknownCheck', 'Unknown check "%s".', nm);
    fprintf('GSELFTEST %s ---------------------------------------------\n', nm);
    try
        C = fns.(nm)(C);
    catch ex
        C = local_check(C, nm, false, ['error: ' getReport(ex, 'extended', 'hyperlinks', 'off')]);
    end
end
nP = sum([C.pass]);
nF = numel(C) - nP;
fprintf('GSELFTEST TOTAL: %d pass, %d fail, %.0f s\n', nP, nF, toc(t0));
if nF > 0
    fprintf('GSELFTEST FAILED: %s\n', strjoin({C(~[C.pass]).name}, ', '));
end
ok = nF == 0;
end

% ========================================================================
function C = local_check(C, name, pass, details)
pass = ~isempty(pass) && all(logical(pass(:)));
C(end + 1) = struct('name', name, 'pass', pass, 'details', details);
if pass; tag = 'PASS'; else; tag = 'FAIL'; end
fprintf('GSELFTEST %s %s: %s\n', tag, name, details);
end

function so = local_standin()
% The R4C5 stand-in of the stage 3 / 4 rehearsals (bipolar write p-bit,
% V50 0.95 V, w 0.08 V), without jumps.
so = struct('polarity', -1, 'R_low_Ohm', 28, 'ratio', 1.6, 'V50_V', 0.95, 'W_V', 0.08, ...
            'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
            'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
            'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0, 'jump_R_factor', 1.5, ...
            'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 61);
end

function g = local_gphase(varargin)
% A valid 2-spin gibbs phase; name / value pairs override it.
g = struct('type', 'gibbs', 'name', 'T', 'J', [0 1; 1 0], 'V50_V', 0.95, 'w_V', 0.08, ...
           'set_V', 0.9, 'v_lo', 0.7, 'v_hi', 1.2, 'n_sweeps', 1);
for k = 1:2:numel(varargin)
    g.(varargin{k}) = varargin{k + 1};
end
end

function id = local_err_id(f)
% Identifier of the error f() throws ('' when none).
id = '';
try
    f();
catch ex
    id = ex.identifier;
end
end

% ========================================================================
function C = local_report(C)
d = tempname;
mkdir(d);
cleanup = onCleanup(@() rmdir(d, 's'));
rs = RandStream('mt19937ar', 'Seed', 5);
F = [0 1; 1 0];
sp = struct('name', {'F', 'AF', 'UP'}, 'phase_index', {2, 4, 6}, 'J', {F, -F, F}, ...
            'h', {[0 0], [0 0], [0 0]}, 'mode', {'ideal', 'ideal', 'up'});
T = table();
for b = 1:numel(sp)
    T = [T; local_synth(d, sp(b), 300, rs)]; %#ok<AGROW>
end
writetable(T, fullfile(d, 'pbit_gibbs.csv'));
out = fullfile(d, 'report');
G = pbit_gibbs_report(d, out, struct('n_boot', 200));
B = G.blocks;
nm = {B.name};
bF = B(strcmp(nm, 'F'));
bA = B(strcmp(nm, 'AF'));
bU = B(strcmp(nm, 'UP'));
C = local_check(C, 'report blocks', numel(B) == 3 && isscalar(bF) && isscalar(bA) && isscalar(bU), ...
                sprintf('blocks %s', strjoin(nm, ', ')));
C = local_check(C, 'report F Boltzmann', any(strcmp(bF.lab_B, {'match', 'near'})) && ...
                max(abs(bF.P_cal - bF.P_B)) < 1e-9 && abs(bF.mm_mean - tanh(1)) < 0.1, sprintf( ...
                'tvd %.3f (base95 %.3f) %s, max |P_cal - P_B| %.2g, <m1 m2> %.3f (tanh 1 = %.3f)', ...
                bF.tvd_B, bF.b95_B, bF.lab_B, max(abs(bF.P_cal - bF.P_B)), bF.mm_mean, tanh(1)));
C = local_check(C, 'report F effective', any(strcmp(bF.lab_eff, {'match', 'near'})), ...
                sprintf('tvd_eff %.3f (base95 %.3f) %s', bF.tvd_eff, bF.b95_eff, bF.lab_eff));
C = local_check(C, 'report AF', bA.mm_mean < -0.6, sprintf('<m1 m2> %.3f, tvd %.3f %s', ...
                bA.mm_mean, bA.tvd_B, bA.lab_B));
pr = G.pairs(strcmp({G.pairs.a}, 'F') & strcmp({G.pairs.b}, 'AF'));
C = local_check(C, 'report pair F vs AF', isscalar(pr) && strcmp(pr.label, 'clear'), ...
                sprintf('G %.1f, df %d, p %.3g, %s', pr.G, pr.df, pr.p, pr.label));
C = local_check(C, 'report always-up block', strcmp(bU.lab_B, 'off') && bU.P_emp(4) > 0.99, ...
                sprintf('tvd %.3f %s, P_emp(uu) %.3f', bU.tvd_B, bU.lab_B, bU.P_emp(4)));
P = smtj_ising_exact([0 -1 2; -1 0 2; 2 2 0], [1 1 -2], 1);
pv = sum(P([0 1 2 7] + 1));             % codes of (A, B, A AND B) = 000, 100, 010, 111 (spin 1 = A, the lowest bit)
C = local_check(C, 'report AND exact', abs(pv - 0.9865) < 5e-4, sprintf('P(valid) %.4f', pv));
miss = {};
for f = {'gibbs_summary.txt', 'gibbs_states.csv', 'gibbs_pv.csv', 'gibbs_report.png'}
    if exist(fullfile(out, f{1}), 'file') ~= 2; miss{end + 1} = f{1}; end %#ok<AGROW>
end
C = local_check(C, 'report files', isempty(miss), sprintf('missing: %s', strjoin(miss, ', ')));
fprintf('GSELFTEST report lines:\n');
fprintf('  %s\n', G.lines{:});
clear cleanup
end

function T = local_synth(d, s, nSweeps, rs)
% Rows of pbit_gibbs.csv and the block JSON of a synthetic block: an ideal
% Gibbs chain (P_up = the logistic at the applied |V|) or every update up.
n = 2;
V50 = 1.0;
w = 0.05;
m = [-1 1];
js = struct('name', s.name, 'phase_index', s.phase_index, 'n', n, 'J', s.J, 'h', s.h, 'beta', 1, ...
            'V50_V', V50, 'w_V', w, 'set_V', 0.9, 'set_s', 5, 'reset_s', 2, 'reset_sign', -1, ...
            'v_lo', 0.7, 'v_hi', 1.3, 'n_sweeps', nSweeps, 'order', 'sequential', 'm0', m, ...
            'theta', 0.15, 'r_pre_max_Ohm', NaN, 'settle_s', 0.5, 'seed', 1);
fid = fopen(fullfile(d, sprintf('pbit_gibbs_block_%d_%s.json', s.phase_index, s.name)), 'w');
fprintf(fid, '%s\n', jsonencode(js));
fclose(fid);
N = nSweeps * n;
c = cell(N, 23);
u = 0;
for sw = 1:nSweeps
    for i = 1:n
        u = u + 1;
        I = s.h(i) + s.J(i, :) * m.';
        Vr = V50 + 2 * w * I;
        Va = round(min(max(Vr, 0.7), 1.3), 3);
        p = 1 / (1 + exp(-(Va - V50) / w));
        if strcmp(s.mode, 'up'); p = 1; end
        mo = m(i);
        m(i) = 2 * double(rand(rs) < p) - 1;
        Rpost = 30 * (1 + 0.6 * (m(i) > 0));
        st = 'dd';
        st(m > 0) = 'u';
        c(u, :) = {u, s.phase_index, s.name, sw, u, i, I, Vr, Va, -Va, 0, 1 / (1 + exp(-2 * I)), p, ...
                   30, Rpost, Rpost / 30, 1, mo, m(i), st, sum((m + 1) / 2 .* [1 2]), 2 * u - 1, 2 * u};
    end
end
T = cell2table(c, 'VariableNames', {'timestamp_s', 'phase_index', 'block', 'sweep', 'update_index', ...
    'spin', 'field_I', 'V_raw_V', 'V_abs_V', 'bias_V', 'clipped', 'P_ideal', 'P_cal', 'R_pre_Ohm', ...
    'R_post_Ohm', 'ratio', 'valid', 'm_old', 'm_new', 'state', 'code', 'set_hold', 'attempt_hold'});
end

% ========================================================================
function C = local_plans(C)
p = pbit_r4c5_plans('ising', struct('V50_V', 0.95, 'w_V', 0.08));
ty = cellfun(@(q) q.type, p.phases, 'UniformOutput', false);
g = p.phases(strcmp(ty, 'gibbs'));
nm = cellfun(@(q) q.name, g, 'UniformOutput', false);
okJ = numel(g) == 3 && isequal(g{1}.J, [0 1; 1 0]) && isequal(g{2}.J, [0 -1; -1 0]) && ...
      isequal(g{3}.J, [0 1; 1 0]);
C = local_check(C, 'plans ising aba', isequal(ty, {'check', 'gibbs', 'check', 'gibbs', 'check', ...
                'gibbs', 'check'}) && okJ && isequal(nm, {'F1', 'AF', 'F2'}) && ...
                abs(p.ceiling_V - 1.30) < 1e-12 && p.budget_s == 3200 && p.seed == 51 && ...
                strcmp(p.label, 'ising') && g{1}.n_sweeps == 40 && abs(g{1}.set_V - 0.9) < 1e-12, ...
                sprintf('phases %s, blocks %s, ceiling %.2f V, budget %d s, seed %d', strjoin(ty, ' '), ...
                strjoin(nm, ' '), p.ceiling_V, p.budget_s, p.seed));
p3 = pbit_r4c5_plans('ising', struct('V50_V', 0.95, 'w_V', 0.08, 'problem', 'and3', 'beta', 0.5));
C = local_check(C, 'plans ising and3', numel(p3.phases) == 3 && isequal(size(p3.phases{2}.J), [3 3]) && ...
                isequal(p3.phases{2}.h, [1 1 -2]) && p3.phases{2}.beta == 0.5, ...
                sprintf('%d phases, J %s, budget %d s', numel(p3.phases), mat2str(p3.phases{2}.J), p3.budget_s));
cases = {'no w_V', struct('V50_V', 0.95), 'pbit_r4c5_plans:NoCalibration'; ...
         'V50 above v_hi', struct('V50_V', 1.35, 'w_V', 0.08), 'pbit_r4c5_plans:BadV50'; ...
         'w too small', struct('V50_V', 0.95, 'w_V', 0.001), 'pbit_r4c5_plans:BadW'; ...
         'set_V too high', struct('V50_V', 0.95, 'w_V', 0.08, 'set_V', 1.3), 'pbit_r4c5_plans:BadSetV'; ...
         'too long', struct('V50_V', 0.95, 'w_V', 0.08, 'n_sweeps', 100), 'pbit_r4c5_plans:TooLong'};
for k = 1:size(cases, 1)
    id = local_err_id(@() pbit_r4c5_plans('ising', cases{k, 2}));
    C = local_check(C, ['plans refuse ' cases{k, 1}], strcmp(id, cases{k, 3}), sprintf('error id "%s"', id));
end
id = local_err_id(@() pbit_r4c5_plans('pv', struct('set_V', 0.9, 'beta', 1)));
C = local_check(C, 'plans refuse ising option on pv', strcmp(id, 'pbit_r4c5_plans:IsingOnly'), ...
                sprintf('error id "%s"', id));
end


% ========================================================================
function C = local_refusal(C)
% RUN_PBIT_PLAN must refuse each bad gibbs phase before any bias (no run folder).
base = struct('ceiling_V', 1.2, 'label', 'gselftest', 'seed', 7);
cases = {'asymmetric J', local_gphase('J', [0 1; 0.5 0]); ...
         'nonzero diagonal', local_gphase('J', [1 1; 1 0]); ...
         'set_V with the RESET sign', local_gphase('set_V', -0.9); ...
         'v_lo >= v_hi', local_gphase('v_lo', 1.2); ...
         'n = 9', local_gphase('J', zeros(9)); ...
         'detect not rise / drop', local_gphase('detect', 'up'); ...
         'detect drop with theta 1', local_gphase('detect', 'drop', 'theta', 1); ...
         'r_pre_min_Ohm < 0', local_gphase('r_pre_min_Ohm', -5); ...
         'r_pre_min_Ohm >= r_pre_max_Ohm', local_gphase('r_pre_min_Ohm', 60, 'r_pre_max_Ohm', 50)};
for k = 1:size(cases, 1)
    plan = base;
    plan.phases = {struct('type', 'check'), cases{k, 2}};
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, local_standin());
    C = local_check(C, ['refusal ' cases{k, 1}], strcmp(out.status, 'refused') && ...
                    contains(out.reason, 'BadParameter') && isempty(out.run_dir), ...
                    sprintf('status %s, run dir "%s", reason: %s', out.status, out.run_dir, out.reason));
end
plan = base;
plan.phases = {struct('type', 'check'), local_gphase('v_hi', 1.3)};
id = local_err_id(@() run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, local_standin()));
C = local_check(C, 'refusal v_hi above the plan ceiling', strcmp(id, 'run_pbit_plan:AboveCeiling'), ...
                sprintf('error id "%s"', id));
end

% ========================================================================
function C = local_sim(C)
% The 'aba' plan (20 sweeps a block) on the stand-in with its own calibration.
p = pbit_r4c5_plans('ising', struct('V50_V', 0.95, 'w_V', 0.08, 'n_sweeps', 20));
out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', p, 0.105, local_standin());
fprintf('GSELFTEST sim dir: %s\n', out.sim_dir);
ng = local_num(out.summary, 'n_gibbs');
C = local_check(C, 'sim run', strcmp(out.status, 'completed') && ng == 120, ...
                sprintf('status %s, %g updates (120 planned), reason: %s', out.status, ng, out.reason));
nJ = 0;
hasCsv = false;
if ~isempty(out.run_dir)
    nJ = numel(dir(fullfile(out.run_dir, 'pbit_gibbs_block_*.json')));
    hasCsv = exist(fullfile(out.run_dir, 'pbit_gibbs.csv'), 'file') == 2;
end
C = local_check(C, 'sim run files', hasCsv && nJ == 3, ...
                sprintf('run %s: pbit_gibbs.csv %d, %d block files', out.run_dir, hasCsv, nJ));
d = tempname;
mkdir(d);
cleanup = onCleanup(@() rmdir(d, 's'));
G = pbit_gibbs_report(out.run_dir, d, struct('n_boot', 100));
B = G.blocks;
mm = [local_mm(B, 'F1'), local_mm(B, 'AF'), local_mm(B, 'F2')];
C = local_check(C, 'sim blocks', mm(1) > 0.3 && mm(2) < -0.3 && mm(3) > 0.3, ...
                sprintf('<m1 m2> F1 %.3f, AF %.3f, F2 %.3f (exact +-%.3f)', mm, tanh(1)));
[lab, txt] = local_pair(G, 'F1', 'AF');
C = local_check(C, 'sim pair F1 vs AF', strcmp(lab, 'clear'), txt);
[lab, txt] = local_pair(G, 'F1', 'F2');
C = local_check(C, 'sim pair F1 vs F2', ~isempty(lab) && ~strcmp(lab, 'clear'), txt);
miss = {};
for f = {'gibbs_summary.txt', 'gibbs_states.csv', 'gibbs_pv.csv', 'gibbs_report.png'}
    if exist(fullfile(d, f{1}), 'file') ~= 2; miss{end + 1} = f{1}; end %#ok<AGROW>
end
C = local_check(C, 'sim report files', isempty(miss), sprintf('missing: %s', strjoin(miss, ', ')));
fprintf('GSELFTEST sim report lines:\n');
fprintf('  %s\n', G.lines{:});
clear cleanup
end

function v = local_mm(B, name)
% <m1 m2> of the block called name (NaN when there is none).
v = NaN;
b = B(strcmp({B.name}, name));
if isscalar(b); v = b.mm_mean; end
end

function [lab, txt] = local_pair(G, a, b)
% Label and text of the pair test of blocks a and b (either order).
lab = '';
txt = sprintf('no pair %s / %s', a, b);
if isempty(G.pairs); return; end
pa = {G.pairs.a};
pb = {G.pairs.b};
pr = G.pairs((strcmp(pa, a) & strcmp(pb, b)) | (strcmp(pa, b) & strcmp(pb, a)));
if ~isscalar(pr); return; end
lab = pr.label;
txt = sprintf('G %.1f, df %d, p %.3g, %s', pr.G, pr.df, pr.p, pr.label);
end

% ========================================================================
function C = local_open(C)
% An open fault 60 s into the first block of the 'f' plan.
p = pbit_r4c5_plans('ising', struct('V50_V', 0.95, 'w_V', 0.08, 'n_sweeps', 20, 'problem', 'f'));
so = local_standin();
so.fault = 'open';
so.fault_after_s = 60;
out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', p, 0.105, so);
fprintf('GSELFTEST sim dir: %s\n', out.sim_dir);
kind = local_str(out.summary, 'stop_kind');
nRow = 0;
lastValid = NaN;
f = fullfile(out.run_dir, 'pbit_gibbs.csv');
if ~isempty(out.run_dir) && exist(f, 'file') == 2
    T = readtable(f, 'TextType', 'string');
    nRow = height(T);
    if nRow > 0; lastValid = T.valid(end); end
end
pass = strcmp(out.status, 'aborted') && strcmp(kind, 'safety') && startsWith(out.reason, 'stop criterion') && ...
       (contains(out.reason, 'open') || contains(out.reason, 'contact')) && nRow >= 1 && lastValid == 0;
C = local_check(C, 'open stop', pass, sprintf('status %s, stop %s, reason: %s; %d rows, last valid %g', ...
                out.status, kind, out.reason, nRow, lastValid));
end

function v = local_num(s, f)
v = NaN;
if isstruct(s) && isfield(s, f) && isnumeric(s.(f)) && isscalar(s.(f)); v = double(s.(f)); end
end

function v = local_str(s, f)
v = '';
if isstruct(s) && isfield(s, f); v = char(string(s.(f))); end
end

% ========================================================================
function C = local_drop(C)
% detect 'drop' on a SET-type stand-in: block D1 samples, block D2 keeps.
so = local_standin();
so.set_V = 0.90;                  % SET above 0.90 V (mirrored) at 0.4 Hz
so.set_state_hz = 0.4;
g = local_gphase('name', 'D1', 'J', zeros(2), 'h', [3 -3], 'reset_sign', 1, 'set_V', -1.3, ...
                 'set_s', 3, 'pre_V', 1.2, 'v_lo', 0.6, 'v_hi', 1.2, 'detect', 'drop', 'theta', 0.25, ...
                 'n_sweeps', 16, 'm0', [-1 1]);
plan = struct('ceiling_V', 1.3, 'label', 'gselftest', 'seed', 11);
plan.phases = {struct('type', 'check'), g};
out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, so);
fprintf('GSELFTEST sim dir: %s\n', out.sim_dir);
T = local_gcsv(out.run_dir);
nV = 0;
if ~isempty(T); nV = nnz(T.valid == 1); end
C = local_check(C, 'drop run', strcmp(out.status, 'completed') && height(T) == 32 && nV == 32, ...
                sprintf('status %s, %d rows (32 planned), %d valid, reason: %s', out.status, height(T), ...
                        nV, out.reason));
if isempty(T); return; end
s1 = T.spin == 1 & T.valid == 1;
s2 = T.spin == 2 & T.valid == 1;
f1 = mean(T.m_new(s1) == 1);
C = local_check(C, 'drop spins', nnz(s2) > 0 && all(T.m_new(s2) == -1) && f1 >= 0.2 && f1 <= 0.9, ...
                sprintf('spin 2 up %d of %d, spin 1 up fraction %.2f (stand-in 0.55)', ...
                        nnz(T.m_new(s2) == 1), nnz(s2), f1));
up = T.valid == 1 & T.m_new == 1;
dn = T.valid == 1 & T.m_new == -1;
C = local_check(C, 'drop rule', all(T.ratio(up) < 0.75) && all(T.ratio(dn) >= 0.75), ...
                sprintf('ratio up max %.3f, down min %.3f', max([T.ratio(up); -Inf]), ...
                        min([T.ratio(dn); Inf])));
d = tempname;
mkdir(d);
cleanup = onCleanup(@() rmdir(d, 's'));
G = pbit_gibbs_report(out.run_dir, d, struct('n_boot', 50));
hit = any(contains(G.lines, 'BLOCK D1') & contains(G.lines, 'detect drop'));
C = local_check(C, 'drop report', hit, sprintf('%d report lines, detect drop shown %d', numel(G.lines), hit));
clear cleanup
g2 = g;
g2.name = 'D2';
g2.n_sweeps = 2;
g2.r_pre_min_Ohm = 1e4;
plan.phases = {struct('type', 'check'), g2};
out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, so);
fprintf('GSELFTEST sim dir: %s\n', out.sim_dir);
T = local_gcsv(out.run_dir);
pass = false;
txt = sprintf('status %s, no pbit_gibbs.csv, reason: %s', out.status, out.reason);
if ~isempty(T)
    pass = strcmp(out.status, 'completed') && height(T) == 4 && all(T.valid == 0) && ...
           all(T.m_new == T.m_old) && all(T.state == "du");
    txt = sprintf('status %s, %d rows, valid %d, states %s', out.status, height(T), nnz(T.valid == 1), ...
                  strjoin(cellstr(T.state), ' '));
end
C = local_check(C, 'drop r_pre_min keeps', pass, txt);
end

function T = local_gcsv(runDir)
% pbit_gibbs.csv of a run (empty table when there is none).
T = table();
if isempty(runDir); return; end
f = fullfile(runDir, 'pbit_gibbs.csv');
if exist(f, 'file') == 2; T = readtable(f, 'TextType', 'string'); end
end
