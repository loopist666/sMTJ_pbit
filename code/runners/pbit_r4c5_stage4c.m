% pbit_r4c5_stage4c.m -- Stage 4c of the R4C5 p-bit campaign (spec table
% smtj_r4c5_stage4c_spec_table.md): the pre-RESET protocol. A sequence of pv
% plans (default A1 / B / A2), each PBIT_R4C5_PLANS('pv', set_V / v_list /
% n_per / pre_V / pre_s) (compliance 105 mA, reads / contact at -10 mV):
% check; n_per blocks x [pre-RESET hold pre_V pre_s, check, SET hold set_V 5 s,
% check, RESET attempt -|V| 2 s, check], each block a random order of v_list.
% Questions: does a full RESET before every SET give a reproducible SET state
% (no creep) and a binary write p-bit P(|V|) again (A1 vs pv_b / 4a)? Does
% set_V move the curve (B vs A1) and does it come back (A2 vs A1)? How does
% the read after a switched attempt grow with |V| (multi-level write)?
% Stops inside each plan (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for
% 5 s, 50 compliance hits in a row, |I| > 135 mA; the budget ends it early; no
% stop on a jump. A kit stop ends the sequence. Exploration mode (user
% 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   c4Mode    'sim' (default): PbitSimDevice stand-in, temporary folders; 'real':
%             the 4200A, only after the spec table
%   c4Seq     struct array name / set_V / pre_V / pre_s (default A1 +1.20 V, B
%             +1.00 V, A2 +1.20 V, each pre-RESET -1.30 V 2 s)
%   c4VList   RESET attempt |V| levels [V] (default 0.76:0.04:1.16)
%   c4NPer    attempts per level (default 6)
%   c4RefB    optional run folder of pv_b (A1 is compared with it)
%   c4Ref4a   optional run folder of the fine pv 4a (A1 is compared with it)
%   c4SimV50  sim only: V50 of the stand-in per run [V] (default [1.00 0.90 1.00])
%   c4SimW    sim only: w of the stand-in [V] (default 0.010)
%   c4Path    sim only: a folder put first on the path (draft kit files)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('c4Mode', 'var'); c4Mode = 'sim'; end
if ~exist('c4Seq', 'var')
    c4Seq = struct('name', {'A1', 'B', 'A2'}, 'set_V', {1.20, 1.00, 1.20}, 'pre_V', {-1.30, -1.30, -1.30}, ...
                   'pre_s', {2, 2, 2});
end
if ~exist('c4VList', 'var'); c4VList = 0.76:0.04:1.16; end
if ~exist('c4NPer', 'var'); c4NPer = 6; end
if ~exist('c4RefB', 'var'); c4RefB = ''; end
if ~exist('c4Ref4a', 'var'); c4Ref4a = ''; end
if ~exist('c4SimV50', 'var'); c4SimV50 = [1.00 0.90 1.00]; end
if ~exist('c4SimW', 'var'); c4SimW = 0.010; end
if ~exist('c4Path', 'var'); c4Path = ''; end
assert(any(strcmp(c4Mode, {'sim', 'real'})), 'pbit_r4c5_stage4c:Mode', 'c4Mode must be ''sim'' or ''real''.');
assert(isstruct(c4Seq) && ~isempty(c4Seq) && all(isfield(c4Seq, {'name', 'set_V', 'pre_V', 'pre_s'})), ...
       'pbit_r4c5_stage4c:Seq', 'c4Seq is a struct array with name / set_V / pre_V / pre_s.');
assert(isempty(c4Path) || (strcmp(c4Mode, 'sim') && isfolder(c4Path)), 'pbit_r4c5_stage4c:Path', ...
       'c4Path is an existing folder and only allowed in sim mode.');
assert(isempty(c4RefB) || isfolder(c4RefB), 'pbit_r4c5_stage4c:Ref', 'c4RefB must be a folder.');
assert(isempty(c4Ref4a) || isfolder(c4Ref4a), 'pbit_r4c5_stage4c:Ref', 'c4Ref4a must be a folder.');
if ~isempty(c4Path); addpath(c4Path, '-begin'); end
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
nRun = numel(c4Seq);
if isscalar(c4SimV50); c4SimV50 = repmat(c4SimV50, 1, nRun); end
plans = cell(1, nRun);
for r = 1:nRun                              % every plan is built (and checked) before any bias
    q = c4Seq(r);
    po = struct('set_V', q.set_V, 'v_list', c4VList, 'n_per', c4NPer);
    if isfinite(q.pre_V); po.pre_V = q.pre_V; po.pre_s = q.pre_s; end
    plans{r} = pbit_r4c5_plans('pv', po);
end
fprintf('STAGE4C mode %s, %d runs, |V| %s, %d per level, start %s\n', c4Mode, nRun, ...
        mat2str(round(c4VList, 3)), c4NPer, char(datetime('now')));
for r = 1:nRun
    fprintf('STAGE4C plan %s: set_V %+.3f V, pre_V %+.3f V for %g s, ceiling %.2f V, budget %d s, %d phases\n', ...
            c4Seq(r).name, c4Seq(r).set_V, c4Seq(r).pre_V, c4Seq(r).pre_s, plans{r}.ceiling_V, ...
            plans{r}.budget_s, numel(plans{r}.phases));
end
fprintf('STAGE4C kit: %s | %s | %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'), ...
        which('pbit_r4c5_plans'), which('pbit_write_report'));
refs = struct('B', [], 'a4', []);
try
    if ~isempty(c4RefB); refs.B = pbit_write_report(c4RefB, '', struct('kind', 'pv')); end
    if ~isempty(c4Ref4a); refs.a4 = pbit_write_report(c4Ref4a, '', struct('kind', 'pv')); end
catch ex
    fprintf('REF failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
end
Ws = cell(1, nRun);
summ = {};
for r = 1:nRun
    q = c4Seq(r);
    tag = q.name;
    % Simulator stand-in (sim only): the stage 3 model with the V50 / w of this run.
    bip = struct('polarity', -1, 'R_low_Ohm', 28, 'ratio', 1.6, 'V50_V', c4SimV50(r), 'W_V', c4SimW, ...
                 'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
                 'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
                 'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
                 'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 70 + r);
    fprintf('\nSTAGE4C run %s start %s\n', tag, char(datetime('now')));
    if strcmp(c4Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage4c:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plans{r}, 0.105);
    else
        fprintf('STAGE4C sim stand-in: %s\n', jsonencode(bip));
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plans{r}, 0.105, bip);
    end
    fprintf('RESULT %s status=%s\n', tag, out.status);
    fprintf('RESULT %s reason=%s\n', tag, out.reason);
    fprintf('RESULT %s run_dir=%s\n', tag, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', tag, out.dataset_dir);
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = out.dataset_dir;
        if isempty(oDir)                                       % never into data/raw
            oDir = fullfile(S, 'hw', sprintf('c4_%s_%s_%s', c4Mode, tag, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
        end
        ttl = sprintf('018S R4C5 stage 4c %s: pre %+.2f V %g s, SET %+.2f V (%s)', tag, q.pre_V, q.pre_s, ...
                      q.set_V, c4Mode);
        wo = struct('kind', 'pv', 'title', ttl, 'pv_attempts', 'after_set');
        ref = [];
        if strcmp(tag, 'A1') && ~isempty(refs.B); ref = refs.B; end
        if any(strcmp(tag, {'B', 'A2'})) && ~isempty(Ws{1}); ref = Ws{1}; end
        if ~isempty(ref); wo.pv_ref = ref; end
        try
            W = pbit_write_report(out.run_dir, oDir, wo);
            Ws{r} = W;
            for j = 1:numel(W.lines)
                fprintf('WR %s %s\n', tag, W.lines{j});
            end
        catch ex
            fprintf('WR %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
        fprintf('RESULT %s report_dir=%s\n', tag, oDir);
        if ~isempty(Ws{r})
            try
                L = local_explore(Ws{r});
                for j = 1:numel(L)
                    fprintf('C4 %s %s\n', tag, L{j});
                end
                summ = [summ, strcat({[tag ' ']}, L(startsWith(L, {'curve', 'SET reads', 'pre-RESET', 'halves', 'ratio classes'})))]; %#ok<AGROW>
            catch ex
                fprintf('C4 %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
            end
            try
                summ = [summ, local_cmp_lines(tag, Ws{r}, out.run_dir, refs, Ws)]; %#ok<AGROW>
            catch ex
                fprintf('CMP %s failed: %s\n', tag, getReport(ex, 'extended', 'hyperlinks', 'off'));
            end
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE4C %s ended on a kit stop or an error (status %s: %s); the sequence ends.\n', tag, ...
                out.status, out.reason);
        summ{end + 1} = sprintf('STOP %s: status %s, %s', tag, out.status, out.reason); %#ok<SAGROW>
        break;
    elseif ~strcmp(out.reason, goal)
        summ{end + 1} = sprintf('NOTE %s not every goal reached: %s', tag, out.reason); %#ok<SAGROW>
    end
end
summ = [summ, local_final(Ws, c4Seq)];
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE4C end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

% ------------------------------------------------------------------------
function [a, pre, s] = local_idx(H)
% Attempts (negative holds right after a positive hold, with a finite ratio),
% the other negative holds (pre-RESET) and the positive (SET) holds.
neg = H.bias_V < 0;
pos = H.bias_V > 0;
att = neg & [false; pos(1:end - 1)];
a = find(att & isfinite(H.ratio));
pre = find(neg & ~att);
s = find(pos);
end

function L = local_explore(W)
% Exploration lines of one pv run (descriptive, loose): the curve, the SET
% reads (the read before every attempt) and their trend, the pre-RESET holds,
% the two halves, an R_pre split, ratio classes and the multi-level read after
% the switched attempts. Switched: ratio > 1.15 (theta 0.15).
H = W.holds;
F = W.pv.fit;
[a, pre, s] = local_idx(H);
if isempty(a)
    L = {'curve: no attempt with a finite ratio'};
    return;
end
v = round(abs(H.bias_V(a)), 3);
r = H.ratio(a);
sw = r > 1.15;
rs = H.R_pre_Ohm(a);
uv = unique(v).';
n = numel(a);
L = {};
parts = arrayfun(@(u) sprintf('%.2f %d/%d', u, sum(sw(v == u)), sum(v == u)), uv, 'UniformOutput', false);
L{end + 1} = sprintf('curve: V50 %.4f V (%.4f..%.4f), w %.3g V, side %s, n %d; P per |V|: %s', F.V50, ...
                     F.V50_lo, F.V50_hi, F.w, F.side, n, strjoin(parts, ', '));
[tp, pp] = local_trend(rs);
m = min(10, n);
L{end + 1} = sprintf(['SET reads (before every attempt): median %.2f Ohm, cv %.3f, range %.2f..%.2f; ' ...
                      'first / last %d median %.2f / %.2f; trend %+.3f %%/cycle (p %.3g); SET holds down ' ...
                      '(ratio < 1/1.15) %d/%d'], local_desc(rs), m, median(rs(1:m)), median(rs(end - m + 1:end)), ...
                     tp, pp, sum(H.ratio(s) < 1 / 1.15), numel(s));
if ~isempty(pre)
    rq = H.ratio(pre);
    rpo = H.R_post_Ohm(pre);
    [tq, pq] = local_trend(rpo);
    L{end + 1} = sprintf(['pre-RESET: n %d, ratio median %.3f (quartiles %.3f / %.3f), up (> 1.15) %d; reads ' ...
                          'after: median %.2f Ohm, cv %.3f, range %.2f..%.2f; trend %+.3f %%/cycle (p %.3g)'], ...
                         numel(pre), local_q(rq, 50), local_q(rq, 25), local_q(rq, 75), sum(rq > 1.15), ...
                         local_desc(rpo), tq, pq);
else
    L{end + 1} = 'pre-RESET: none';
end
h1 = (1:n).' <= floor(n / 2);
[c1, w1] = local_fit(v(h1), sw(h1));
[c2, w2] = local_fit(v(~h1), sw(~h1));
L{end + 1} = sprintf('halves (first | second half) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     local_rows(uv, v, sw, h1), c1, c2, w1, w2);
rm = median(rs);
lo = rs <= rm;
[c3, w3] = local_fit(v(lo), sw(lo));
[c4, w4] = local_fit(v(~lo), sw(~lo));
L{end + 1} = sprintf('R_pre split at %.2f Ohm (low | high) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     rm, local_rows(uv, v, sw, lo), c3, c4, w3, w4);
L{end + 1} = sprintf(['ratio classes (attempts): none <= 1.15 %d, mid 1.15..1.5 %d, full > 1.5 %d (of %d); ' ...
                      'median ratio of the switched %.3f'], sum(r <= 1.15), sum(r > 1.15 & r <= 1.5), ...
                     sum(r > 1.5), n, local_q(r(sw), 50));
parts = arrayfun(@(u) sprintf('%.2f %.3f/%.3f/%.3f', u, local_q(r(v == u), 25), local_q(r(v == u), 50), ...
                 local_q(r(v == u), 75)), uv, 'UniformOutput', false);
L{end + 1} = ['ratio per |V| (q1/median/q3): ' strjoin(parts, ', ')];
rp = H.R_post_Ohm(a);
k = sw & isfinite(rp) & rp > 0;
if nnz(k) >= 3
    parts = {};
    for u = uv
        j = k & v == u;
        if any(j)
            parts{end + 1} = sprintf('%.2f %.1f [%.1f..%.1f] n%d', u, median(rp(j)), local_q(rp(j), 25), ...
                                     local_q(rp(j), 75), nnz(j)); %#ok<AGROW>
        end
    end
    [rho, pr] = local_pearson(v(k), log(rp(k)));
    L{end + 1} = sprintf(['multi-level (read after the switched attempts, median [q1..q3] Ohm): %s; ' ...
                          'Pearson r(log R, |V|) %.3f (p %.3g, n %d)'], strjoin(parts, ', '), rho, pr, nnz(k));
else
    L{end + 1} = sprintf('multi-level: only %d switched attempts', nnz(k));
end
end

function L = local_cmp_lines(tag, W, runDir, refs, Ws)
% Curve comparisons: the one inside the report (A1 vs pv_b, the others vs the
% first run) and extra ones refitted here (A1 vs 4a, A2 vs B).
L = {};
if ~isempty(fieldnames(W.pv.compare))
    rn = 'A1';
    if strcmp(tag, 'A1'); rn = 'pv_b'; end
    L{end + 1} = local_cmp_text(tag, rn, W.pv.compare);
end
ex = cell(0, 2);
if strcmp(tag, 'A1') && ~isempty(refs.a4); ex(end + 1, :) = {'4a', refs.a4}; end
if strcmp(tag, 'A2') && numel(Ws) >= 2 && ~isempty(Ws{2}); ex(end + 1, :) = {'B', Ws{2}}; end
for k = 1:size(ex, 1)
    X = pbit_write_report(runDir, '', struct('kind', 'pv', 'pv_attempts', 'after_set', 'pv_ref', ex{k, 2}));
    L{end + 1} = local_cmp_text(tag, ex{k, 1}, X.pv.compare); %#ok<AGROW>
end
for k = 1:numel(L)
    fprintf('CMP %s\n', L{k});
end
end

function t = local_cmp_text(tag, rn, C)
t = sprintf(['compare %s vs %s: V50 %.4f -> %.4f V (dV50 %+.4f), common w %.3g V dV50 %+.4f, p1 %.3g, ' ...
             'p %.3g, overlap %d, shifted %d (%s)'], tag, rn, C.V50_ref, C.V50, C.dV50, C.w_common, ...
            C.dV50_common, C.p1, C.p, C.overlap, C.shifted, C.test);
end

function L = local_final(Ws, seq)
% Loose labels (exploration mode): crossing and SET creep per run (creep: SET
% read trend p <= 0.01 and |trend| >= 0.3 %/cycle); reproducible = A2 vs A1
% not shifted with a crossing in both; programmable = B vs A1 shifted; an
% Ising calibration proposal from A2 (else A1), w at least 10 mV.
L = {};
nm = {seq.name};
have = @(i) ~isempty(i) && i <= numel(Ws) && ~isempty(Ws{i});
cross = @(F) any(strcmp(F.side, {'fit', 'steep'}));
for i = 1:numel(seq)
    if ~have(i)
        L{end + 1} = sprintf('final %s: no report', nm{i}); %#ok<AGROW>
        continue;
    end
    F = Ws{i}.pv.fit;
    a = local_idx(Ws{i}.holds);
    [tp, pp] = local_trend(Ws{i}.holds.R_pre_Ohm(a));
    creep = isfinite(pp) && pp <= 0.01 && abs(tp) >= 0.3;
    L{end + 1} = sprintf(['final %s: crossing %d (side %s, V50 %.4f V, w %.3g V), SET read trend %+.3f %%/cycle ' ...
                          '(p %.3g) -> creep %d'], nm{i}, cross(F), F.side, F.V50, F.w, tp, pp, creep); %#ok<AGROW>
end
i1 = find(strcmp(nm, 'A1'), 1);
ib = find(strcmp(nm, 'B'), 1);
i2 = find(strcmp(nm, 'A2'), 1);
if have(i1) && have(i2) && i1 == 1 && ~isempty(fieldnames(Ws{i2}.pv.compare))
    C = Ws{i2}.pv.compare;
    rep = cross(Ws{i1}.pv.fit) && cross(Ws{i2}.pv.fit) && ~C.shifted;
    L{end + 1} = sprintf(['final reproducible (A2 vs A1 not shifted, both crossing): %d (dV50 %+.4f V, ' ...
                          'p1 %.3g, p %.3g)'], rep, C.dV50, C.p1, C.p);
else
    L{end + 1} = 'final reproducible: n/a';
end
if have(i1) && have(ib) && i1 == 1 && ~isempty(fieldnames(Ws{ib}.pv.compare))
    C = Ws{ib}.pv.compare;
    L{end + 1} = sprintf(['final programmable (B vs A1 shifted): %d (dV50 %+.4f V, common-w dV50 %+.4f V, ' ...
                          'p1 %.3g, p %.3g)'], C.shifted, C.dV50, C.dV50_common, C.p1, C.p);
else
    L{end + 1} = 'final programmable: n/a';
end
ic = [];
if have(i2) && cross(Ws{i2}.pv.fit)
    ic = i2;
elseif have(i1) && cross(Ws{i1}.pv.fit)
    ic = i1;
end
if ~isempty(ic)
    F = Ws{ic}.pv.fit;
    L{end + 1} = sprintf(['final Ising calibration proposal (from %s): V50 %.4f V, w %.4f V (fit w %.3g), ' ...
                          'v_lo %.4f, v_hi %.4f, set_V %+.2f, pre_V %+.2f, pre_s %g'], nm{ic}, F.V50, ...
                         max(F.w, 0.010), F.w, F.V50 - 0.15, F.V50 + 0.15, seq(ic).set_V, seq(ic).pre_V, ...
                         seq(ic).pre_s);
else
    L{end + 1} = 'final Ising calibration proposal: none (no crossing in A1 / A2)';
end
end

function d = local_desc(x)
% [median, cv, min, max] of the finite positive values of x (NaN when empty).
x = x(isfinite(x) & x > 0);
d = NaN(1, 4);
if isempty(x); return; end
d = [median(x), std(x) / mean(x), min(x), max(x)];
end

function q = local_q(x, p)
% p-th percentile of the finite values of x (NaN when empty).
x = x(isfinite(x));
q = NaN;
if ~isempty(x); q = prctile(x, p); end
end

function [pct, p] = local_trend(r)
% OLS slope of log R against the index, in % per step, and its two-sided p.
pct = NaN;
p = NaN;
y = log(r(:));
x = (1:numel(y)).';
u = isfinite(y);
if nnz(u) < 3; return; end
X = [ones(nnz(u), 1), x(u)];
b = X \ y(u);
e = y(u) - X * b;
df = nnz(u) - 2;
Ci = (X.' * X) \ eye(2);
t = b(2) / sqrt((e.' * e) / df * Ci(2, 2));
pct = 100 * (exp(b(2)) - 1);
p = betainc(df / (df + t ^ 2), df / 2, 0.5);
end

function [rho, p] = local_pearson(x, y)
% Pearson r and its two-sided p (t distribution through BETAINC).
rho = NaN;
p = NaN;
n = numel(x);
if n < 3 || numel(unique(x)) < 2 || numel(unique(y)) < 2; return; end
c = corrcoef(x(:), y(:));
rho = c(1, 2);
if abs(rho) >= 1; p = 0; return; end
t = rho * sqrt((n - 2) / (1 - rho ^ 2));
p = betainc((n - 2) / (n - 2 + t ^ 2), (n - 2) / 2, 0.5);
end

function s = local_rows(uv, v, sw, g)
% "level: k/n | k/n" of the group g and of the rest, per level.
parts = cell(1, numel(uv));
for k = 1:numel(uv)
    s1 = g & v == uv(k);
    s2 = ~g & v == uv(k);
    parts{k} = sprintf('%.2f: %d/%d | %d/%d', uv(k), sum(sw(s1)), sum(s1), sum(sw(s2)), sum(s2));
end
s = strjoin(parts, '; ');
end

function [c, w] = local_fit(v, y)
% Logistic maximum likelihood fit P = 1 / (1 + exp(-(v - c) / w)), w >= 2 mV;
% NaN with fewer than 4 attempts, no spread of v, or no crossing (all y equal).
c = NaN;
w = NaN;
if numel(v) < 4 || numel(unique(v)) < 2 || ~any(y) || all(y); return; end
nll = @(p) local_nll(p, v, y);
p = fminsearch(nll, [median(v), log(0.02)], optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000));
c = p(1);
w = max(exp(p(2)), 0.002);
end

function f = local_nll(p, v, y)
w = max(exp(p(2)), 0.002);
z = (v - p(1)) / w;
lp = -log1p(exp(-z));                 % log P
lq = -log1p(exp(z));                  % log (1 - P)
lp(z < -30) = z(z < -30);
lq(z > 30) = -z(z > 30);
f = -sum(y .* lp + (1 - y) .* lq);
end
