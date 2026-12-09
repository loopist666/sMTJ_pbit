function A = s14_analyze(Ms, oDir)
%S14_ANALYZE  Stage 14 (deep D write + one write cycle) analysis of one run tag.
%
%   A = S14_ANALYZE(Ms, oDir) reads measurement_data.csv of every sub run in
%   Ms (cell of the runner metadata M, in run order: run_dir, roles, ep, un,
%   utype, uep, uk, uV, todo, cfg, ph_out, tag, R_cal) and returns A with
%   fields tag, R_cal, cfg, lines, summary, label, png, D (one row per D write
%   that started), U (one row per write cycle that started), St (one row per D
%   ladder step), LV (one row per test bias), fit (s curve), pb (binary p-bit
%   fit), sep (level separation), rt / dt (read-hold traces after the test SET
%   / after the D write) and fin (long read hold [t R]).
%   Per D write: R_rst, R0_D, the ladder steps, the prepare outcome (ready /
%   overshoot / not_ready / not_run), V_D, R_v (last ladder read; R0_D when
%   ready without steps), R_D (read after the read hold) and the relaxation.
%   Per write cycle: episode e, cycle k, test bias V_t, R_std (when the plan
%   has standard SETs), R0, r1 (read right after the test SET), R_fin (read
%   after the read hold rhold1_s), relaxation (trace medians near 1 / 5 / 10 s,
%   end, slope per decade), R_ref (R_std, else R_D of the episode, else R_v;
%   ref_src 1 / 2 / 3), s = (R0 - r1) / (R0 - R_ref), s30 (with R_fin), sw =
%   (s > thr), D_ok (the D write of the episode was ready in the same sub run).
%   Sub runs are the kit runs of the tag (chunks and restarts after an
%   overshoot / not_ready); only the last one holds the final read hold.
%   Lines: RUN, DWRITE, LADDER (per ladder bias: steps, median read after the
%   step, median R at bias, steps with a compliance hit, D writes that ended
%   ready / overshoot there, Imax), LEVEL (per test bias), SEP, SFIT, PBIT,
%   TREND (s residual, R_D, R0, window, V_D of ready D writes, R_v), STAT
%   (first against second half of the episodes and the trend p of the same
%   six), RELAX, LABEL (stationary when the trends of the s residual, R_D, R0
%   and V_D all have p >= 0.05). With oDir: s14_writes.csv, s14_dwrites.csv,
%   s14_steps.csv, s14_levels.csv, s14_summary.txt and <tag>_stage14.png (2 x 3
%   with the ladder and the D write per episode). MATLAB only.
if nargin < 2; oDir = ''; end
if isstruct(Ms); Ms = {Ms}; end
M1 = Ms{1};
c = M1.cfg;
thr = double(c.thr);
D = table();
U = table();
St = table();
RT = {};
DT = {};
fin = zeros(0, 2);
for j = 1:numel(Ms)
    M = Ms{j};
    T = readtable(fullfile(M.run_dir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    [H, tr] = local_holds(T);
    H = local_map(H, M);
    [Dj, Uj, Sj, fj, rj, dj] = local_rows(H, tr, M, j, c);
    D = [D; Dj]; %#ok<AGROW>
    U = [U; Uj]; %#ok<AGROW>
    St = [St; Sj]; %#ok<AGROW>
    RT = [RT; rj]; %#ok<AGROW>
    DT = [DT; dj]; %#ok<AGROW>
    if ~isempty(fj); fin = fj; end
end
if height(U) > 0
    [~, o] = sort(U.u);
    U = U(o, :);
    RT = RT(o);
end
if height(D) > 0
    [~, o] = sort(D.u);
    D = D(o, :);
    DT = DT(o);
end
U = local_link(U, D, thr);
rc = NaN;
if isfield(M1, 'R_cal') && ~isempty(M1.R_cal); rc = double(M1.R_cal); end
Vl = double(c.test.V(:)).';
LV = local_levels(U, Vl);
fit = local_sfit(U, Vl);
pb = local_pfit(U);
sep = local_seps(LV);
A = struct('tag', char(M1.tag), 'R_cal', rc, 'cfg', c, 'lines', {{}}, 'summary', {{}}, 'label', '', 'png', '', ...
           'D', D, 'U', U, 'St', St, 'LV', LV, 'fit', fit, 'pb', pb, 'sep', sep, 'rt', {RT}, 'dt', {DT}, 'fin', fin);
[A.lines, A.summary, A.label] = local_lines(A, numel(Ms));
if isempty(oDir); return; end
if ~exist(oDir, 'dir'); mkdir(oDir); end
writetable(U, fullfile(oDir, 's14_writes.csv'));
writetable(St, fullfile(oDir, 's14_steps.csv'));
writetable(D, fullfile(oDir, 's14_dwrites.csv'));
writetable(LV, fullfile(oDir, 's14_levels.csv'));
try
    A.png = local_plot(A, fullfile(oDir, sprintf('%s_stage14.png', A.tag)));
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(oDir, 's14_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s12d_analyze); tr{k} =
% [t_hold, R] of the valid samples of hold k (finite, R > 0, no compliance hit).
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
ids = unique(T.hold_index(b));
n = numel(ids);
z = NaN(n, 1);
H = table(ids(:), z, strings(n, 1), z, z, z, z, z, z, z, z, z, z, 'VariableNames', ...
          {'hold_index', 'phase_index', 'ptype', 'bias_V', 't0', 't1', 'n', 'n_hits', 'Rb0', 'Rb1', ...
           'R_pre', 'R_post', 'Imax_mA'});
tr = cell(n, 1);
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0 & T.compliance_hit == 0;
[tR, is] = sort(T.timestamp_s(rd));
vR = R(rd);
vR = vR(is);
for k = 1:n
    s = find(b & T.hold_index == ids(k));
    H.phase_index(k) = T.phase_index(s(1));
    H.ptype(k) = T.phase_type(s(1));
    H.bias_V(k) = round(T.bias_V(s(1)), 3);
    ts = T.timestamp_s(s);
    H.t0(k) = min(ts);
    H.t1(k) = max(ts);
    H.n(k) = numel(s);
    cc = T.compliance_hit(s) > 0;
    H.n_hits(k) = nnz(cc);
    H.Imax_mA(k) = 1e3 * max(abs(T.measured_current_A(s)));
    th = T.t_hold_s(s);
    r = R(s);
    u = isfinite(r) & r > 0 & ~cc & isfinite(th);
    [th, i2] = sort(th(u));
    r = r(u);
    r = r(i2);
    tr{k} = [th, r];
    if ~isempty(r)
        m = min(3, numel(r));
        H.Rb0(k) = median(r(1:m));
        H.Rb1(k) = median(r(end - m + 1:end));
    end
    j = find(tR < H.t0(k), 1, 'last');
    if ~isempty(j); H.R_pre(k) = vR(j); end
    j = find(tR > H.t1(k), 1, 'first');
    if ~isempty(j); H.R_post(k) = vR(j); end
end
end

function H = local_map(H, M)
% Role / unit of the plan phase of every hold.
n = height(H);
H.role = strings(n, 1);
H.un = NaN(n, 1);
ro = cellstr(M.roles);
un = local_num(M.un);
nP = min(numel(ro), numel(un));
for k = 1:n
    p = H.phase_index(k);
    if isfinite(p) && p >= 1 && p <= nP
        H.role(k) = string(ro{p});
        H.un(k) = un(p);
    end
end
end

function v = local_num(x)
% Numeric row from a numeric array or a cell (jsondecode may give either).
if iscell(x)
    v = NaN(1, numel(x));
    for i = 1:numel(x)
        if isnumeric(x{i}) && isscalar(x{i}); v(i) = double(x{i}); end
    end
else
    v = double(x(:)).';
end
end

function oc = local_outcome(M, p)
% Outcome of plan phase p in the sub run ('not_run': the phase did not run).
oc = 'not_run';
if isempty(p) || ~isfield(M, 'ph_out') || isempty(M.ph_out); return; end
po = M.ph_out;
for i = 1:numel(po)
    if double(po(i).index) == p
        oc = char(po(i).outcome);
        return;
    end
end
end

function r = local_last(H, sel)
% R_post of the last selected hold (NaN when none).
k = find(sel, 1, 'last');
r = NaN;
if ~isempty(k); r = H.R_post(k); end
end

function [r1s, r5s, r10s, re, sl] = local_relax(t)
% Read-hold trace [t R]: medians near 1, 5 and 10 s (within a factor 1.25),
% median of the last three samples, slope of R on log10(t) for t >= 0.5 s
% (Ohm per decade; NaN with fewer than 4 samples).
r1s = NaN; r5s = NaN; r10s = NaN; re = NaN; sl = NaN;
if isempty(t); return; end
tt = t(:, 1);
rr = t(:, 2);
v = [1 5 10];
o = NaN(1, 3);
for i = 1:3
    k = tt > 0 & abs(log(max(tt, 1e-9) / v(i))) < log(1.25);
    if any(k); o(i) = median(rr(k)); end
end
r1s = o(1);
r5s = o(2);
r10s = o(3);
m = min(3, numel(rr));
re = median(rr(end - m + 1:end));
k = tt >= 0.5;
if nnz(k) >= 4
    x = log10(tt(k));
    y = rr(k);
    xc = x - mean(x);
    if sum(xc .^ 2) > 0; sl = sum(xc .* (y - mean(y))) / sum(xc .^ 2); end
end
end

function [D, U, St, fin, rt, dt] = local_rows(H, tr, M, j, c)
% One row per D write and per write cycle of the sub run that started, one row
% per D ladder step; fin: trace of the long read hold (empty when it did not
% run); rt / dt: read-hold traces after the test SET / after the D write.
ro = cellstr(M.roles);
unP = local_num(M.un);
todo = local_num(M.todo);
ut = char(M.utype);
uep = local_num(M.uep);
uk = local_num(M.uk);
uV = local_num(M.uV);
lo = double(c.D.lo);
hi = double(c.D.hi);
uD = todo(ut(todo) == 'D');
uU = todo(ut(todo) == 'U');
nD = numel(uD);
nU = numel(uU);
dcols = {'u', 'e', 'R_rst', 'R0_D', 'n_steps', 'V_first', 'V_D', 'R_v', 'R_D', 'ret0', 'ret1', 'dslope', 'Rb_end', ...
         'in_D', 'Imax_mA', 'n_hits'};
X = struct();
for i = 1:numel(dcols); X.(dcols{i}) = NaN(nD, 1); end
oc = strings(nD, 1);
used = false(nD, 1);
dt = cell(nD, 1);
St = table();
for i = 1:nD
    u = uD(i);
    hu = H.un == u;
    if ~any(hu); continue; end
    used(i) = true;
    X.u(i) = u;
    X.e(i) = uep(u);
    X.R_rst(i) = local_last(H, hu & H.role == "drst");
    X.R0_D(i) = local_last(H, hu & H.role == "drh0");
    kp = find(hu & H.role == "dprep");
    [~, o] = sort(H.t0(kp));
    kp = kp(o);
    V = H.bias_V(kp);
    Rp = H.R_post(kp);
    p = find(strcmp(ro, 'dprep') & unP == u, 1);
    oc(i) = string(local_outcome(M, p));
    X.n_steps(i) = numel(kp);
    if ~isempty(kp)
        X.V_first(i) = V(1);
        X.V_D(i) = V(end);
        X.R_v(i) = Rp(end);
        X.Rb_end(i) = H.Rb1(kp(end));
        Rprev = [X.R0_D(i); Rp(1:end - 1)];
        n = numel(kp);
        St = [St; table(repmat(string(M.tag), n, 1), j * ones(n, 1), u * ones(n, 1), uep(u) * ones(n, 1), ...
                        (1:n).', V, Rprev, Rp, H.Rb1(kp), H.n_hits(kp), H.Imax_mA(kp), 'VariableNames', ...
                        {'tag', 'sub', 'u', 'e', 'k', 'V', 'R_prev', 'R_post', 'R_bias_end', 'n_hits', ...
                         'Imax_mA'})]; %#ok<AGROW>
    elseif strcmp(oc(i), 'ready')
        X.R_v(i) = X.R0_D(i);
    end
    k1 = find(hu & H.role == "drh1", 1, 'last');
    if ~isempty(k1)
        X.R_D(i) = H.R_post(k1);
        dt{i} = tr{k1};
        [X.ret0(i), ~, ~, X.ret1(i), X.dslope(i)] = local_relax(tr{k1});
    end
    if isfinite(X.R_v(i)); X.in_D(i) = double(X.R_v(i) >= lo && X.R_v(i) <= hi); end
    X.Imax_mA(i) = max(H.Imax_mA(hu));
    X.n_hits(i) = sum(H.n_hits(hu));
end
D = struct2table(X);
D.outcome = oc;
D.tag = repmat(string(M.tag), nD, 1);
D.sub = j * ones(nD, 1);
D = D(used, :);
dt = dt(used);
ucols = {'u', 'e', 'k', 'V_t', 'R_std', 'R_rst', 'R0', 'r1', 'R_fin', 'Rb_test', 'rx1', 'rx5', 'rx10', 'rxend', ...
         'rslope', 'Imax_std_mA', 'Imax_mA', 'n_hits'};
Y = struct();
for i = 1:numel(ucols); Y.(ucols{i}) = NaN(nU, 1); end
used = false(nU, 1);
rt = cell(nU, 1);
for i = 1:nU
    u = uU(i);
    hu = H.un == u;
    if ~any(hu); continue; end
    used(i) = true;
    Y.u(i) = u;
    Y.e(i) = uep(u);
    Y.k(i) = uk(u);
    Y.V_t(i) = uV(u);
    ks = find(hu & H.role == "std");
    if ~isempty(ks)
        Y.R_std(i) = H.R_post(ks(end));
        Y.Imax_std_mA(i) = max(H.Imax_mA(ks));
    end
    Y.R_rst(i) = local_last(H, hu & H.role == "rst");
    Y.R0(i) = local_last(H, hu & H.role == "rhold0");
    kt = find(hu & H.role == "test", 1, 'last');
    if ~isempty(kt)
        Y.r1(i) = H.R_post(kt);
        Y.Rb_test(i) = H.Rb1(kt);
    end
    k1 = find(hu & H.role == "rhold1", 1, 'last');
    if ~isempty(k1)
        Y.R_fin(i) = H.R_post(k1);
        rt{i} = tr{k1};
        [Y.rx1(i), Y.rx5(i), Y.rx10(i), Y.rxend(i), Y.rslope(i)] = local_relax(tr{k1});
    end
    Y.Imax_mA(i) = max(H.Imax_mA(hu));
    Y.n_hits(i) = sum(H.n_hits(hu));
end
U = struct2table(Y);
U.tag = repmat(string(M.tag), nU, 1);
U.sub = j * ones(nU, 1);
U = U(used, :);
rt = rt(used);
fin = zeros(0, 2);
kf = find(H.role == "final", 1, 'last');
if ~isempty(kf); fin = tr{kf}; end
end

function U = local_link(U, D, thr)
% Adds per write cycle the D write of its episode (R_D, R_v, D_ok, D_sub), the
% reference R_ref (R_std, else R_D, else R_v; ref_src 1 / 2 / 3), the window
% win = R0 - R_ref, s, s30 and sw = (s > thr).
n = height(U);
z = NaN(n, 1);
U.R_D = z; U.R_v = z; U.D_ok = zeros(n, 1); U.D_sub = z;
U.R_ref = z; U.ref_src = zeros(n, 1); U.win = z; U.s = z; U.s30 = z; U.sw = z;
hasD = height(D) > 0;
for i = 1:n
    d = [];
    if hasD; d = find(D.e == U.e(i), 1, 'last'); end
    if ~isempty(d)
        U.R_D(i) = D.R_D(d);
        U.R_v(i) = D.R_v(d);
        U.D_ok(i) = double(D.outcome(d) == "ready" && D.sub(d) == U.sub(i));
        U.D_sub(i) = D.sub(d);
    end
    if isfinite(U.R_std(i))
        U.R_ref(i) = U.R_std(i); U.ref_src(i) = 1;
    elseif isfinite(U.R_D(i))
        U.R_ref(i) = U.R_D(i); U.ref_src(i) = 2;
    elseif isfinite(U.R_v(i))
        U.R_ref(i) = U.R_v(i); U.ref_src(i) = 3;
    end
    U.win(i) = U.R0(i) - U.R_ref(i);
    if isfinite(U.win(i)) && U.win(i) > max(1, 0.02 * U.R0(i))
        U.s(i) = (U.R0(i) - U.r1(i)) / U.win(i);
        U.s30(i) = (U.R0(i) - U.R_fin(i)) / U.win(i);
    end
    if isfinite(U.s(i)); U.sw(i) = double(U.s(i) > thr); end
end
end

function LV = local_levels(U, Vl)
% One row per test bias: n, n_ok (D ok), mean / SD of r1, R_fin, s, s30,
% median s, median R_fin - r1, median relaxation slope, p-bit count k_sw / n_sw
% with the Wilson 95 % interval.
nV = numel(Vl);
cols = {'V', 'n', 'n_ok', 'r1_m', 'r1_sd', 'fin_m', 'fin_sd', 's_m', 's_sd', 's_med', 's30_m', 's30_sd', ...
        'dfin_med', 'sl_med', 'k_sw', 'n_sw', 'p_sw', 'p_lo', 'p_hi'};
X = struct();
for i = 1:numel(cols); X.(cols{i}) = NaN(nV, 1); end
for i = 1:nV
    X.V(i) = Vl(i);
    if height(U) == 0; X.n(i) = 0; continue; end
    k = abs(U.V_t - Vl(i)) < 1e-9;
    X.n(i) = nnz(k);
    X.n_ok(i) = nnz(k & U.D_ok == 1);
    [X.r1_m(i), X.r1_sd(i)] = local_msd(U.r1(k));
    [X.fin_m(i), X.fin_sd(i)] = local_msd(U.R_fin(k));
    [X.s_m(i), X.s_sd(i)] = local_msd(U.s(k));
    X.s_med(i) = local_med(U.s(k));
    [X.s30_m(i), X.s30_sd(i)] = local_msd(U.s30(k));
    X.dfin_med(i) = local_med(U.R_fin(k) - U.r1(k));
    X.sl_med(i) = local_med(U.rslope(k));
    w = U.sw(k);
    w = w(isfinite(w));
    X.k_sw(i) = sum(w);
    X.n_sw(i) = numel(w);
    if ~isempty(w); X.p_sw(i) = mean(w); end
    [X.p_lo(i), X.p_hi(i)] = local_wilson(X.k_sw(i), X.n_sw(i));
end
LV = struct2table(X);
end

function [m, s] = local_msd(x)
% Mean and SD of the finite values (SD NaN with fewer than two).
x = x(isfinite(x));
m = NaN;
s = NaN;
if ~isempty(x); m = mean(x); end
if numel(x) >= 2; s = std(x); end
end

function S = local_seps(LV)
% Level separation in test-bias order for r1, R_fin and s: adjacent d', the
% number of separable levels (greedy from the lowest bias: a level is kept
% when its d' to every kept level is >= 2, so a curve that comes back to an
% earlier level does not count it twice; levels with n < 2 skipped)
% and the mutual information (bits) for equiprobable inputs and Gaussian levels.
S = struct();
nm = {'r1', 'fin', 's'};
for i = 1:3
    mu = LV.([nm{i} '_m']);
    sd = LV.([nm{i} '_sd']);
    [S.([nm{i} '_ns']), S.([nm{i} '_dp'])] = local_sep(mu, sd, LV.n);
    S.([nm{i} '_mi']) = local_mi(mu, sd);
end
S.mi_max = log2(max(nnz(LV.n >= 2), 1));
end

function [ns, dp] = local_sep(mu, sd, n)
nL = numel(mu);
dp = NaN(1, max(nL - 1, 0));
for i = 1:nL - 1
    dp(i) = local_dp(mu(i), sd(i), mu(i + 1), sd(i + 1));
end
k = find(isfinite(mu) & isfinite(sd) & n >= 2).';
ns = 0;
if isempty(k); return; end
ns = 1;
kept = false(1, nL);
kept(k(1)) = true;
for i = k(2:end)
    d = arrayfun(@(j) local_dp(mu(j), sd(j), mu(i), sd(i)), find(kept));
    if all(d >= 2)
        ns = ns + 1;
        kept(i) = true;
    end
end
end

function d = local_dp(m1, s1, m2, s2)
% d' of two levels (NaN when a mean or an SD is missing, i.e. fewer than two values).
d = NaN;
if ~all(isfinite([m1 s1 m2 s2])); return; end
d = abs(m2 - m1) / sqrt(max((s1 ^ 2 + s2 ^ 2) / 2, 1e-12));
end

function b = local_mi(mu, sd)
% Mutual information (bits) between an equiprobable input over the levels and
% a Gaussian read (means mu, SDs sd; SD floor 5 % of the median SD, >= 1e-3).
k = isfinite(mu) & isfinite(sd);
mu = mu(k);
sd = sd(k);
b = NaN;
if numel(mu) < 2; return; end
sd = max(sd, max(1e-3, 0.05 * median(sd)));
y = linspace(min(mu - 6 * sd), max(mu + 6 * sd), 4000);
dy = y(2) - y(1);
pk = zeros(numel(mu), numel(y));
for i = 1:numel(mu)
    pk(i, :) = exp(-0.5 * ((y - mu(i)) / sd(i)) .^ 2) / (sqrt(2 * pi) * sd(i));
end
py = mean(pk, 1);
q = py > 0;
hy = -sum(py(q) .* log2(py(q))) * dy;
hyx = mean(0.5 * log2(2 * pi * exp(1) * sd .^ 2));
b = max(hy - hyx, 0);
end

function F = local_sfit(U, Vlist)
% Least-squares logistic s = 1 / (1 + exp(-(V_t - V_h) / w)) over the write
% cycles with b = 0 (no-state model) and with V_h = a + b * (log R_ref - mlog)
% (state model; mlog = mean log R_ref; LR test of b against the no-state model
% on the same cycles, chi2 1 df). Vmed: [V median s n] per test bias; res: s
% minus the no-state curve per row of U.
F = struct('n', 0, 'a', NaN, 'b', NaN, 'w', NaN, 'mlog', NaN, 'sd', NaN, 'a0', NaN, 'w0', NaN, 'sd0', NaN, ...
           'p_b', NaN, 'dV10', NaN, 'Vmed', zeros(0, 3), 'Rlo', NaN, 'Rhi', NaN, 'edge', false, 'flat', false, ...
           'res', NaN(height(U), 1));
if height(U) == 0; return; end
for v = Vlist
    sv = U.s(abs(U.V_t - v) < 1e-9 & isfinite(U.s));
    F.Vmed = [F.Vmed; v, local_med(sv), numel(sv)];
end
k = isfinite(U.s) & isfinite(U.V_t);
F.n = nnz(k);
if F.n < 5 || numel(unique(U.V_t(k))) < 2; return; end
[t0, rss0] = local_lsq(U.V_t(k), U.s(k), zeros(F.n, 1), false);
F.a0 = t0(1);
F.w0 = t0(2);
F.sd0 = sqrt(rss0 / max(F.n - 2, 1));
F.res(k) = U.s(k) - 1 ./ (1 + exp(-(U.V_t(k) - F.a0) / F.w0));
% edge: the no-state midpoint lies outside the grid +- 0.1 V or the curve is flat
F.edge = F.a0 < min(Vlist) - 0.1 || F.a0 > max(Vlist) + 0.1 || F.w0 >= 0.45;
ks = k & isfinite(U.R_ref) & U.R_ref > 0;
if nnz(ks) < 5 || numel(unique(U.V_t(ks))) < 2; return; end
x = log(U.R_ref(ks));
F.Rlo = exp(min(x));
F.Rhi = exp(max(x));
F.mlog = mean(x);
xc = x - F.mlog;
if var(xc) > 0
    [~, rs0] = local_lsq(U.V_t(ks), U.s(ks), xc, false);
    [t1, rss1] = local_lsq(U.V_t(ks), U.s(ks), xc, true);
    F.a = t1(1);
    F.w = t1(2);
    F.b = t1(3);
    F.sd = sqrt(rss1 / max(nnz(ks) - 3, 1));
    LR = max(nnz(ks) * log(rs0 / max(rss1, 1e-300)), 0);
    F.p_b = erfc(sqrt(LR / 2));
    F.dV10 = F.b * log(1.1);
    F.flat = F.w >= 0.45;
end
end

function [th, rss] = local_lsq(V, y, xc, useB)
% Least squares of the logistic with fminsearch from a few starts; th = [a w b]
% (b = 0 without the state term; bounds in local_rss: w 0.005..0.5 V, b -3..3 V, V_h 0.5..2.0 V).
f = @(t) local_rss(t, V, y, xc, useB);
best = Inf;
tb = [NaN NaN NaN];
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
for a0 = [min(V), median(V), max(V)]
    for lw0 = log([0.02 0.08])
        t0 = [a0, lw0];
        if useB; t0 = [t0, 0]; end %#ok<AGROW>
        [t, r] = fminsearch(f, t0, opt);
        if r < best
            best = r;
            tb = [t, zeros(1, 3 - numel(t))];
        end
    end
end
rss = best;
th = [min(max(tb(1), 0.5), 2), exp(min(max(tb(2), log(0.005)), log(0.5))), min(max(tb(3), -3), 3)];
end

function r = local_rss(t, V, y, xc, useB)
% Bounded: w 0.005..0.5 V, b -3..3 V per e-fold, V_h 0.5..2.0 V.
lw = min(max(t(2), log(0.005)), log(0.5));
b = 0;
if useB; b = min(max(t(3), -3), 3); end
vh = min(max(t(1) + b * xc, 0.5), 2);
m = 1 ./ (1 + exp(-(V - vh) / exp(lw)));
r = sum((y - m) .^ 2);
end

function P = local_pfit(U)
% Maximum-likelihood logistic P(sw = 1) = 1 / (1 + exp(-(V_t - V50) / wp)) over
% the write cycles (bounded: V50 0.5..2.0 V, wp 0.003..0.5 V): n, k, V50, wp,
% deviance of the fit and of a constant P (LR p, chi2 1 df) and ns = number of
% test biases with 0.1 <= observed P <= 0.9.
P = struct('n', 0, 'k', 0, 'V50', NaN, 'wp', NaN, 'dev', NaN, 'dev0', NaN, 'p_lr', NaN, 'ns', 0);
if height(U) == 0; return; end
q = isfinite(U.sw) & isfinite(U.V_t);
V = U.V_t(q);
y = U.sw(q);
P.n = numel(y);
P.k = sum(y);
vl = unique(V).';
for v = vl
    pv = mean(y(V == v));
    if pv >= 0.1 && pv <= 0.9; P.ns = P.ns + 1; end
end
if P.n < 5 || numel(vl) < 2; return; end
f = @(t) local_nll(t, V, y);
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
best = Inf;
tb = [NaN NaN];
for a0 = [min(V), median(V), max(V)]
    for lw0 = log([0.01 0.05 0.2])
        [t, r] = fminsearch(f, [a0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
P.V50 = min(max(tb(1), 0.5), 2);
P.wp = exp(min(max(tb(2), log(0.003)), log(0.5)));
P.dev = 2 * best;
pm = min(max(mean(y), 1e-9), 1 - 1e-9);
P.dev0 = -2 * sum(y * log(pm) + (1 - y) * log(1 - pm));
P.p_lr = erfc(sqrt(max(P.dev0 - P.dev, 0) / 2));
end

function r = local_nll(t, V, y)
% Negative log-likelihood of the bounded logistic (local_pfit).
vh = min(max(t(1), 0.5), 2);
w = exp(min(max(t(2), log(0.003)), log(0.5)));
p = 1 ./ (1 + exp(-(V - vh) / w));
p = min(max(p, 1e-9), 1 - 1e-9);
r = -sum(y .* log(p) + (1 - y) .* log(1 - p));
end

function [L, S, lab] = local_lines(A, nSub)
% Text lines (A14), the summary and the loose label.
D = A.D;
U = A.U;
St = A.St;
c = A.cfg;
F = A.fit;
LV = A.LV;
pb = A.pb;
sp = A.sep;
thr = double(c.thr);
L = {};
nD = height(D);
nU = height(U);
st = false(0, 1);
if nD > 0; st = D.outcome ~= "not_run"; end
nRd = 0;
nR0 = 0;
if nD > 0
    nRd = nnz(D.outcome == "ready");
    nR0 = nnz(D.outcome == "ready" & D.n_steps == 0);
end
L{end + 1} = sprintf(['RUN %s: %d sub runs; %d D writes started (ready %d [already in band %d], overshoot %d, ' ...
                      'not_ready %d, not_run %d); %d write cycles started (%d after a ready D write of the same sub ' ...
                      'run) | R_cal %.4g Ohm | Imax %.1f mA (D ladders %.1f, write cycles %.1f), compliance hits %d'], ...
                     A.tag, nSub, nD, nRd, nR0, nnz(nD > 0 & D.outcome == "overshoot"), ...
                     nnz(nD > 0 & D.outcome == "not_ready"), nnz(~st), nU, nnz(U.D_ok == 1), A.R_cal, ...
                     local_max([D.Imax_mA; U.Imax_mA]), local_max(D.Imax_mA), local_max(U.Imax_mA), ...
                     sum([D.n_hits; U.n_hits], 'omitnan'));
[cl, ch] = local_wilson(nRd, nnz(st));
rs = false(nD, 1);
if nD > 0; rs = D.outcome == "ready" & D.n_steps > 0; end
rD = D.R_D(isfinite(D.R_D));
cvD = NaN;
if numel(rD) >= 2; cvD = 100 * std(rD) / mean(rD); end
stx = 'none';
imx = NaN;
hts = 0;
if height(St) > 0
    vs = unique(St.V).';
    stx = strjoin(arrayfun(@(v) sprintf('%.2f:%d', v, nnz(abs(St.V - v) < 1e-9)), vs, 'UniformOutput', false), ' ');
    imx = local_max(St.Imax_mA);
    hts = sum(St.n_hits, 'omitnan');
end
L{end + 1} = sprintf(['DWRITE ready %d/%d (%.0f%%, CI %.0f..%.0f%%), already in band %d; V_D (ready after steps) ' ...
                      'median %s [%s..%s] V; R0_D median %s [%s..%s], R_v median %s [%s..%s], R_D median %s [%s..%s] ' ...
                      'Ohm (CV %s%%); R_D - R_v median %s Ohm, read-hold slope median %s Ohm/decade; %d ladder steps ' ...
                      '(bias:count %s), Imax %s mA, compliance hits %d'], nRd, nnz(st), 100 * nRd / max(nnz(st), 1), ...
                     100 * cl, 100 * ch, nR0, local_g(local_med(D.V_D(rs)), 3), local_g(local_min(D.V_D(rs)), 3), ...
                     local_g(local_max(D.V_D(rs)), 3), local_g(local_med(D.R0_D), 4), local_g(local_min(D.R0_D), 4), ...
                     local_g(local_max(D.R0_D), 4), local_g(local_med(D.R_v), 4), local_g(local_min(D.R_v), 4), ...
                     local_g(local_max(D.R_v), 4), local_g(local_med(D.R_D), 4), local_g(local_min(D.R_D), 4), ...
                     local_g(local_max(D.R_D), 4), local_g(cvD, 3), local_g(local_med(D.R_D - D.R_v), 3), ...
                     local_g(local_med(D.dslope), 3), height(St), stx, local_g(imx, 3), hts);
L{end + 1} = local_ladder(St, D);
for i = 1:height(LV)
    L{end + 1} = sprintf(['LEVEL %.3f V: n %d (D ok %d); r1 %s +- %s, R_fin %s +- %s Ohm; s %s +- %s (median %s), ' ...
                          's30 %s +- %s; P(s > %g) %d/%d = %s (CI %s..%s); R_fin - r1 median %s Ohm, relaxation ' ...
                          'slope median %s Ohm/decade'], LV.V(i), LV.n(i), LV.n_ok(i), local_g(LV.r1_m(i), 4), ...
                         local_g(LV.r1_sd(i), 3), local_g(LV.fin_m(i), 4), local_g(LV.fin_sd(i), 3), ...
                         local_g(LV.s_m(i), 3), local_g(LV.s_sd(i), 2), local_g(LV.s_med(i), 3), ...
                         local_g(LV.s30_m(i), 3), local_g(LV.s30_sd(i), 2), thr, LV.k_sw(i), LV.n_sw(i), ...
                         local_g(LV.p_sw(i), 2), local_g(LV.p_lo(i), 2), local_g(LV.p_hi(i), 2), ...
                         local_g(LV.dfin_med(i), 3), local_g(LV.sl_med(i), 3)); %#ok<AGROW>
end
L{end + 1} = sprintf(['SEP adjacent d'' in test-bias order: r1 %s, R_fin %s, s %s; separable levels (greedy, ' ...
                      'd'' >= 2 to every kept level) r1 %d, R_fin %d, s %d of %d; mutual information r1 %s, R_fin %s, s %s bits (max %s; ' ...
                      'Gaussian levels, n per level %s)'], mat2str(round(sp.r1_dp, 2)), mat2str(round(sp.fin_dp, 2)), ...
                     mat2str(round(sp.s_dp, 2)), sp.r1_ns, sp.fin_ns, sp.s_ns, height(LV), local_g(sp.r1_mi, 3), ...
                     local_g(sp.fin_mi, 3), local_g(sp.s_mi, 3), local_g(sp.mi_max, 3), mat2str(LV.n.'));
L{end + 1} = sprintf(['SFIT n %d: no-state V_h %s V, w %s V, residual SD %s (at edge %d); state model V_h %s V at ' ...
                      'R_ref %s Ohm (geometric mean), w %s V, V_h shift per +10%% R_ref %s V (LR p %s), SD %s (R_ref ' ...
                      '%s..%s Ohm); median s %s at %s V'], F.n, local_g(F.a0, 4), local_g(F.w0, 3), local_g(F.sd0, 3), ...
                     F.edge, local_g(F.a, 4), local_g(exp(F.mlog), 4), local_g(F.w, 3), local_g(F.dV10, 3), ...
                     local_g(F.p_b, 2), local_g(F.sd, 3), local_g(F.Rlo, 4), local_g(F.Rhi, 4), ...
                     mat2str(round(F.Vmed(:, 2).', 2)), mat2str(F.Vmed(:, 1).'));
L{end + 1} = sprintf(['PBIT P(s > %g) %s at %s V; logistic ML fit V50 %s V, width %s V (deviance %s vs constant %s, ' ...
                      'LR p %s); test biases with 0.1 <= P <= 0.9: %d of %d'], thr, mat2str(round(LV.p_sw.', 2)), ...
                     mat2str(LV.V.'), local_g(pb.V50, 4), local_g(pb.wp, 3), local_g(pb.dev, 3), local_g(pb.dev0, 3), ...
                     local_g(pb.p_lr, 2), pb.ns, height(LV));
vD = NaN(nD, 1);
if nD > 0; vD(rs) = D.V_D(rs); end
[bR, pR] = local_trend(F.res, U.e);
[bD, pD] = local_trend(D.R_D, D.e);
[b0, p0] = local_trend(U.R0, U.e);
[bw, pw] = local_trend(U.win, U.e);
[bV, pV] = local_trend(vD, D.e);
[bv, pv] = local_trend(D.R_v, D.e);
L{end + 1} = sprintf(['TREND per 10 episodes: s residual (no-state fit) %s (p %s); R_D %s Ohm (p %s); R0 %s Ohm (p %s); ' ...
                      'window R0 - R_ref %s Ohm (p %s); V_D (ready after steps) %s V (p %s); R_v %s Ohm (p %s)'], ...
                     local_g(10 * bR, 3), local_g(pR, 2), local_g(10 * bD, 3), local_g(pD, 2), local_g(10 * b0, 3), ...
                     local_g(p0, 2), local_g(10 * bw, 3), local_g(pw, 2), local_g(10 * bV, 3), local_g(pV, 2), ...
                     local_g(10 * bv, 3), local_g(pv, 2));
eh = floor(double(c.n_ep) / 2);
nm = {'s residual', 'R_D', 'R0', 'window', 'V_D', 'R_v'};
yy = {F.res, D.R_D, U.R0, U.win, vD, D.R_v};
xx = {U.e, D.e, U.e, U.e, D.e, D.e};
pp = [pR, pD, p0, pw, pV, pv];
sx = cell(1, numel(nm));
for i = 1:numel(nm)
    [m1, m2] = local_half(yy{i}, xx{i}, eh);
    sx{i} = sprintf('%s %s -> %s (p %s)', nm{i}, local_g(m1, 4), local_g(m2, 4), local_g(pp(i), 2));
end
L{end + 1} = sprintf('STAT median in episodes 1..%d -> %d..%d (trend p): %s; trends with p >= 0.05: %d of %d with data', ...
                     eh, eh + 1, c.n_ep, strjoin(sx, '; '), nnz(isfinite(pp) & pp >= 0.05), nnz(isfinite(pp)));
iStat = numel(L);
dfa = U.R_fin - U.r1;
L{end + 1} = sprintf(['RELAX after the test SET (read hold %g s): R_fin - r1 median %s Ohm [%s..%s], per test bias %s ' ...
                      'Ohm; slope median %s Ohm/decade, per test bias %s; s30 - s median %s | after the D write (read ' ...
                      'hold %g s): R_D - R_v median %s Ohm, slope median %s Ohm/decade | R0 - R_D median %s Ohm [%s..%s]'], ...
                     c.rhold1_s, local_g(local_med(dfa), 3), local_g(local_min(dfa), 3), local_g(local_max(dfa), 3), ...
                     mat2str(round(LV.dfin_med.', 2)), local_g(local_med(U.rslope), 3), mat2str(round(LV.sl_med.', 2)), ...
                     local_g(local_med(U.s30 - U.s), 2), c.D.rhold_s, local_g(local_med(D.R_D - D.R_v), 3), ...
                     local_g(local_med(D.dslope), 3), local_g(local_med(U.R0 - U.R_D), 3), ...
                     local_g(local_min(U.R0 - U.R_D), 3), local_g(local_max(U.R0 - U.R_D), 3));
dOK = nnz(st) >= 2 && nRd / nnz(st) >= 0.6;
nsep = max(sp.r1_ns, sp.fin_ns);
rho = local_spear(U.V_t, U.s);
med = LV.s_med(isfinite(LV.s_med));
nInv = nnz(diff(med) < 0);
mono = isfinite(rho) && rho >= 0.6 && nInv <= 1;
pbit = mono && any(sp.s_dp < 2);
parts = {};
if dOK; parts{end + 1} = 'D write works'; else; parts{end + 1} = sprintf('D write fails at <= %.2f V', max(c.D.V)); end
if nsep >= 3
    parts{end + 1} = sprintf('multi-level write (%d separable levels)', nsep);
elseif nsep == 0
    parts{end + 1} = 'separable levels n/a (< 2 writes per bias)';
else
    parts{end + 1} = sprintf('%d separable level(s)', nsep);
end
if pbit
    parts{end + 1} = 'programmable multi-valued p-bit (monotonic, overlapping)';
elseif mono
    parts{end + 1} = 'monotonic';
else
    parts{end + 1} = 'not monotonic';
end
p4 = [pR, pD, p0, pV];
n4 = {'s residual', 'R_D', 'R0', 'V_D'};
if ~any(isfinite(p4))
    parts{end + 1} = 'stationarity n/a';
elseif all(p4(isfinite(p4)) >= 0.05)
    parts{end + 1} = 'stationary';
else
    parts{end + 1} = ['drifting (' strjoin(n4(isfinite(p4) & p4 < 0.05), ', ') ')'];
end
lab = strjoin(parts, ' + ');
L{end + 1} = sprintf(['LABEL %s (loose: D write works if >= 60%% ready with >= 2 started; multi-level write if >= 3 ' ...
                      'separable levels in r1 or R_fin (greedy, d'' >= 2 to every kept level); monotonic if Spearman(V_t, s) >= 0.6 ' ...
                      '(here %s) with <= 1 inversion of the median s (here %d); p-bit if monotonic and some adjacent ' ...
                      'd''(s) < 2; stationary if the trends of the s residual, R_D, R0 and V_D all have p >= 0.05)'], ...
                     lab, local_g(rho, 2), nInv);
S = {L{1}, sprintf('D ready %d/%d, V_D median %s V, R_D median %s Ohm (CV %s%%)', nRd, nnz(st), ...
                   local_g(local_med(D.V_D(rs)), 3), local_g(local_med(D.R_D), 4), local_g(cvD, 3)), ...
     sprintf('separable levels r1 %d / R_fin %d / s %d of %d; MI R_fin %s bits', sp.r1_ns, sp.fin_ns, sp.s_ns, ...
             height(LV), local_g(sp.fin_mi, 3)), ...
     sprintf('s curve V_h %s V, w %s V, SD %s; p-bit V50 %s V, width %s V', local_g(F.a0, 4), local_g(F.w0, 3), ...
             local_g(F.sd0, 3), local_g(pb.V50, 4), local_g(pb.wp, 3)), ...
     L{iStat}, L{end}};
end

function [m1, m2] = local_half(y, e, eh)
% Medians of the finite y in episodes <= eh and > eh.
y = y(:);
e = e(:);
m1 = local_med(y(e <= eh));
m2 = local_med(y(e > eh));
end

function s = local_ladder(St, D)
% LADDER line: per ladder bias the number of steps, the median read after the
% step, the median R at bias (end of the step), the steps with a compliance
% hit, the D writes that ended ready / overshoot on that step and Imax.
if height(St) == 0
    s = 'LADDER no ladder steps';
    return;
end
vs = unique(St.V).';
parts = cell(1, numel(vs));
for i = 1:numel(vs)
    k = abs(St.V - vs(i)) < 1e-9;
    nr = 0;
    no = 0;
    if height(D) > 0
        q = D.n_steps > 0 & abs(D.V_D - vs(i)) < 1e-9;
        nr = nnz(q & D.outcome == "ready");
        no = nnz(q & D.outcome == "overshoot");
    end
    parts{i} = sprintf('%.2f V: n %d, read %s, R_bias %s Ohm, hit %d, ready %d, over %d, Imax %s mA', vs(i), nnz(k), ...
                       local_g(local_med(St.R_post(k)), 4), local_g(local_med(St.R_bias_end(k)), 4), ...
                       nnz(k & St.n_hits > 0), nr, no, local_g(local_max(St.Imax_mA(k)), 3));
end
s = ['LADDER per step bias (median read after the step, median R at bias at the end of the step, steps with a ' ...
     'compliance hit, D writes that ended ready / overshoot on it): ' strjoin(parts, ' | ')];
end

function [b, p] = local_trend(y, x)
% Least-squares slope of y on x and a two-sided permutation p (2000, fixed seed).
y = y(:); x = x(:);
k = isfinite(y) & isfinite(x);
y = y(k); x = x(k);
b = NaN; p = NaN;
if numel(y) < 4 || var(x) == 0; return; end
xc = x - mean(x);
b = sum(xc .* (y - mean(y))) / sum(xc .^ 2);
rs = RandStream('mt19937ar', 'Seed', 12);
nP = 2000;
c = 0;
for i = 1:nP
    yp = y(randperm(rs, numel(y)));
    bp = sum(xc .* (yp - mean(yp))) / sum(xc .^ 2);
    if abs(bp) >= abs(b) - 1e-12; c = c + 1; end
end
p = (c + 1) / (nP + 1);
end

function [lo, hi] = local_wilson(k, n)
% Wilson 95 % interval of k / n.
lo = NaN; hi = NaN;
if ~(n > 0); return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function r = local_spear(x, y)
% Spearman rank correlation of the finite pairs (NaN with fewer than 4).
k = isfinite(x) & isfinite(y);
r = NaN;
if nnz(k) < 4; return; end
a = local_rank(x(k));
b = local_rank(y(k));
if std(a) == 0 || std(b) == 0; return; end
cc = corrcoef(a, b);
r = cc(1, 2);
end

function r = local_rank(x)
% Ranks with ties averaged.
x = x(:);
[xs, i] = sort(x);
n = numel(x);
r0 = (1:n).';
j = 1;
while j <= n
    k = j;
    while k < n && xs(k + 1) == xs(j); k = k + 1; end
    r0(j:k) = (j + k) / 2;
    j = k + 1;
end
r = zeros(n, 1);
r(i) = r0;
end

function m = local_med(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = median(x); end
end

function m = local_min(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = min(x); end
end

function m = local_max(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = max(x); end
end

function s = local_g(v, d)
if isempty(v) || ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function png = local_plot(A, png)
% 2 x 3 figure: reads per episode, written level per test bias, s and the p-bit
% probability against the test bias with fits, relaxation traces, the D ladder
% (read after each step and R at bias against the step bias) and the D write
% per episode (V_D and R_v).
D = A.D;
U = A.U;
c = A.cfg;
F = A.fit;
LV = A.LV;
pb = A.pb;
Vl = double(c.test.V(:)).';
nV = numel(Vl);
vc = turbo(nV + 1);
vc = vc(1:nV, :);
fig = figure('Visible', 'off', 'Position', [40 40 2000 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 14 deep D write + one write cycle, run %s: %s', A.tag, A.label), 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
if height(D) > 0
    hh(end + 1) = plot(ax, D.e, D.R0_D, 'd', 'Color', [0.8 0.2 0.2], 'MarkerSize', 6);
    hh(end + 1) = plot(ax, D.e, D.R_D, 'd', 'Color', [0.8 0.2 0.2], 'MarkerFaceColor', [0.8 0.2 0.2], 'MarkerSize', 6);
    hn = [hn, {'R0_D', 'R_D'}];
end
if height(U) > 0
    hh(end + 1) = plot(ax, U.e, U.R0, 'x', 'Color', [0.45 0.45 0.45], 'MarkerSize', 7);
    hn = [hn, {'R0'}];
    for i = 1:nV
        k = abs(U.V_t - Vl(i)) < 1e-9;
        hh(end + 1) = plot(ax, U.e(k), U.r1(k), 'o', 'Color', vc(i, :), 'MarkerFaceColor', vc(i, :), ...
                           'MarkerSize', 5); %#ok<AGROW>
        plot(ax, U.e(k), U.R_fin(k), 's', 'Color', vc(i, :), 'MarkerSize', 7);
        hn = [hn, {sprintf('r1 at %.2f V', Vl(i))}]; %#ok<AGROW>
    end
end
yline(ax, c.D.hi, '--', 'Color', [0.8 0.2 0.2]);
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'eastoutside', 'Interpreter', 'none'); end
xlabel(ax, 'episode');
ylabel(ax, 'read (\Omega)');
title(ax, '(a) R0_D (open), R_D (filled diamond), R0 (x), r1 (dot), R_{fin} (square) by V_t; D.hi dashed');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
rs = RandStream('mt19937ar', 'Seed', 3);
for i = 1:nV
    if height(U) == 0; break; end
    k = find(abs(U.V_t - Vl(i)) < 1e-9);
    jx = 0.08 * (rand(rs, numel(k), 1) - 0.5);
    plot(ax, i - 0.12 + jx, U.r1(k), 'o', 'Color', vc(i, :), 'MarkerFaceColor', vc(i, :), 'MarkerSize', 5);
    plot(ax, i + 0.12 + jx, U.R_fin(k), 's', 'Color', vc(i, :), 'MarkerSize', 7);
    errorbar(ax, i - 0.25, LV.r1_m(i), LV.r1_sd(i), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4, 'LineWidth', 1.2);
    errorbar(ax, i + 0.25, LV.fin_m(i), LV.fin_sd(i), 'o', 'Color', [0.45 0.45 0.45], 'MarkerSize', 4, ...
             'LineWidth', 1.2);
end
if height(U) > 0
    m0 = local_med(U.R0);
    mD = local_med(U.R_D);
    if isfinite(m0); yline(ax, m0, ':', 'median R0', 'Color', [0.45 0.45 0.45]); end
    if isfinite(mD); yline(ax, mD, ':', 'median R_D', 'Color', [0.8 0.2 0.2]); end
end
set(ax, 'XTick', 1:nV, 'XTickLabel', cellstr(compose('%.3f', Vl)));
xlim(ax, [0.5, nV + 0.5]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 'read (\Omega)');
title(ax, sprintf('(b) written level: r1 (dot) and R_{fin} after %g s (square), mean \\pm SD at the sides', ...
                  c.rhold1_s));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
vv = linspace(min(Vl) - 0.1, max(Vl) + 0.1, 200);
if height(U) > 0
    oc = parula(max(height(U), 2));
    [~, ordr] = sort(U.e);
    for ii = 1:height(U)
        i = ordr(ii);
        plot(ax, U.V_t(i) - 0.008, U.s(i), 'o', 'Color', oc(ii, :), 'MarkerFaceColor', oc(ii, :), 'MarkerSize', 5);
    end
end
if isfinite(F.a0); plot(ax, vv, 1 ./ (1 + exp(-(vv - F.a0) / F.w0)), 'k-', 'LineWidth', 1.2); end
errorbar(ax, LV.V + 0.008, LV.p_sw, LV.p_sw - LV.p_lo, LV.p_hi - LV.p_sw, 's', 'Color', [0.85 0.1 0.1], ...
         'MarkerFaceColor', [0.85 0.1 0.1]);
if isfinite(pb.V50); plot(ax, vv, 1 ./ (1 + exp(-(vv - pb.V50) / pb.wp)), '-', 'Color', [0.85 0.1 0.1]); end
yline(ax, c.thr, ':');
ylim(ax, [-0.2 1.2]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's = (R0 - r1) / (R0 - R_{ref});  P(s > thr)');
title(ax, sprintf('(c) s per write (dot, dark = early), logistic fit (black); P(s > %g), 95%% CI, ML fit (red)', ...
                  c.thr));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:height(U)
    t = A.rt{i};
    vi = find(abs(Vl - U.V_t(i)) < 1e-9, 1);
    if isempty(t) || ~isfinite(U.r1(i)) || isempty(vi); continue; end
    q = t(:, 1) > 0;
    plot(ax, t(q, 1), t(q, 2) - U.r1(i), '-', 'Color', vc(vi, :));
end
for i = 1:height(D)
    t = A.dt{i};
    if isempty(t) || ~isfinite(D.R_v(i)); continue; end
    q = t(:, 1) > 0;
    plot(ax, t(q, 1), t(q, 2) - D.R_v(i), ':', 'Color', [0.3 0.3 0.3]);
end
set(ax, 'XScale', 'log');
xlabel(ax, 'time in the read hold (s)');
ylabel(ax, 'R minus the read right after the SET (\Omega)');
title(ax, '(d) relaxation after the test SET (colour = V_t) and the D write (dotted)');
grid(ax, 'on');
St = A.St;
ne = max([double(c.n_ep); D.e; 1]);
ec = parula(ne);
ax = nexttile(tl);
hold(ax, 'on');
if height(St) > 0
    rj = RandStream('mt19937ar', 'Seed', 5);
    for i = 1:height(St)
        ci = ec(min(max(round(St.e(i)), 1), ne), :);
        jx = 0.012 * (rand(rj) - 0.5);
        plot(ax, St.V(i) + jx - 0.006, St.R_post(i), 'o', 'Color', ci, 'MarkerFaceColor', ci, 'MarkerSize', 5);
        mk = 'x';
        if St.n_hits(i) > 0; mk = '+'; end
        plot(ax, St.V(i) + jx + 0.006, St.R_bias_end(i), mk, 'Color', ci, 'MarkerSize', 7);
    end
end
yline(ax, c.D.lo, '--', 'Color', [0.8 0.2 0.2]);
yline(ax, c.D.hi, '--', 'Color', [0.8 0.2 0.2]);
xlim(ax, [min(c.D.V) - 0.03, max(c.D.V) + 0.03]);
xlabel(ax, 'ladder step bias (V)');
ylabel(ax, '\Omega');
title(ax, '(e) D ladder: read (dot), R at bias (x; + = compliance hit), colour = episode');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
if height(D) > 0
    yyaxis(ax, 'left');
    q = D.outcome == "ready" & D.n_steps > 0;
    if any(q)
        hh(end + 1) = plot(ax, D.e(q), D.V_D(q), 'o', 'Color', [0 0.35 0.75], 'MarkerFaceColor', [0 0.35 0.75], ...
                           'MarkerSize', 6, 'LineStyle', 'none');
        hn{end + 1} = 'V_D (ready)';
    end
    q = D.outcome == "not_ready" & D.n_steps > 0;
    if any(q)
        hh(end + 1) = plot(ax, D.e(q), D.V_D(q), 'o', 'Color', [0.85 0.1 0.1], 'MarkerSize', 7, 'LineStyle', 'none');
        hn{end + 1} = 'last bias (not_ready)';
    end
    q = D.outcome == "overshoot" & D.n_steps > 0;
    if any(q)
        hh(end + 1) = plot(ax, D.e(q), D.V_D(q), '^', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1], ...
                           'MarkerSize', 6, 'LineStyle', 'none');
        hn{end + 1} = 'V_D (overshoot)';
    end
    ylim(ax, [min(c.D.V) - 0.05, max(c.D.V) + 0.05]);
    ylabel(ax, 'V_D (V)');
    yyaxis(ax, 'right');
    hh(end + 1) = plot(ax, D.e, D.R_v, 's', 'Color', [0.45 0.45 0.45], 'MarkerSize', 6, 'LineStyle', 'none');
    hn{end + 1} = 'R_v';
    yline(ax, c.D.hi, ':', 'Color', [0.45 0.45 0.45]);
    ylabel(ax, 'R_v (\Omega)');
end
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
xlabel(ax, 'episode');
title(ax, '(f) D write per episode: V_D (left) and R_v = last ladder read (right, D.hi dotted)');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
