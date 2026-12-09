function A = s15_analyze(Ms, oDir)
%S15_ANALYZE  Stage 15 (RESET-verify + write cycle) analysis of one run tag.
%
%   A = S15_ANALYZE(Ms, oDir) reads measurement_data.csv of every sub run in
%   Ms (cell of the runner metadata M, in run order: run_dir, roles, ep, un,
%   utype, uep, uk, uV, todo, cfg, ph_out, tag, R_cal) and returns A with
%   fields tag, R_cal, cfg, lines, summary, label, png, R (one row per
%   R-verify that started), St (one row per RESET ladder step), U (one row per
%   write cycle that started), LV (one row per test bias), fit (s curve), pb
%   (binary p-bit fit), sep (level separation), cdf (RESET CDF over the ladder
%   and the interval-censored logistic fit of |V_R|), rt / vt (read-hold
%   traces after the test SET / after the R-verify) and fin (final read hold
%   [t R]).
%   Per R-verify: R_rst (after the optional fast RESET pulses), R_pre (read
%   before the ladder), the ladder steps, the outcome (ready / inband = ready
%   without steps / not_ready / overshoot / not_run), V_first, V_R (bias of
%   the step that ended ready or overshoot), V_last, R_v (read after the last
%   step; R_pre when in band), R0 (read after the read hold R.rhold_s) and
%   R0 - R_v. Per ladder step: bias, read before / after, median R at bias of
%   the last 10 valid samples, hits, Imax, duration and early end. Per write
%   cycle: R0u (the last read before the test SET: R0 of the episode, or the
%   first check of a kit run after a restart), r1, R_fin, the relaxation, R_ok
%   (the R-verify of the episode was ready or in band in the same kit run), s
%   = (R0u - r1) / (R0u - Rref) and s30 (with R_fin), both NaN when R0u - Rref
%   <= max(1, 0.02 R0u), and sw = (s > thr).
%   Sub runs are the kit runs of the tag (chunks and restarts after a prepare
%   that ended not_ready / overshoot); only the last one holds the final read
%   hold. Lines: RUN, RVERIFY (2), RLADDER (one per ladder bias), RCDF, LEVEL
%   (one per test bias), SEP, SFIT (state = log R0u), PBIT, TREND, STAT,
%   RELAX, LABEL. With oDir: s15_rverify.csv, s15_steps.csv, s15_writes.csv,
%   s15_levels.csv, s15_summary.txt and <tag>_stage15.png (2 x 3). MATLAB only.
if nargin < 2; oDir = ''; end
if isstruct(Ms); Ms = {Ms}; end
M1 = Ms{1};
c = M1.cfg;
R = table();
U = table();
St = table();
RT = {};
VT = {};
fin = zeros(0, 2);
for j = 1:numel(Ms)
    M = Ms{j};
    T = readtable(fullfile(M.run_dir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    [H, tr, rd] = local_holds(T);
    H = local_map(H, M);
    [Rj, Uj, Sj, fj, rj, vj] = local_rows(H, tr, rd, M, j, c);
    R = [R; Rj]; %#ok<AGROW>
    U = [U; Uj]; %#ok<AGROW>
    St = [St; Sj]; %#ok<AGROW>
    RT = [RT; rj]; %#ok<AGROW>
    VT = [VT; vj]; %#ok<AGROW>
    if ~isempty(fj); fin = fj; end
end
if height(U) > 0
    [~, o] = sort(U.u);
    U = U(o, :);
    RT = RT(o);
end
if height(R) > 0
    [~, o] = sort(R.u);
    R = R(o, :);
    VT = VT(o);
end
U = local_link(U, R, c);
rcal = NaN;
if isfield(M1, 'R_cal') && ~isempty(M1.R_cal); rcal = double(M1.R_cal); end
Vl = double(c.test.V(:)).';
LV = local_levels(U, Vl);
fit = local_sfit(U, Vl);
pb = local_pfit(U);
sep = local_seps(LV);
cdf = local_rcdf(R, c);
A = struct('tag', char(M1.tag), 'R_cal', rcal, 'cfg', c, 'lines', {{}}, 'summary', {{}}, 'label', '', 'png', '', ...
           'R', R, 'St', St, 'U', U, 'LV', LV, 'fit', fit, 'pb', pb, 'sep', sep, 'cdf', cdf, 'rt', {RT}, ...
           'vt', {VT}, 'fin', fin);
[A.lines, A.summary, A.label] = local_lines(A, numel(Ms));
if isempty(oDir); return; end
if ~exist(oDir, 'dir'); mkdir(oDir); end
writetable(R, fullfile(oDir, 's15_rverify.csv'));
writetable(St, fullfile(oDir, 's15_steps.csv'));
writetable(U, fullfile(oDir, 's15_writes.csv'));
writetable(LV, fullfile(oDir, 's15_levels.csv'));
try
    A.png = local_plot(A, fullfile(oDir, sprintf('%s_stage15.png', A.tag)));
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(oDir, 's15_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr, rd] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s14_analyze, plus th_max =
% last t_hold of the hold and Rb10 = median R at bias of the last 10 valid
% samples); tr{k} = [t_hold, R] of the valid samples of hold k (finite, R > 0,
% no compliance hit); rd = [t R phase_index] of the valid reads in time order.
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
ids = unique(T.hold_index(b));
n = numel(ids);
z = NaN(n, 1);
H = table(ids(:), z, strings(n, 1), z, z, z, z, z, z, z, z, z, z, z, z, 'VariableNames', ...
          {'hold_index', 'phase_index', 'ptype', 'bias_V', 't0', 't1', 'th_max', 'n', 'n_hits', 'Rb0', 'Rb1', ...
           'Rb10', 'R_pre', 'R_post', 'Imax_mA'});
tr = cell(n, 1);
rdk = T.sample_kind == "read" & ok & isfinite(R) & R > 0 & T.compliance_hit == 0;
[tR, is] = sort(T.timestamp_s(rdk));
vR = R(rdk);
vR = vR(is);
pR = double(T.phase_index(rdk));
pR = pR(is);
rd = [tR(:), vR(:), pR(:)];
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
    H.th_max(k) = max(th);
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
        H.Rb10(k) = median(r(max(1, end - 9):end));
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

function [R, U, St, fin, rt, vt] = local_rows(H, tr, rd, M, j, c)
% One row per R-verify and per write cycle of the sub run that started, one
% row per RESET ladder step; fin: trace of the final read hold (empty when it
% did not run); rt / vt: read-hold traces after the test SET / after the
% R-verify; rd: valid reads [t R phase_index] in time order (R_pre of an
% R-verify without ladder steps is the last read of the phases up to its
% prepare: the kit compares the read it already has with the band).
ro = cellstr(M.roles);
unP = local_num(M.un);
todo = local_num(M.todo);
ut = char(M.utype);
uep = local_num(M.uep);
uk = local_num(M.uk);
uV = local_num(M.uV);
lo = double(c.R.lo);
hi = double(c.R.hi);
hs = double(c.R.hold_s);
uR = todo(ut(todo) == 'R');
uU = todo(ut(todo) == 'U');
nR = numel(uR);
nU = numel(uU);
rcols = {'u', 'e', 'R_rst', 'R_pre', 'n_steps', 'V_first', 'V_R', 'V_last', 'R_v', 'Rb_end', 'R0', 'relax', ...
         'vx1', 'vxend', 'vslope', 'in_band', 'Imax_lad_mA', 'hits_lad', 'Imax_mA', 'n_hits'};
X = struct();
for i = 1:numel(rcols); X.(rcols{i}) = NaN(nR, 1); end
oc = strings(nR, 1);
used = false(nR, 1);
vt = cell(nR, 1);
St = table();
for i = 1:nR
    u = uR(i);
    p = find(strcmp(ro, 'rprep') & unP == u, 1);
    o = string(local_outcome(M, p));
    hu = H.un == u;
    if ~any(hu) && o == "not_run"; continue; end
    used(i) = true;
    X.u(i) = u;
    X.e(i) = uep(u);
    X.R_rst(i) = local_last(H, hu & H.role == "rrst");
    kp = find(hu & H.role == "rprep");
    [~, ix] = sort(H.t0(kp));
    kp = kp(ix);
    V = H.bias_V(kp);
    Rp = H.R_post(kp);
    n = numel(kp);
    X.n_steps(i) = n;
    if n > 0
        X.R_pre(i) = H.R_pre(kp(1));
    elseif ~isempty(p) && ~isempty(rd)
        q = find(rd(:, 3) <= p, 1, 'last');
        if ~isempty(q); X.R_pre(i) = rd(q, 2); end
    end
    if o == "ready" && n == 0; o = "inband"; end
    oc(i) = o;
    if n > 0
        X.V_first(i) = V(1);
        X.V_last(i) = V(end);
        X.R_v(i) = Rp(end);
        X.Rb_end(i) = H.Rb1(kp(end));
        if any(o == ["ready", "overshoot"]); X.V_R(i) = V(end); end
        X.Imax_lad_mA(i) = max(H.Imax_mA(kp));
        X.hits_lad(i) = sum(H.n_hits(kp));
        Rprev = [X.R_pre(i); Rp(1:end - 1)];
        so = repmat("next", n, 1);
        so(end) = o;
        early = double(H.th_max(kp) < hs - 0.5);
        St = [St; table(repmat(string(M.tag), n, 1), j * ones(n, 1), u * ones(n, 1), uep(u) * ones(n, 1), ...
                        (1:n).', V, Rprev, Rp, H.Rb10(kp), H.Rb1(kp), H.n(kp), H.n_hits(kp), H.Imax_mA(kp), ...
                        H.th_max(kp), early, so, 'VariableNames', {'tag', 'sub', 'u', 'e', 'k', 'V', 'R_prev', ...
                        'R_post', 'Rb_med', 'Rb_end', 'n', 'n_hits', 'Imax_mA', 'dur', 'early', 'step_out'})]; %#ok<AGROW>
    elseif o == "inband"
        X.R_v(i) = X.R_pre(i);
    end
    k1 = find(hu & H.role == "rrh", 1, 'last');
    if ~isempty(k1)
        X.R0(i) = H.R_post(k1);
        vt{i} = tr{k1};
        [X.vx1(i), ~, ~, X.vxend(i), X.vslope(i)] = local_relax(tr{k1});
    end
    X.relax(i) = X.R0(i) - X.R_v(i);
    if isfinite(X.R_v(i)); X.in_band(i) = double(X.R_v(i) >= lo && X.R_v(i) <= hi); end
    if any(hu)
        X.Imax_mA(i) = max(H.Imax_mA(hu));
        X.n_hits(i) = sum(H.n_hits(hu));
    end
end
R = struct2table(X);
R.outcome = oc;
R.tag = repmat(string(M.tag), nR, 1);
R.sub = j * ones(nR, 1);
R = R(used, :);
vt = vt(used);
ucols = {'u', 'e', 'k', 'V_t', 'R0u', 'r1', 'R_fin', 'Rb_test', 'Rb_tmed', 'rx1', 'rx5', 'rx10', 'rxend', ...
         'rslope', 'Imax_mA', 'n_hits'};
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
    kt = find(hu & H.role == "test", 1, 'last');
    if ~isempty(kt)
        Y.R0u(i) = H.R_pre(kt);
        Y.r1(i) = H.R_post(kt);
        Y.Rb_test(i) = H.Rb1(kt);
        if ~isempty(tr{kt}); Y.Rb_tmed(i) = median(tr{kt}(:, 2)); end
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

function U = local_link(U, R, c)
% Adds per write cycle the R-verify of its episode (R0, V_R, R_v, R_out,
% R_ok = ready or in band in the same kit run, R_sub), the window win = R0u -
% Rref, drop = R0u - r1, dfin = R_fin - r1, s = drop / win and s30 = (R0u -
% R_fin) / win when win > max(1, 0.02 R0u), and sw = (s > thr).
n = height(U);
z = NaN(n, 1);
U.R0 = z; U.V_R = z; U.R_v = z; U.R_out = strings(n, 1); U.R_ok = zeros(n, 1); U.R_sub = z;
U.win = z; U.drop = z; U.dfin = z; U.s = z; U.s30 = z; U.sw = z;
rf = double(c.Rref);
thr = double(c.thr);
hasR = height(R) > 0;
for i = 1:n
    d = [];
    if hasR; d = find(R.e == U.e(i), 1, 'last'); end
    if ~isempty(d)
        U.R0(i) = R.R0(d);
        U.V_R(i) = R.V_R(d);
        U.R_v(i) = R.R_v(d);
        U.R_out(i) = R.outcome(d);
        U.R_ok(i) = double(any(R.outcome(d) == ["ready", "inband"]) && R.sub(d) == U.sub(i));
        U.R_sub(i) = R.sub(d);
    else
        U.R_out(i) = "none";
    end
    U.win(i) = U.R0u(i) - rf;
    U.drop(i) = U.R0u(i) - U.r1(i);
    U.dfin(i) = U.R_fin(i) - U.r1(i);
    if isfinite(U.win(i)) && U.win(i) > max(1, 0.02 * U.R0u(i))
        U.s(i) = U.drop(i) / U.win(i);
        U.s30(i) = (U.R0u(i) - U.R_fin(i)) / U.win(i);
    end
    if isfinite(U.s(i)); U.sw(i) = double(U.s(i) > thr); end
end
end

function LV = local_levels(U, Vl)
% One row per test bias: n, n_ok (R ok), median R0u, mean / SD of r1, R_fin,
% s, s30, median s, median drop R0u - r1, median R_fin - r1, median relaxation
% slope, p-bit count k_sw / n_sw with the Wilson 95 % interval.
nV = numel(Vl);
cols = {'V', 'n', 'n_ok', 'R0u_med', 'r1_m', 'r1_sd', 'fin_m', 'fin_sd', 'drop_med', 's_m', 's_sd', 's_med', ...
        's30_m', 's30_sd', 'dfin_med', 'sl_med', 'k_sw', 'n_sw', 'p_sw', 'p_lo', 'p_hi'};
X = struct();
for i = 1:numel(cols); X.(cols{i}) = NaN(nV, 1); end
for i = 1:nV
    X.V(i) = Vl(i);
    if height(U) == 0; X.n(i) = 0; continue; end
    k = abs(U.V_t - Vl(i)) < 1e-9;
    X.n(i) = nnz(k);
    X.n_ok(i) = nnz(k & U.R_ok == 1);
    X.R0u_med(i) = local_med(U.R0u(k));
    [X.r1_m(i), X.r1_sd(i)] = local_msd(U.r1(k));
    [X.fin_m(i), X.fin_sd(i)] = local_msd(U.R_fin(k));
    X.drop_med(i) = local_med(U.drop(k));
    [X.s_m(i), X.s_sd(i)] = local_msd(U.s(k));
    X.s_med(i) = local_med(U.s(k));
    [X.s30_m(i), X.s30_sd(i)] = local_msd(U.s30(k));
    X.dfin_med(i) = local_med(U.dfin(k));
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
% when its d' to every kept level is >= 2; levels with n < 2 skipped) and the
% mutual information (bits) for equiprobable inputs and Gaussian levels.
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
% cycles with b = 0 (no-state model) and with V_h = a + b * (log R0u - mlog)
% (state model on the read before the test SET; mlog = mean log R0u; LR test
% of b against the no-state model on the same cycles, chi2 1 df). Vmed: [V
% median s n] per test bias; res: s minus the no-state curve per row of U.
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
ks = k & isfinite(U.R0u) & U.R0u > 0;
if nnz(ks) < 5 || numel(unique(U.V_t(ks))) < 2; return; end
x = log(U.R0u(ks));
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

function C = local_rcdf(R, c)
% RESET CDF over the ladder: P(|V_R| <= |V|) per ladder bias over the
% R-verifies that stepped (ready / overshoot: the RESET came at the bias of
% the last step; not_ready: beyond the top of the ladder), V50 by linear
% interpolation where it crosses 0.5, and the interval-censored logistic ML
% fit of the RESET threshold |V_R| (a RESET at step k lies in (|V(k-1)|,
% |V(k)|], at the first step in (-Inf, |V(1)|], a not_ready in (|V(end)|, Inf)).
Vl = abs(double(c.R.V(:)).');
C = struct('V', Vl, 'P', NaN(size(Vl)), 'n', 0, 'k', 0, 'V50', NaN, 'v50txt', 'n/a', ...
           'fit', struct('n', 0, 'V50', NaN, 'w', NaN, 'nll', NaN, 'edge', false));
if height(R) == 0; return; end
q = R.n_steps > 0 & ismember(R.outcome, ["ready", "overshoot", "not_ready"]);
C.n = nnz(q);
if C.n == 0; return; end
okR = q & ismember(R.outcome, ["ready", "overshoot"]);
C.k = nnz(okR);
vr = abs(R.V_R(okR));
for i = 1:numel(Vl)
    C.P(i) = nnz(vr <= Vl(i) + 1e-9) / C.n;
end
i5 = find(C.P >= 0.5, 1);
if isempty(i5)
    C.v50txt = sprintf('> %.2f', Vl(end));
elseif i5 == 1
    C.V50 = Vl(1);
    C.v50txt = sprintf('<= %.2f', Vl(1));
else
    C.V50 = Vl(i5 - 1) + (0.5 - C.P(i5 - 1)) / (C.P(i5) - C.P(i5 - 1)) * (Vl(i5) - Vl(i5 - 1));
    C.v50txt = sprintf('%.3f', C.V50);
end
ix = find(q);
a = -Inf(C.n, 1);
b = Inf(C.n, 1);
for m = 1:C.n
    r = ix(m);
    [~, kk] = min(abs(Vl - abs(R.V_last(r))));
    if okR(r)
        b(m) = Vl(kk);
        if kk > 1; a(m) = Vl(kk - 1); end
    else
        a(m) = Vl(kk);
    end
end
C.fit = local_rfit(a, b, Vl);
end

function F = local_rfit(a, b, Vl)
% Interval-censored logistic ML fit of a threshold v in (a, b]: P = F(b) -
% F(a), F(v) = 1 / (1 + exp(-(v - V50) / w)) (bounded: V50 0.3..2.5 V, w
% 0.003..0.5 V). edge: V50 outside the ladder +- 0.05 V or w >= 0.45 V (no
% RESET inside the ladder or every RESET at the first step), or w at its lower
% bound (every RESET inside one ladder step: the spread is not resolved).
F = struct('n', numel(a), 'V50', NaN, 'w', NaN, 'nll', NaN, 'edge', false);
if F.n < 3 || ~any(isfinite(b)) || ~any(isfinite(a)); return; end
f = @(t) local_inll(t, a, b);
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
best = Inf;
tb = [NaN NaN];
for v0 = [Vl(1), median(Vl), Vl(end)]
    for lw0 = log([0.01 0.05 0.2])
        [t, r] = fminsearch(f, [v0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
F.V50 = min(max(tb(1), 0.3), 2.5);
F.w = exp(min(max(tb(2), log(0.003)), log(0.5)));
F.nll = best;
F.edge = F.V50 < Vl(1) - 0.05 || F.V50 > Vl(end) + 0.05 || F.w >= 0.45 || F.w <= 0.0031;
end

function r = local_inll(t, a, b)
% Negative log-likelihood of the interval-censored bounded logistic (local_rfit).
vh = min(max(t(1), 0.3), 2.5);
w = exp(min(max(t(2), log(0.003)), log(0.5)));
Fa = 1 ./ (1 + exp(-(a - vh) / w));
Fb = 1 ./ (1 + exp(-(b - vh) / w));
r = -sum(log(max(Fb - Fa, 1e-12)));
end

function [L, S, lab] = local_lines(A, nSub)
% Text lines (A15), the summary and the loose label.
R = A.R;
U = A.U;
St = A.St;
c = A.cfg;
F = A.fit;
LV = A.LV;
pb = A.pb;
sp = A.sep;
C = A.cdf;
thr = double(c.thr);
rf = double(c.Rref);
Vlad = round(double(c.R.V(:)).', 3);
L = {};
nR = height(R);
nU = height(U);
oc = strings(0, 1);
if nR > 0; oc = R.outcome; end
nRd = nnz(oc == "ready");
nIb = nnz(oc == "inband");
nNr = nnz(oc == "not_ready");
nOv = nnz(oc == "overshoot");
nNo = nnz(oc == "not_run");
nRun = nR - nNo;
nOk = nRd + nIb;
stp = false(nR, 1);
rs = false(nR, 1);
if nR > 0
    stp = R.n_steps > 0 & ismember(oc, ["ready", "overshoot", "not_ready"]);
    rs = R.n_steps > 0 & oc == "ready";
end
nOkU = 0;
if nU > 0; nOkU = nnz(U.R_ok == 1); end
L{end + 1} = sprintf(['RUN %s: %d kit runs; %d R-verifies (ready %d, in band %d, not_ready %d, overshoot %d, ' ...
                      'not_run %d, stopped %d); %d write cycles (R ok %d) | R_cal %s Ohm | Imax ladder %s mA, ' ...
                      'write cycles %s mA | compliance hits ladder %d, all %d'], A.tag, nSub, nR, nRd, nIb, nNr, ...
                     nOv, nNo, nR - nOk - nNr - nOv - nNo, nU, nOkU, local_g(A.R_cal, 4), ...
                     local_g(local_max(R.Imax_lad_mA), 3), local_g(local_max(U.Imax_mA), 3), ...
                     sum(R.hits_lad, 'omitnan'), sum([R.n_hits; U.n_hits], 'omitnan'));
[cl, ch] = local_wilson(nOk, nRun);
pOk = NaN;
if nRun > 0; pOk = nOk / nRun; end
L{end + 1} = sprintf(['RVERIFY R ok (ready or in band) %d/%d = %s%% (CI %s..%s%%); ready after steps %d of %d that ' ...
                      'stepped; steps median %s [%s..%s]; V_R median %s [%s..%s] V; R at bias at the end of the ' ...
                      'ready step median %s Ohm'], nOk, nRun, local_g(100 * pOk, 3), local_g(100 * cl, 3), ...
                     local_g(100 * ch, 3), nRd, nnz(stp), local_g(local_med(R.n_steps(stp)), 3), ...
                     local_g(local_min(R.n_steps(stp)), 3), local_g(local_max(R.n_steps(stp)), 3), ...
                     local_g(local_med(R.V_R(rs)), 3), local_g(local_min(R.V_R(rs)), 3), ...
                     local_g(local_max(R.V_R(rs)), 3), local_g(local_med(R.Rb_end(rs)), 4));
w0 = R.R0(oc ~= "not_run") - rf;
L{end + 1} = sprintf(['RVERIFY reads: R_pre median %s [%s..%s], R_v median %s [%s..%s], R0 median %s [%s..%s] Ohm; ' ...
                      'R0 - R_v median %s [%s..%s] Ohm; R0 - Rref median %s Ohm (Rref %g); R_v > 100 Ohm: %d'], ...
                     local_g(local_med(R.R_pre), 4), local_g(local_min(R.R_pre), 4), local_g(local_max(R.R_pre), 4), ...
                     local_g(local_med(R.R_v), 4), local_g(local_min(R.R_v), 4), local_g(local_max(R.R_v), 4), ...
                     local_g(local_med(R.R0), 4), local_g(local_min(R.R0), 4), local_g(local_max(R.R0), 4), ...
                     local_g(local_med(R.relax), 3), local_g(local_min(R.relax), 3), local_g(local_max(R.relax), 3), ...
                     local_g(local_med(w0), 3), rf, nnz(R.R_v > 100));
if height(St) == 0
    L{end + 1} = 'RLADDER no ladder steps (every R-verify in band or not run)';
else
    vs = unique([Vlad, round(St.V.', 3)]);
    [~, o] = sort(abs(vs));
    vs = vs(o);
    for i = 1:numel(vs)
        k = abs(St.V - vs(i)) < 1e-9;
        nr = nnz(rs & abs(R.V_R - vs(i)) < 1e-9);
        no = nnz(oc == "overshoot" & abs(R.V_R - vs(i)) < 1e-9);
        L{end + 1} = sprintf(['RLADDER %+.2f V: reached %d, ready %d, overshoot %d, early end %d; read median %s ' ...
                              'Ohm, R at bias median %s Ohm; Imax %s mA, hits %d (in %d steps)'], vs(i), nnz(k), nr, ...
                             no, nnz(k & St.early == 1), local_g(local_med(St.R_post(k)), 4), ...
                             local_g(local_med(St.Rb_med(k)), 4), local_g(local_max(St.Imax_mA(k)), 3), ...
                             sum(St.n_hits(k)), nnz(k & St.n_hits > 0)); %#ok<AGROW>
    end
end
pc = strjoin(arrayfun(@(v, p) sprintf('%.2f:%s', v, local_g(p, 2)), C.V, C.P, 'UniformOutput', false), ' ');
L{end + 1} = sprintf(['RCDF P(|V_R| <= |V|) over %d R-verifies that stepped (%d RESET in the ladder, not_ready ' ...
                      'counted beyond %.2f V): %s; V50 %s V; interval-censored logistic V50_R %s V, w_R %s V ' ...
                      '(n %d, edge %d)'], C.n, C.k, C.V(end), pc, C.v50txt, local_g(C.fit.V50, 4), ...
                     local_g(C.fit.w, 3), C.fit.n, C.fit.edge);
for i = 1:height(LV)
    L{end + 1} = sprintf(['LEVEL %.3f V: n %d (R ok %d); R0u median %s; r1 %s +- %s, R_fin %s +- %s Ohm; R0u - r1 ' ...
                          'median %s Ohm; s %s +- %s (median %s), s30 %s; P(s > %g) %d/%d = %s (CI %s..%s); ' ...
                          'R_fin - r1 median %s Ohm'], LV.V(i), LV.n(i), LV.n_ok(i), local_g(LV.R0u_med(i), 4), ...
                         local_g(LV.r1_m(i), 4), local_g(LV.r1_sd(i), 3), local_g(LV.fin_m(i), 4), ...
                         local_g(LV.fin_sd(i), 3), local_g(LV.drop_med(i), 3), local_g(LV.s_m(i), 3), ...
                         local_g(LV.s_sd(i), 2), local_g(LV.s_med(i), 3), local_g(LV.s30_m(i), 3), thr, ...
                         LV.k_sw(i), LV.n_sw(i), local_g(LV.p_sw(i), 2), local_g(LV.p_lo(i), 2), ...
                         local_g(LV.p_hi(i), 2), local_g(LV.dfin_med(i), 3)); %#ok<AGROW>
end
L{end + 1} = sprintf(['SEP adjacent d'' in test-bias order: r1 %s, R_fin %s, s %s; separable levels (greedy, d'' >= 2 ' ...
                      'to every kept level) r1 %d, R_fin %d, s %d of %d; mutual information r1 %s, R_fin %s, s %s bits ' ...
                      '(max %s; n per level %s)'], mat2str(round(sp.r1_dp, 2)), mat2str(round(sp.fin_dp, 2)), ...
                     mat2str(round(sp.s_dp, 2)), sp.r1_ns, sp.fin_ns, sp.s_ns, height(LV), local_g(sp.r1_mi, 3), ...
                     local_g(sp.fin_mi, 3), local_g(sp.s_mi, 3), local_g(sp.mi_max, 3), mat2str(LV.n.'));
L{end + 1} = sprintf(['SFIT n %d: no-state V_h %s V, w %s V, residual SD %s (at edge %d); state model V_h %s V at R0u ' ...
                      '%s Ohm (geometric mean), w %s V, V_h shift per +10%% R0u %s V (LR p %s), SD %s (R0u %s..%s ' ...
                      'Ohm); median s %s at %s V'], F.n, local_g(F.a0, 4), local_g(F.w0, 3), local_g(F.sd0, 3), ...
                     F.edge, local_g(F.a, 4), local_g(exp(F.mlog), 4), local_g(F.w, 3), local_g(F.dV10, 3), ...
                     local_g(F.p_b, 2), local_g(F.sd, 3), local_g(F.Rlo, 4), local_g(F.Rhi, 4), ...
                     mat2str(round(F.Vmed(:, 2).', 2)), mat2str(F.Vmed(:, 1).'));
L{end + 1} = sprintf(['PBIT P(s > %g) %s at %s V; logistic ML fit V50 %s V, width %s V (deviance %s vs constant %s, ' ...
                      'LR p %s); test biases with 0.1 <= P <= 0.9: %d of %d'], thr, mat2str(round(LV.p_sw.', 2)), ...
                     mat2str(LV.V.'), local_g(pb.V50, 4), local_g(pb.wp, 3), local_g(pb.dev, 3), local_g(pb.dev0, 3), ...
                     local_g(pb.p_lr, 2), pb.ns, height(LV));
vRa = NaN(nR, 1);
if nR > 0; vRa(rs) = abs(R.V_R(rs)); end
[b0, p0] = local_trend(R.R0, R.e);
[bV, pV] = local_trend(vRa, R.e);
[bv, pv] = local_trend(R.R_v, R.e);
[bR, pR] = local_trend(F.res, U.e);
[bF, pF] = local_trend(U.R_fin, U.e);
L{end + 1} = sprintf(['TREND per 10 episodes: R0 %s Ohm (p %s); |V_R| (ready) %s V (p %s); R_v %s Ohm (p %s); ' ...
                      's residual (no-state fit) %s (p %s); R_fin %s Ohm (p %s)'], local_g(10 * b0, 3), ...
                     local_g(p0, 2), local_g(10 * bV, 3), local_g(pV, 2), local_g(10 * bv, 3), local_g(pv, 2), ...
                     local_g(10 * bR, 3), local_g(pR, 2), local_g(10 * bF, 3), local_g(pF, 2));
eh = floor(double(c.n_ep) / 2);
nm = {'R0', '|V_R|', 'R_v', 's residual', 'R_fin'};
yy = {R.R0, vRa, R.R_v, F.res, U.R_fin};
xx = {R.e, R.e, R.e, U.e, U.e};
pp = [p0, pV, pv, pR, pF];
sx = cell(1, numel(nm));
for i = 1:numel(nm)
    [m1, m2] = local_half(yy{i}, xx{i}, eh);
    sx{i} = sprintf('%s %s -> %s (p %s)', nm{i}, local_g(m1, 4), local_g(m2, 4), local_g(pp(i), 2));
end
L{end + 1} = sprintf('STAT median in episodes 1..%d -> %d..%d (trend p): %s; trends with p >= 0.05: %d of %d with data', ...
                     eh, eh + 1, c.n_ep, strjoin(sx, '; '), nnz(isfinite(pp) & pp >= 0.05), nnz(isfinite(pp)));
iStat = numel(L);
L{end + 1} = sprintf(['RELAX after the R-verify (read hold %g s): R0 - R_v median %s [%s..%s] Ohm, slope median %s ' ...
                      'Ohm/decade | after the test SET (read hold %g s): R_fin - r1 median %s [%s..%s] Ohm, per V_t ' ...
                      '%s Ohm; slope median %s Ohm/decade; s30 - s median %s'], c.R.rhold_s, ...
                     local_g(local_med(R.relax), 3), local_g(local_min(R.relax), 3), local_g(local_max(R.relax), 3), ...
                     local_g(local_med(R.vslope), 3), c.rhold1_s, local_g(local_med(U.dfin), 3), ...
                     local_g(local_min(U.dfin), 3), local_g(local_max(U.dfin), 3), mat2str(round(LV.dfin_med.', 2)), ...
                     local_g(local_med(U.rslope), 3), local_g(local_med(U.s30 - U.s), 2));
mw = local_med(w0);
parts = {};
if nRun == 0
    parts{end + 1} = 'R-verify n/a';
elseif pOk >= 0.6 && mw >= 5
    parts{end + 1} = 'window reopened';
elseif pOk < 0.2
    parts{end + 1} = 'RESET-verify fails';
elseif pOk >= 0.6
    parts{end + 1} = 'RESET-verify works, window < 5 Ohm';
else
    parts{end + 1} = 'RESET-verify partial';
end
mxv = local_max(R.R_v);
if isfinite(mxv) && mxv > 100; parts{end + 1} = sprintf('over-RESET (R_v up to %s Ohm)', local_g(mxv, 4)); end
spn = local_span(R.V_R(rs), Vlad);
if spn >= 3; parts{end + 1} = sprintf('RESET p-bit spread (V_R over %d ladder levels)', spn); end
nsep = max(sp.r1_ns, sp.fin_ns);
rho = local_spear(U.V_t, U.s);
med = LV.s_med(isfinite(LV.s_med));
nInv = nnz(diff(med) < 0);
mono = isfinite(rho) && rho >= 0.6 && nInv <= 1;
pbit = mono && any(sp.s_dp < 2);
if nsep >= 3
    parts{end + 1} = sprintf('multi-level write (%d separable levels)', nsep);
elseif nsep == 0
    parts{end + 1} = 'separable levels n/a';
else
    parts{end + 1} = sprintf('%d separable level(s)', nsep);
end
if pbit
    parts{end + 1} = 'p-bit (monotonic, overlapping)';
elseif mono
    parts{end + 1} = 'monotonic';
elseif numel(med) < 3
    parts{end + 1} = 'monotonic n/a';
else
    parts{end + 1} = 'not monotonic';
end
p4 = [p0, pV, pR, pF];
n4 = {'R0', '|V_R|', 's residual', 'R_fin'};
if ~any(isfinite(p4))
    parts{end + 1} = 'stationarity n/a';
elseif all(p4(isfinite(p4)) >= 0.05)
    parts{end + 1} = 'stationary';
else
    parts{end + 1} = ['drifting (' strjoin(n4(isfinite(p4) & p4 < 0.05), ', ') ')'];
end
lab = strjoin(parts, ' + ');
L{end + 1} = sprintf(['LABEL %s (loose: R ok %s%%, median R0 - Rref %s Ohm; window reopened if R ok >= 60%% and ' ...
                      'median R0 - Rref >= 5 Ohm; RESET-verify fails if R ok < 20%%; over-RESET if any R_v > 100 Ohm; ' ...
                      'RESET p-bit spread if the ready V_R span >= 3 ladder levels; separable / monotonic (Spearman ' ...
                      '%s, %d inversions) / p-bit / stationary (R0, |V_R|, s residual, R_fin) as stage 14)'], lab, ...
                     local_g(100 * pOk, 3), local_g(mw, 3), local_g(rho, 2), nInv);
S = {L{1}, sprintf('R ok %d/%d, ready after steps %d/%d, V_R median %s V, R0 median %s Ohm, R0 - R_v median %s Ohm', ...
                   nOk, nRun, nRd, nnz(stp), local_g(local_med(R.V_R(rs)), 3), local_g(local_med(R.R0), 4), ...
                   local_g(local_med(R.relax), 3)), ...
     sprintf('RESET CDF V50 %s V; fit V50_R %s V, w_R %s V', C.v50txt, local_g(C.fit.V50, 4), local_g(C.fit.w, 3)), ...
     sprintf('separable levels r1 %d / R_fin %d / s %d of %d; s curve V_h %s V, w %s V; p-bit V50 %s V, width %s V', ...
             sp.r1_ns, sp.fin_ns, sp.s_ns, height(LV), local_g(F.a0, 4), local_g(F.w0, 3), local_g(pb.V50, 4), ...
             local_g(pb.wp, 3)), ...
     L{iStat}, L{end}};
end

function [m1, m2] = local_half(y, e, eh)
% Medians of the finite y in episodes <= eh and > eh.
y = y(:);
e = e(:);
m1 = local_med(y(e <= eh));
m2 = local_med(y(e > eh));
end

function n = local_span(v, Vl)
% Ladder levels spanned by the biases v (index range + 1 on the ladder Vl; 0 when none).
v = v(isfinite(v));
n = 0;
if isempty(v) || isempty(Vl); return; end
ix = zeros(numel(v), 1);
for i = 1:numel(v)
    [~, ix(i)] = min(abs(Vl - v(i)));
end
n = max(ix) - min(ix) + 1;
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

function local_ylog(ax, v)
% Log y axis when the finite positive values span more than a factor 4.
v = v(isfinite(v) & v > 0);
if numel(v) >= 2 && max(v) / min(v) > 4; set(ax, 'YScale', 'log'); end
end

function png = local_plot(A, png)
% 2 x 3 figure: (a) reads per episode, (b) written level per test bias, (c) s
% and P(s > thr) against the test bias with fits, (d) read-hold relaxation,
% (e) the RESET ladder (read after each step and R at bias against |V|) and
% (f) |V_R| and R0 per episode.
R = A.R;
U = A.U;
St = A.St;
c = A.cfg;
F = A.fit;
LV = A.LV;
pb = A.pb;
rf = double(c.Rref);
Va = abs(double(c.R.V(:)).');
Vl = double(c.test.V(:)).';
nV = numel(Vl);
vc = turbo(nV + 1);
vc = vc(1:nV, :);
red = [0.8 0.2 0.2];
gry = [0.45 0.45 0.45];
blu = [0 0.35 0.75];
ne = max([double(c.n_ep); R.e; 1]);
fig = figure('Visible', 'off', 'Position', [40 40 2000 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('R4C5 stage 15 RESET-verify + one test SET per episode, run %s', A.tag), A.label}, ...
      'Interpreter', 'none', 'FontSize', 12);
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
yv = rf;
if height(R) > 0
    hh(end + 1) = plot(ax, R.e, R.R_pre, 'd', 'Color', red, 'MarkerSize', 6);
    hh(end + 1) = plot(ax, R.e, R.R0, 'd', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 6);
    hn = [hn, {'R_pre', 'R0'}];
    yv = [yv; R.R_pre; R.R0];
end
if height(U) > 0
    for i = 1:nV
        k = abs(U.V_t - Vl(i)) < 1e-9;
        if ~any(k); continue; end
        hh(end + 1) = plot(ax, U.e(k), U.r1(k), 'o', 'Color', vc(i, :), 'MarkerFaceColor', vc(i, :), ...
                           'MarkerSize', 5); %#ok<AGROW>
        plot(ax, U.e(k), U.R_fin(k), 's', 'Color', vc(i, :), 'MarkerSize', 7);
        hn = [hn, {sprintf('r1 %.2f V', Vl(i))}]; %#ok<AGROW>
    end
    yv = [yv; U.r1; U.R_fin];
end
yline(ax, rf, ':', 'Rref', 'Color', gry);
local_ylog(ax, yv);
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'eastoutside', 'Interpreter', 'none'); end
xlim(ax, [0.5, ne + 0.5]);
xlabel(ax, 'episode');
ylabel(ax, 'read (\Omega)');
title(ax, '(a) R_{pre}, R0 (diamonds), r1 (dot), R_{fin} (square)');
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
    errorbar(ax, i + 0.25, LV.fin_m(i), LV.fin_sd(i), 'o', 'Color', gry, 'MarkerSize', 4, 'LineWidth', 1.2);
end
if height(U) > 0
    m0 = local_med(U.R0u);
    if isfinite(m0); yline(ax, m0, ':', 'median R0u', 'Color', red); end
end
yline(ax, rf, ':', 'Rref', 'Color', gry, 'LabelHorizontalAlignment', 'left');
set(ax, 'XTick', 1:nV, 'XTickLabel', cellstr(compose('%.2f', Vl)));
xlim(ax, [0.5, nV + 0.5]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 'read (\Omega)');
title(ax, sprintf('(b) r1 (dot), R_{fin} after %g s (square); mean \\pm SD: r1 black, R_{fin} grey', c.rhold1_s));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
vv = linspace(min(Vl) - 0.1, max(Vl) + 0.1, 200);
ys = [-0.2, 1.2];
if height(U) > 0
    oc = parula(max(height(U), 2));
    [~, ordr] = sort(U.e);
    for ii = 1:height(U)
        i = ordr(ii);
        plot(ax, U.V_t(i) - 0.008, U.s(i), 'o', 'Color', oc(ii, :), 'MarkerFaceColor', oc(ii, :), 'MarkerSize', 5);
    end
    sv = U.s(isfinite(U.s));
    if ~isempty(sv); ys = [max(min(-0.2, min(sv) - 0.1), -2), min(max(1.2, max(sv) + 0.1), 3)]; end
end
if isfinite(F.a0); plot(ax, vv, 1 ./ (1 + exp(-(vv - F.a0) / F.w0)), 'k-', 'LineWidth', 1.2); end
errorbar(ax, LV.V + 0.008, LV.p_sw, LV.p_sw - LV.p_lo, LV.p_hi - LV.p_sw, 's', 'Color', [0.85 0.1 0.1], ...
         'MarkerFaceColor', [0.85 0.1 0.1]);
if isfinite(pb.V50); plot(ax, vv, 1 ./ (1 + exp(-(vv - pb.V50) / pb.wp)), '-', 'Color', [0.85 0.1 0.1]); end
yline(ax, c.thr, ':');
ylim(ax, ys);
xlim(ax, [min(Vl) - 0.1, max(Vl) + 0.1]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's = (R0u - r1) / (R0u - Rref);  P(s > thr)');
title(ax, sprintf('(c) s per write (dark = early), fit (black); P(s > %g), CI, fit (red)', c.thr));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
nT = 0;
for i = 1:height(U)
    t = A.rt{i};
    vi = find(abs(Vl - U.V_t(i)) < 1e-9, 1);
    if isempty(t) || ~isfinite(U.r1(i)) || isempty(vi); continue; end
    q = t(:, 1) > 0;
    plot(ax, t(q, 1), t(q, 2) - U.r1(i), '-', 'Color', vc(vi, :));
    nT = nT + 1;
end
for i = 1:height(R)
    t = A.vt{i};
    if isempty(t) || ~isfinite(R.R_v(i)); continue; end
    q = t(:, 1) > 0;
    plot(ax, t(q, 1), t(q, 2) - R.R_v(i), ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.1);
    nT = nT + 1;
end
if nT == 0; text(ax, 0.5, 0.5, 'no read-hold traces', 'Units', 'normalized', 'HorizontalAlignment', 'center'); end
set(ax, 'XScale', 'log');
xlabel(ax, 'time in the read hold (s)');
ylabel(ax, 'R - read right after the SET / R-verify (\Omega)');
title(ax, '(d) relaxation after the test SET (colour = V_t), after the R-verify (dotted)');
grid(ax, 'on');
ec = parula(max(ne, 2));
ax = nexttile(tl);
hold(ax, 'on');
yv = [c.R.lo; rf];
if height(St) > 0
    us = unique(St.u).';
    for u = us
        k = find(St.u == u);
        [~, o] = sort(St.k(k));
        k = k(o);
        ci = ec(min(max(round(St.e(k(1))), 1), ne), :);
        x = abs(St.V(k));
        plot(ax, [Va(1) - 0.025; x], [St.R_prev(k(1)); St.R_post(k)], '-', 'Color', ci);
        plot(ax, Va(1) - 0.025, St.R_prev(k(1)), 'o', 'Color', ci, 'MarkerSize', 5);
        plot(ax, x, St.R_post(k), 'o', 'Color', ci, 'MarkerFaceColor', ci, 'MarkerSize', 5);
        hb = St.n_hits(k) > 0;
        plot(ax, x(~hb) + 0.006, St.Rb_med(k(~hb)), 'x', 'Color', ci, 'MarkerSize', 7);
        plot(ax, x(hb) + 0.006, St.Rb_med(k(hb)), '+', 'Color', ci, 'MarkerSize', 9, 'LineWidth', 1.2);
        yv = [yv; St.R_prev(k(1)); St.R_post(k); St.Rb_med(k)]; %#ok<AGROW>
    end
else
    text(ax, 0.5, 0.5, 'no ladder steps', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end
nIb = 0;
if height(R) > 0; nIb = nnz(R.outcome == "inband"); end
text(ax, 0.02, 0.96, sprintf('in band without steps: %d', nIb), 'Units', 'normalized', 'VerticalAlignment', 'top');
yline(ax, c.R.lo, '--', 'R.lo', 'Color', red);
yline(ax, rf, ':', 'Rref', 'Color', gry);
local_ylog(ax, yv);
xlim(ax, [Va(1) - 0.05, max(Va) + 0.03]);
xlabel(ax, '|ladder bias| (V); open circle = read before the ladder');
ylabel(ax, 'read, R at bias (\Omega)');
title(ax, '(e) RESET ladder: read after step (dot), R at bias (x; + = hit), colour = episode');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
if height(R) > 0
    yyaxis(ax, 'left');
    q = R.outcome == "ready" & R.n_steps > 0;
    if any(q)
        hh(end + 1) = plot(ax, R.e(q), abs(R.V_R(q)), 'o', 'Color', blu, 'MarkerFaceColor', blu, 'MarkerSize', 6, ...
                           'LineStyle', 'none');
        hn{end + 1} = '|V_R| ready';
    end
    q = R.outcome == "overshoot";
    if any(q)
        hh(end + 1) = plot(ax, R.e(q), abs(R.V_R(q)), '^', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 6, ...
                           'LineStyle', 'none');
        hn{end + 1} = '|V_R| overshoot';
    end
    q = R.outcome == "not_ready";
    if any(q)
        hh(end + 1) = plot(ax, R.e(q), repmat(max(Va) + 0.04, nnz(q), 1), 'v', 'Color', red, 'MarkerSize', 7, ...
                           'LineStyle', 'none');
        hn{end + 1} = 'not_ready (above the top)';
    end
    q = R.outcome == "inband";
    if any(q)
        hh(end + 1) = plot(ax, R.e(q), repmat(Va(1) - 0.04, nnz(q), 1), 's', 'Color', gry, 'MarkerSize', 6, ...
                           'LineStyle', 'none');
        hn{end + 1} = 'in band (no steps)';
    end
    ylim(ax, [Va(1) - 0.08, max(Va) + 0.08]);
    ylabel(ax, '|V_R| (V)');
    yyaxis(ax, 'right');
    hh(end + 1) = plot(ax, R.e, R.R0, 'd', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 5, 'LineStyle', 'none');
    hn{end + 1} = 'R0';
    yline(ax, rf, ':', 'Color', gry);
    ylabel(ax, 'R0 (\Omega)');
    local_ylog(ax, [R.R0; rf]);
else
    text(ax, 0.5, 0.5, 'no R-verify', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
xlim(ax, [0.5, ne + 0.5]);
xlabel(ax, 'episode');
title(ax, '(f) |V_R| per episode (left) and R0 (right, Rref dotted)');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
