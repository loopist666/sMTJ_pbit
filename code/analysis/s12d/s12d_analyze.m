function A = s12d_analyze(Ms, oDir)
%S12D_ANALYZE  Stage 12 (D write + U probe sawtooth) analysis of one run tag.
%
%   A = S12D_ANALYZE(Ms, oDir) reads measurement_data.csv of every sub run in
%   Ms (cell of the runner metadata M, in run order: run_dir, roles, ep, un,
%   utype, uep, uk, uV, todo, cfg, ph_out, tag, R_cal) and returns A with
%   fields tag, R_cal, cfg, lines, summary, label, png, D (one row per D write
%   that started), U (one row per U cycle that started), St (one row per D
%   ladder step), fit (s curve fits) and fin (long read hold [t R]).
%   Per D write: R_rst and R0_D (reads after the fast RESET and after the read
%   hold), the ladder steps (bias, read after each, R at bias at the end of
%   the step, hits), the prepare outcome (ready / overshoot / not_ready /
%   not_run), V_D (last ladder bias, NaN without steps), R_v (last read of the
%   ladder; R0_D when ready without steps) and R_D (read after the read hold).
%   Per U cycle: episode e, cycle k, test bias V_t, R_std, R0, r1 (read after
%   the test hold), q = r1 / R0, s = (R0 - r1) / (R0 - R_std), R_fin, Imax,
%   hits. Lines: RUN, EPI, DWRITE, SAW, SCURVE, CMP11, LABEL. With oDir:
%   s12d_units.csv, s12d_steps.csv, s12d_dwrites.csv, s12d_summary.txt and
%   <tag>_stage12d.png. MATLAB only.
if nargin < 2; oDir = ''; end
if isstruct(Ms); Ms = {Ms}; end
M1 = Ms{1};
c = M1.cfg;
D = table();
U = table();
St = table();
fin = zeros(0, 2);
for j = 1:numel(Ms)
    M = Ms{j};
    T = readtable(fullfile(M.run_dir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    [H, tr] = local_holds(T);
    H = local_map(H, M);
    [Dj, Uj, Sj, fj] = local_rows(H, tr, M, j, c);
    D = [D; Dj]; %#ok<AGROW>
    U = [U; Uj]; %#ok<AGROW>
    St = [St; Sj]; %#ok<AGROW>
    if ~isempty(fj); fin = fj; end
end
if height(U) > 0; U = sortrows(U, 'u'); end
if height(D) > 0; D = sortrows(D, 'u'); end
rc = NaN;
if isfield(M1, 'R_cal') && ~isempty(M1.R_cal); rc = double(M1.R_cal); end
fit = local_sfit(U, double(c.test.V(:)).');
A = struct('tag', char(M1.tag), 'R_cal', rc, 'cfg', c, 'lines', {{}}, 'summary', {{}}, 'label', '', 'png', '', ...
           'D', D, 'U', U, 'St', St, 'fit', fit, 'fin', fin);
[A.lines, A.summary, A.label] = local_lines(A, numel(Ms));
if isempty(oDir); return; end
if ~exist(oDir, 'dir'); mkdir(oDir); end
writetable(U, fullfile(oDir, 's12d_units.csv'));
writetable(St, fullfile(oDir, 's12d_steps.csv'));
writetable(D, fullfile(oDir, 's12d_dwrites.csv'));
try
    A.png = local_plot(A, fullfile(oDir, sprintf('%s_stage12d.png', A.tag)));
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(oDir, 's12d_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s11_analyze); tr{k} =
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

function [D, U, St, fin] = local_rows(H, tr, M, j, c)
% One row per D write and per U cycle of the sub run that started, one row per
% D ladder step; fin: the trace of the long read hold (empty when it did not run).
ro = cellstr(M.roles);
unP = local_num(M.un);
todo = local_num(M.todo);
ut = char(M.utype);
uep = local_num(M.uep);
uk = local_num(M.uk);
uV = local_num(M.uV);
thr = double(c.thr);
lo = double(c.D.lo);
hi = double(c.D.hi);
uD = todo(ut(todo) == 'D');
uU = todo(ut(todo) == 'U');
nD = numel(uD);
nU = numel(uU);
dcols = {'u', 'e', 'R_rst', 'R0_D', 'n_steps', 'V_first', 'V_D', 'R_v', 'R_D', 'ret0', 'ret1', 'Rb_end', 'in_D', ...
         'Imax_mA', 'n_hits'};
X = struct();
for i = 1:numel(dcols); X.(dcols{i}) = NaN(nD, 1); end
oc = strings(nD, 1);
used = false(nD, 1);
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
        t = tr{k1};
        if ~isempty(t)
            m = min(3, size(t, 1));
            X.ret0(i) = median(t(1:m, 2));
            X.ret1(i) = median(t(end - m + 1:end, 2));
        end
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
ucols = {'u', 'e', 'k', 'V_t', 'R_std', 'R_rst', 'R0', 'r1', 'q', 's', 'win', 'sw', 'R_fin', 'Rb_test', ...
         'Imax_std_mA', 'Imax_mA', 'n_hits'};
Y = struct();
for i = 1:numel(ucols); Y.(ucols{i}) = NaN(nU, 1); end
used = false(nU, 1);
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
    Y.R_fin(i) = local_last(H, hu & H.role == "rhold1");
    Y.q(i) = Y.r1(i) / Y.R0(i);
    Y.win(i) = Y.R0(i) - Y.R_std(i);
    if isfinite(Y.win(i)) && Y.win(i) > max(1, 0.02 * Y.R0(i))
        Y.s(i) = (Y.R0(i) - Y.r1(i)) / Y.win(i);
    end
    if isfinite(Y.q(i)); Y.sw(i) = double(Y.q(i) <= thr); end
    Y.Imax_mA(i) = max(H.Imax_mA(hu));
    Y.n_hits(i) = sum(H.n_hits(hu));
end
U = struct2table(Y);
U.tag = repmat(string(M.tag), nU, 1);
U.sub = j * ones(nU, 1);
U = U(used, :);
fin = zeros(0, 2);
kf = find(H.role == "final", 1, 'last');
if ~isempty(kf); fin = tr{kf}; end
end

function F = local_sfit(U, Vlist)
% Least-squares logistic s = 1 / (1 + exp(-(V_t - V_h) / w)) over the U cycles
% with V_h = a + b * (log R_std - mlog) (state model; mlog = mean log R_std) and
% with b = 0 (no-state model); LR test of b (chi2, 1 df, Gaussian residuals).
% grp: one row per k-group (numel(Vlist) cycles of an episode) [g a w n
% median R_std] of the no-state model; Vmed: [V median s n] per test bias.
F = struct('n', 0, 'a', NaN, 'b', NaN, 'w', NaN, 'mlog', NaN, 'sd', NaN, 'a0', NaN, 'w0', NaN, 'sd0', NaN, ...
           'p_b', NaN, 'dV10', NaN, 'grp', zeros(0, 5), 'Vmed', zeros(0, 3), 'Rlo', NaN, 'Rhi', NaN, ...
           'edge', false, 'flat', false);
if height(U) == 0; return; end
for v = Vlist
    sv = U.s(abs(U.V_t - v) < 1e-9 & isfinite(U.s));
    F.Vmed = [F.Vmed; v, local_med(sv), numel(sv)];
end
k = isfinite(U.s) & isfinite(U.V_t) & isfinite(U.R_std) & U.R_std > 0;
V = U.V_t(k);
y = U.s(k);
x = log(U.R_std(k));
F.n = numel(y);
if F.n < 5 || numel(unique(V)) < 2; return; end
F.Rlo = exp(min(x));
F.Rhi = exp(max(x));
F.mlog = mean(x);
xc = x - F.mlog;
[t0, rss0] = local_lsq(V, y, xc, false);
F.a0 = t0(1);
F.w0 = t0(2);
F.sd0 = sqrt(rss0 / max(F.n - 2, 1));
% edge: the no-state midpoint lies outside the grid +- 0.1 V or the curve is flat (V_h is an extrapolation)
F.edge = F.a0 < min(Vlist) - 0.1 || F.a0 > max(Vlist) + 0.1 || F.w0 >= 0.45;
if var(xc) > 0
    [t1, rss1] = local_lsq(V, y, xc, true);
    F.a = t1(1);
    F.w = t1(2);
    F.b = t1(3);
    F.sd = sqrt(rss1 / max(F.n - 3, 1));
    LR = max(F.n * log(rss0 / max(rss1, 1e-300)), 0);
    F.p_b = erfc(sqrt(LR / 2));
    F.dV10 = F.b * log(1.1);
    F.flat = F.w >= 0.45;
end
nV = numel(Vlist);
g = ceil(U.k / nV);
for gg = unique(g(isfinite(g))).'
    kk = k & g == gg;
    if nnz(kk) >= 5 && numel(unique(U.V_t(kk))) >= 2
        tg = local_lsq(U.V_t(kk), U.s(kk), zeros(nnz(kk), 1), false);
        F.grp = [F.grp; gg, tg(1), tg(2), nnz(kk), median(U.R_std(kk))];
    end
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

function [L, S, lab] = local_lines(A, nSub)
% Text lines (A12D), the summary and the loose label.
D = A.D;
U = A.U;
St = A.St;
c = A.cfg;
F = A.fit;
Vl = double(c.test.V(:)).';
L = {};
nD = height(D);
nU = height(U);
st = D.outcome ~= "not_run";
nRd = nnz(D.outcome == "ready");
nR0 = nnz(D.outcome == "ready" & D.n_steps == 0);
L{end + 1} = sprintf(['RUN %s: %d sub runs; %d D writes started (ready %d [already in band %d], overshoot %d, ' ...
                      'not_ready %d, not_run %d); %d U cycles started | R_cal %.4g Ohm | Imax %.1f mA (D ladders ' ...
                      '%.1f, U %.1f), compliance hits %d'], A.tag, nSub, nD, nRd, nR0, nnz(D.outcome == "overshoot"), ...
                     nnz(D.outcome == "not_ready"), nnz(~st), nU, A.R_cal, local_max([D.Imax_mA; U.Imax_mA]), ...
                     local_max(D.Imax_mA), local_max(U.Imax_mA), sum([D.n_hits; U.n_hits], 'omitnan'));
epl = unique([D.e; U.e]).';
epl = epl(isfinite(epl));
for e = epl
    d = find(D.e == e, 1);
    dt = 'none';
    if ~isempty(d)
        dt = sprintf('%s (steps %d, V_D %s V): R0_D %s -> R_v %s -> R_D %s Ohm', D.outcome(d), D.n_steps(d), ...
                     local_g(D.V_D(d), 3), local_g(D.R0_D(d), 4), local_g(D.R_v(d), 4), local_g(D.R_D(d), 4));
    end
    k = find(U.e == e);
    [~, o] = sort(U.k(k));
    k = k(o);
    ut = 'no U cycles';
    if ~isempty(k)
        sv = NaN(1, numel(Vl));
        for i = 1:numel(Vl)
            sv(i) = local_med(U.s(k(abs(U.V_t(k) - Vl(i)) < 1e-9)));
        end
        ut = sprintf('U %d cycles: R_std %s -> %s, R0 %s -> %s Ohm; median s at %s V: %s', numel(k), ...
                     local_g(U.R_std(k(1)), 4), local_g(U.R_std(k(end)), 4), local_g(U.R0(k(1)), 4), ...
                     local_g(U.R0(k(end)), 4), mat2str(Vl), mat2str(round(sv, 2)));
    end
    L{end + 1} = sprintf('EPI %d: D %s | %s', e, dt, ut); %#ok<AGROW>
end
[cl, ch] = local_wilson(nRd, nnz(st));
r = D.outcome == "ready";
rs = r & D.n_steps > 0;
nStep = 0;
rbe = NaN;
imx = NaN;
hts = 0;
if height(St) > 0
    nStep = height(St);
    rbe = local_med(St.R_bias_end);
    imx = local_max(St.Imax_mA);
    hts = sum(St.n_hits, 'omitnan');
end
L{end + 1} = sprintf(['DWRITE ready %d/%d (%.0f%%, CI %.0f..%.0f%%), already in band %d; V_D (ready after steps) ' ...
                      'median %s [%s..%s] V; R0_D median %s [%s..%s], R_v median %s [%s..%s], R_D median %s [%s..%s] ' ...
                      'Ohm; R_D - R_v median %s Ohm; %d ladder steps: R at bias at the end of the step median %s Ohm, ' ...
                      'Imax %s mA, compliance hits %d'], nRd, nnz(st), 100 * nRd / max(nnz(st), 1), 100 * cl, ...
                     100 * ch, nR0, local_g(local_med(D.V_D(rs)), 3), local_g(local_min(D.V_D(rs)), 3), ...
                     local_g(local_max(D.V_D(rs)), 3), local_g(local_med(D.R0_D), 4), local_g(local_min(D.R0_D), 4), ...
                     local_g(local_max(D.R0_D), 4), local_g(local_med(D.R_v), 4), local_g(local_min(D.R_v), 4), ...
                     local_g(local_max(D.R_v), 4), local_g(local_med(D.R_D), 4), local_g(local_min(D.R_D), 4), ...
                     local_g(local_max(D.R_D), 4), local_g(local_med(D.R_D - D.R_v), 3), nStep, local_g(rbe, 3), ...
                     local_g(imx, 3), hts);
k1 = U.k == 1 & isfinite(U.R_std);
r1 = U.R_std(k1);
cv = NaN;
if numel(r1) >= 2; cv = 100 * std(r1) / mean(r1); end
[bS, pS] = local_wtrend(log(U.R_std), U.k, U.e);
[b0, p0] = local_wtrend(log(U.R0), U.k, U.e);
dd = [];
for e = epl(2:end)
    a = find(U.e == e - 1 & isfinite(U.R_std));
    b = find(U.e == e & isfinite(U.R_std));
    if isempty(a) || isempty(b); continue; end
    [~, ia] = max(U.k(a));
    [~, ib] = min(U.k(b));
    dd(end + 1) = 100 * (U.R_std(b(ib)) / U.R_std(a(ia)) - 1); %#ok<AGROW>
end
L{end + 1} = sprintf(['SAW R_std at k = 1 per episode %s Ohm (median %s, CV %s%%); within-episode slope R_std %s%% ' ...
                      'per cycle (p %s), R0 %s%% per cycle (p %s); R_std change over a D write (first U of episode e ' ...
                      'vs last U of e - 1) median %s%% (n %d)'], mat2str(round(r1.', 2)), local_g(local_med(r1), 4), ...
                     local_g(cv, 3), local_g(100 * bS, 3), local_g(pS, 2), local_g(100 * b0, 3), local_g(p0, 2), ...
                     local_g(local_med(dd), 3), numel(dd));
gtx = 'none';
if ~isempty(F.grp)
    gtx = sprintf('%s V (median R_std %s Ohm, k-groups %s)', mat2str(round(F.grp(:, 2).', 3)), ...
                  mat2str(round(F.grp(:, 5).', 1)), mat2str(F.grp(:, 1).'));
end
vtx = 'none';
if ~isempty(F.Vmed)
    vtx = sprintf('%s at %s V (n %s)', mat2str(round(F.Vmed(:, 2).', 2)), mat2str(F.Vmed(:, 1).'), ...
                  mat2str(F.Vmed(:, 3).'));
end
L{end + 1} = sprintf(['SCURVE n %d: state model V_h %s V at R_std %s Ohm (geometric mean), w %s V, V_h shift per +10%% ' ...
                      'R_std %s V (LR p %s), residual SD %s; no-state model V_h %s V, w %s V, SD %s; no-state V_h per ' ...
                      'k-group %s; median s %s; at edge %d (1: no-state V_h outside the grid +- 0.1 V or w >= 0.45 V)'], ...
                     F.n, local_g(F.a, 4), local_g(exp(F.mlog), 4), local_g(F.w, 3), ...
                     local_g(F.dV10, 3), local_g(F.p_b, 2), local_g(F.sd, 3), local_g(F.a0, 4), local_g(F.w0, 3), ...
                     local_g(F.sd0, 3), gtx, vtx, F.edge);
v42 = F.a + F.b * (log(42) - F.mlog);
v78 = F.a + F.b * (log(78) - F.mlog);
L{end + 1} = sprintf(['CMP11 stage 11 s midpoints (bounded logistic, t_s11fit): 1.07 V at R_std about 42 Ohm (11a ' ...
                      'cycles 1-30), 1.21..1.23 V at R_std 75..81 Ohm (11a2); this run (state model): V_h %s V at ' ...
                      '42 Ohm, %s V at 78 Ohm (R_std here %s..%s Ohm)'], local_g(v42, 4), local_g(v78, 4), ...
                     local_g(F.Rlo, 4), local_g(F.Rhi, 4));
dOK = nnz(st) >= 2 && nRd / nnz(st) >= 0.6;
rep = numel(r1) >= 3 && cv <= 10;
saw = dOK && bS > 0 && pS < 0.05;
fol = isfinite(F.p_b) && F.p_b < 0.05 && ~F.flat;
if dOK && rep && saw && fol
    lab = 'programmable curve (D write resets the state, sawtooth, curve follows the state)';
else
    parts = {};
    if dOK; parts{end + 1} = 'D write works'; else; parts{end + 1} = sprintf('D write fails at <= %.2f V', max(c.D.V)); end
    if rep; parts{end + 1} = 'post-D state reproducible'; end
    if saw; parts{end + 1} = 'sawtooth'; end
    if fol; parts{end + 1} = 'curve follows state'; end
    lab = strjoin(parts, ' + ');
end
L{end + 1} = sprintf(['LABEL %s (loose: D write works if >= 60%% ready with >= 2 started; post-D state reproducible if ' ...
                      'CV of R_std(k = 1) <= 10%% with n >= 3; sawtooth if D works and the within-episode R_std slope ' ...
                      '> 0 with p < 0.05; curve follows state if LR p < 0.05)'], lab);
S = {L{1}, sprintf('D ready %d/%d, V_D median %s V, R_v median %s Ohm', nRd, nnz(st), ...
                   local_g(local_med(D.V_D(rs)), 3), local_g(local_med(D.R_v), 4)), ...
     sprintf('R_std(k=1) median %s Ohm CV %s%%, slope %s%%/cycle (p %s)', local_g(local_med(r1), 4), local_g(cv, 3), ...
             local_g(100 * bS, 3), local_g(pS, 2)), ...
     sprintf('V_h %s V, shift per +10%% R_std %s V (p %s)', local_g(F.a, 4), local_g(F.dV10, 3), local_g(F.p_b, 2)), ...
     L{end}};
end

function [b, p] = local_wtrend(y, x, g)
% Within-group least-squares slope of y on x (both centred per group g) and a
% two-sided permutation p of the centred y (2000, fixed seed).
y = y(:); x = x(:); g = g(:);
k = isfinite(y) & isfinite(x) & isfinite(g);
y = y(k); x = x(k); g = g(k);
for gg = unique(g).'
    s = g == gg;
    y(s) = y(s) - mean(y(s));
    x(s) = x(s) - mean(x(s));
end
[b, p] = local_trend(y, x);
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
if n <= 0; return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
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
% 2 x 2 figure: sawtooth of the reads per unit, D ladders, s curve per k-group,
% R_std / R0 per cycle and episode.
D = A.D;
U = A.U;
c = A.cfg;
F = A.fit;
epl = unique([D.e; U.e]).';
epl = epl(isfinite(epl));
col = lines(max(numel(epl), 1));
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 12 D write + U probe sawtooth, run %s: %s', A.tag, A.label), 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:height(D)
    xline(ax, D.u(i), ':', 'Color', [0.8 0.2 0.2]);
end
plot(ax, U.u, U.R0, 'x', 'Color', [0.55 0.55 0.55]);
plot(ax, U.u, U.R_fin, 's', 'Color', [0.3 0.6 0.9], 'MarkerSize', 4);
plot(ax, U.u, U.R_std, 'o', 'Color', [0.1 0.1 0.1], 'MarkerFaceColor', [0.1 0.1 0.1], 'MarkerSize', 4);
plot(ax, D.u, D.R0_D, 'd', 'Color', [0.8 0.2 0.2], 'MarkerSize', 7);
plot(ax, D.u, D.R_v, 'd', 'Color', [0.8 0.2 0.2], 'MarkerFaceColor', [0.8 0.2 0.2], 'MarkerSize', 7);
yline(ax, c.D.hi, '--', 'Color', [0.8 0.2 0.2]);
xlabel(ax, 'unit index (D dotted)');
ylabel(ax, 'read (\Omega)');
title(ax, '(a) R_{std} (dot), R0 (x), R_{fin} (square); D: R0_D (open), R_v (filled); D.hi dashed');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
v0 = min(c.D.V) - 0.05;
for i = 1:height(D)
    s = table();
    if height(A.St) > 0; s = A.St(A.St.u == D.u(i), :); end
    ce = col(max(1, find(epl == D.e(i), 1)), :);
    if height(s) == 0
        plot(ax, v0, D.R0_D(i), 'o', 'Color', ce);
        continue;
    end
    plot(ax, [v0; s.V], [D.R0_D(i); s.R_post], '.-', 'Color', ce, 'MarkerSize', 12);
    if D.outcome(i) == "overshoot"; plot(ax, s.V(end), s.R_post(end), 'kx', 'MarkerSize', 9); end
end
yline(ax, c.D.hi, '--', 'Color', [0.4 0.4 0.4]);
yline(ax, c.D.lo, '--', 'Color', [0.4 0.4 0.4]);
xlim(ax, [v0 - 0.03, max(c.D.V) + 0.03]);
xlabel(ax, sprintf('ladder bias (V); %.2f = read before the ladder (R0_D)', v0));
ylabel(ax, 'read after the step (\Omega)');
title(ax, '(b) D ladders per episode (x: overshoot); band [D.lo, D.hi] dashed');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
nV = numel(c.test.V);
g = ceil(U.k / nV);
gl = unique(g(isfinite(g))).';
gc = parula(max(numel(gl), 1) + 1);
vv = linspace(min(c.test.V) - 0.1, max(c.test.V) + 0.1, 200);
for i = 1:numel(gl)
    k = g == gl(i);
    plot(ax, U.V_t(k) + 0.006 * (i - (numel(gl) + 1) / 2), U.s(k), 'o', 'Color', gc(i, :), ...
         'MarkerFaceColor', gc(i, :), 'MarkerSize', 5);
    r = find(F.grp(:, 1) == gl(i), 1);
    if ~isempty(r)
        plot(ax, vv, 1 ./ (1 + exp(-(vv - F.grp(r, 2)) / F.grp(r, 3))), '-', 'Color', gc(i, :));
    end
end
xline(ax, 1.07, ':', '11a');
xline(ax, 1.22, ':', '11a2');
ylim(ax, [-0.2 1.2]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's = (R0 - r1) / (R0 - R_{std})');
title(ax, sprintf('(c) SET fraction per k-group (%d cycles each, dark = early) with fits', nV));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(epl)
    k = find(U.e == epl(i));
    [~, o] = sort(U.k(k));
    k = k(o);
    plot(ax, U.k(k), U.R_std(k), 'o-', 'Color', col(i, :), 'MarkerFaceColor', col(i, :), 'MarkerSize', 4);
    plot(ax, U.k(k), U.R0(k), 'x--', 'Color', col(i, :));
end
xlabel(ax, 'U cycle k after the D write');
ylabel(ax, 'read (\Omega)');
title(ax, '(d) R_{std} (solid) and R0 (dashed) per episode (colour)');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
