function P = s14_pool(As, pDir)
%S14_POOL  Stage 14 (deep D write + one write cycle) pool over run tags.
%
%   P = S14_POOL(As, pDir) takes the S14_ANALYZE results As (cell, in run
%   order) and returns P with fields lines (P14 ...), png, label, LV (pooled
%   levels per test bias), fit (pooled no-state s curve), pb (pooled p-bit
%   fit) and sep (pooled level separation). Lines: P14 TAG (per tag), P14
%   RUNDIFF (no-state s curve per tag against one common curve, LR test; per
%   test bias one-way ANOVA of r1 and R_fin over the tags and the largest
%   difference of the tag means of R_fin in pooled within-tag SDs), P14 LEVEL
%   (pooled, per test bias), P14 SEP, P14 SFIT, P14 PBIT, P14 STATE (medians of
%   V_D, R_v, R_D and R0 per tag, one-way ANOVA over the tags), P14 LADDER
%   (pooled ladder steps per bias), P14 LABEL. With
%   pDir: stage14_pool.png, stage14_pool.txt and s14_pool_levels.csv. MATLAB
%   only.
if nargin < 2; pDir = ''; end
if isstruct(As); As = {As}; end
c = As{1}.cfg;
thr = double(c.thr);
Vl = double(c.test.V(:)).';
nV = numel(Vl);
L = {};
U = table();
D = table();
nT = numel(As);
rssS = 0;
okS = true;
for i = 1:nT
    A = As{i};
    F = A.fit;
    Di = A.D;
    Ui = A.U;
    st = Di.outcome ~= "not_run";
    rd = Di.outcome == "ready";
    rD = Di.R_D(isfinite(Di.R_D));
    cvD = NaN;
    if numel(rD) >= 2; cvD = 100 * std(rD) / mean(rD); end
    L{end + 1} = sprintf(['P14 TAG %s: R_cal %.4g Ohm; D ready %d/%d, R_D median %s Ohm (CV %s%%); %d writes; no-state ' ...
                          'V_h %s V, w %s V, SD %s; p-bit V50 %s V, width %s V; separable levels r1 %d / R_fin %d / s %d; ' ...
                          'MI R_fin %s bits; label %s'], A.tag, A.R_cal, nnz(rd), nnz(st), local_g(local_med(rD), 4), ...
                         local_g(cvD, 3), height(Ui), local_g(F.a0, 4), local_g(F.w0, 3), local_g(F.sd0, 3), ...
                         local_g(A.pb.V50, 4), local_g(A.pb.wp, 3), A.sep.r1_ns, A.sep.fin_ns, A.sep.s_ns, ...
                         local_g(A.sep.fin_mi, 3), A.label); %#ok<AGROW>
    if isfinite(F.sd0) && F.n >= 5
        rssS = rssS + F.sd0 ^ 2 * max(F.n - 2, 1);
    else
        okS = false;
    end
    Ui.ti = i * ones(height(Ui), 1);
    Di.ti = i * ones(height(Di), 1);
    U = [U; Ui]; %#ok<AGROW>
    D = [D; Di]; %#ok<AGROW>
end
k = isfinite(U.s) & isfinite(U.V_t);
n = nnz(k);
fit = struct('n', n, 'a0', NaN, 'w0', NaN, 'sd0', NaN, 'p_diff', NaN);
if n >= 5 && numel(unique(U.V_t(k))) >= 2
    [t0, rss0] = local_lsq(U.V_t(k), U.s(k));
    fit.a0 = t0(1);
    fit.w0 = t0(2);
    fit.sd0 = sqrt(rss0 / max(n - 2, 1));
    if nT >= 2 && okS
        LR = max(n * log(rss0 / max(rssS, 1e-300)), 0);
        fit.p_diff = gammainc(LR / 2, (2 * (nT - 1)) / 2, 'upper');
    end
end
pA1 = NaN(1, nV);
pA2 = NaN(1, nV);
dS = NaN(1, nV);
for v = 1:nV
    kv = abs(U.V_t - Vl(v)) < 1e-9;
    pA1(v) = local_anova(U.r1(kv), U.ti(kv));
    pA2(v) = local_anova(U.R_fin(kv), U.ti(kv));
    dS(v) = local_shift(U.R_fin(kv), U.ti(kv));
end
a0s = cellfun(@(A) A.fit.a0, As);
L{end + 1} = sprintf(['P14 RUNDIFF no-state V_h per tag %s V (spread %s V); one common s curve vs one per tag: LR p %s; ' ...
                      'per test bias %s V ANOVA over the tags p(r1) %s, p(R_fin) %s; largest difference of the tag ' ...
                      'means of R_fin %s pooled within-tag SDs'], mat2str(round(a0s, 3)), ...
                     local_g(max(a0s) - min(a0s), 3), local_g(fit.p_diff, 2), mat2str(Vl), mat2str(round(pA1, 3)), ...
                     mat2str(round(pA2, 3)), mat2str(round(dS, 2)));
LV = local_levels(U, Vl);
for i = 1:nV
    L{end + 1} = sprintf(['P14 LEVEL %.3f V: n %d; r1 %s +- %s, R_fin %s +- %s Ohm; s %s +- %s; P(s > %g) %d/%d = %s ' ...
                          '(CI %s..%s)'], LV.V(i), LV.n(i), local_g(LV.r1_m(i), 4), local_g(LV.r1_sd(i), 3), ...
                         local_g(LV.fin_m(i), 4), local_g(LV.fin_sd(i), 3), local_g(LV.s_m(i), 3), ...
                         local_g(LV.s_sd(i), 2), thr, LV.k_sw(i), LV.n_sw(i), local_g(LV.p_sw(i), 2), ...
                         local_g(LV.p_lo(i), 2), local_g(LV.p_hi(i), 2)); %#ok<AGROW>
end
sp = local_seps(LV);
L{end + 1} = sprintf(['P14 SEP pooled adjacent d'' r1 %s, R_fin %s, s %s; separable levels r1 %d, R_fin %d, s %d of %d; ' ...
                      'mutual information r1 %s, R_fin %s, s %s bits (max %s)'], mat2str(round(sp.r1_dp, 2)), ...
                     mat2str(round(sp.fin_dp, 2)), mat2str(round(sp.s_dp, 2)), sp.r1_ns, sp.fin_ns, sp.s_ns, nV, ...
                     local_g(sp.r1_mi, 3), local_g(sp.fin_mi, 3), local_g(sp.s_mi, 3), local_g(sp.mi_max, 3));
L{end + 1} = sprintf('P14 SFIT pooled n %d: no-state V_h %s V, w %s V, residual SD %s', n, local_g(fit.a0, 4), ...
                     local_g(fit.w0, 3), local_g(fit.sd0, 3));
pb = local_pfit(U);
L{end + 1} = sprintf(['P14 PBIT pooled P(s > %g) %s at %s V; ML fit V50 %s V, width %s V (LR p %s); test biases with ' ...
                      '0.1 <= P <= 0.9: %d of %d'], thr, mat2str(round(LV.p_sw.', 2)), mat2str(Vl), ...
                     local_g(pb.V50, 4), local_g(pb.wp, 3), local_g(pb.p_lr, 2), pb.ns, nV);
st = D.outcome ~= "not_run";
rd = D.outcome == "ready";
rsD = rd & D.n_steps > 0;
pV = local_anova(D.V_D(rsD), D.ti(rsD));
pRv = local_anova(D.R_v, D.ti);
pRD = local_anova(D.R_D, D.ti);
pR0 = local_anova(U.R0, U.ti);
tx = cell(1, nT);
for i = 1:nT
    Di = As{i}.D;
    q = Di.outcome == "ready" & Di.n_steps > 0;
    tx{i} = sprintf('%s V_D %s V, R_v %s, R_D %s, R0 %s Ohm', As{i}.tag, local_g(local_med(Di.V_D(q)), 3), ...
                    local_g(local_med(Di.R_v), 4), local_g(local_med(Di.R_D), 4), local_g(local_med(As{i}.U.R0), 4));
end
L{end + 1} = sprintf(['P14 STATE medians per tag (V_D of ready D writes after steps): %s; ANOVA over the tags p(V_D) %s, ' ...
                      'p(R_v) %s, p(R_D) %s, p(R0) %s'], strjoin(tx, ' | '), local_g(pV, 2), local_g(pRv, 2), ...
                     local_g(pRD, 2), local_g(pR0, 2));
St = table();
for i = 1:nT
    St = [St; As{i}.St]; %#ok<AGROW>
end
L{end + 1} = ['P14 ' local_ladder(St, D)];
dOK = nnz(st) >= 2 && nnz(rd) / nnz(st) >= 0.6;
nsep = max(sp.r1_ns, sp.fin_ns);
rho = local_spear(U.V_t, U.s);
med = LV.s_med(isfinite(LV.s_med));
mono = isfinite(rho) && rho >= 0.6 && nnz(diff(med) < 0) <= 1;
pbit = mono && any(sp.s_dp < 2);
pfin = pA2(isfinite(pA2));
rep = nT >= 2 && isfinite(fit.p_diff) && fit.p_diff >= 0.05 && ~isempty(pfin) && min(pfin) >= 0.05 / nV;
parts = {};
if dOK; parts{end + 1} = 'D write works'; else; parts{end + 1} = 'D write fails'; end
if nsep >= 3
    parts{end + 1} = sprintf('multi-level write (%d separable levels)', nsep);
elseif nsep == 0
    parts{end + 1} = 'separable levels n/a (< 2 writes per bias)';
else
    parts{end + 1} = sprintf('%d separable level(s)', nsep);
end
if pbit; parts{end + 1} = 'programmable multi-valued p-bit'; elseif mono; parts{end + 1} = 'monotonic'; end
if nT >= 2
    if ~isfinite(fit.p_diff) || isempty(pfin)
        parts{end + 1} = 'reproducibility n/a';
    elseif rep
        parts{end + 1} = 'reproducible across tags';
    else
        parts{end + 1} = 'tag-dependent';
    end
    if ~isfinite(pRD) || ~isfinite(pR0)
        parts{end + 1} = 'D state n/a';
    elseif pRD >= 0.05 && pR0 >= 0.05
        parts{end + 1} = 'D state same across tags';
    else
        parts{end + 1} = 'D state tag-dependent';
    end
end
lab = strjoin(parts, ' + ');
L{end + 1} = sprintf(['P14 LABEL %s (loose: D ready >= 60%% over all tags; >= 3 separable levels in r1 or R_fin; ' ...
                      'p-bit if Spearman(V_t, s) >= 0.6 (here %s), <= 1 inversion of the median s and some adjacent ' ...
                      'd''(s) < 2; reproducible if RUNDIFF LR p >= 0.05 and every ANOVA p(R_fin) >= 0.05 / %d; D state ' ...
                      'same if the STATE ANOVA p(R_D) and p(R0) are >= 0.05); D ready %d/%d over %d tags'], lab, ...
                     local_g(rho, 2), nV, nnz(rd), nnz(st), nT);
P = struct('lines', {L}, 'png', '', 'fit', fit, 'pb', pb, 'sep', sp, 'LV', LV, 'label', lab);
if isempty(pDir); return; end
if ~exist(pDir, 'dir'); mkdir(pDir); end
writetable(LV, fullfile(pDir, 's14_pool_levels.csv'));
try
    P.png = local_plot(As, U, LV, fit, pb, fullfile(pDir, 'stage14_pool.png'), lab);
catch ex
    P.lines{end + 1} = ['P14 png failed: ' ex.message];
end
fid = fopen(fullfile(pDir, 'stage14_pool.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [th, rss] = local_lsq(V, y)
% Least squares of the no-state logistic s = 1 / (1 + exp(-(V_t - V_h) / w))
% with fminsearch from a few starts (the same starts as s14_analyze); th = [V_h w]
% (bounds in local_rss: w 0.005..0.5 V, V_h 0.5..2.0 V).
f = @(t) local_rss(t, V, y);
best = Inf;
tb = [NaN NaN];
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
for a0 = [min(V), median(V), max(V)]
    for lw0 = log([0.02 0.08])
        [t, r] = fminsearch(f, [a0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
rss = best;
th = [min(max(tb(1), 0.5), 2), exp(min(max(tb(2), log(0.005)), log(0.5)))];
end

function r = local_rss(t, V, y)
% Bounded: w 0.005..0.5 V, V_h 0.5..2.0 V.
lw = min(max(t(2), log(0.005)), log(0.5));
vh = min(max(t(1), 0.5), 2);
m = 1 ./ (1 + exp(-(V - vh) / exp(lw)));
r = sum((y - m) .^ 2);
end

function p = local_anova(y, g)
% One-way ANOVA of y over the groups g (finite values only): p of the F test
% (NaN with fewer than two groups or no within-group degrees of freedom; with
% zero within-group spread p = 1 when the group means agree, else 0).
k = isfinite(y) & isfinite(g);
y = y(k);
g = g(k);
p = NaN;
gl = unique(g);
ng = numel(gl);
n = numel(y);
if ng < 2 || n - ng < 1; return; end
m = mean(y);
ssb = 0;
ssw = 0;
for i = 1:ng
    yi = y(g == gl(i));
    ssb = ssb + numel(yi) * (mean(yi) - m) ^ 2;
    ssw = ssw + sum((yi - mean(yi)) .^ 2);
end
d1 = ng - 1;
d2 = n - ng;
if ssw <= 0
    p = double(ssb <= 0);
    return;
end
F = (ssb / d1) / (ssw / d2);
p = betainc(d2 / (d2 + d1 * F), d2 / 2, d1 / 2);
end

function d = local_shift(y, g)
% Largest absolute difference of the group means in pooled within-group SDs
% (NaN with fewer than two groups or no within-group degrees of freedom).
k = isfinite(y) & isfinite(g);
y = y(k);
g = g(k);
d = NaN;
gl = unique(g);
ng = numel(gl);
if ng < 2; return; end
mu = zeros(ng, 1);
ss = 0;
df = 0;
for i = 1:ng
    yi = y(g == gl(i));
    mu(i) = mean(yi);
    ss = ss + sum((yi - mu(i)) .^ 2);
    df = df + numel(yi) - 1;
end
if df < 1; return; end
d = (max(mu) - min(mu)) / max(sqrt(ss / df), 1e-9);
end

function LV = local_levels(U, Vl)
% One row per test bias: n, n_ok (D ok), mean / SD of r1, R_fin, s, s30,
% median s, median R_fin - r1, median relaxation slope, p-bit count k_sw / n_sw
% with the Wilson 95 % interval (as s14_analyze).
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
% number of separable levels (greedy, d' >= 2 to every kept level) and the Gaussian mutual
% information (bits), as s14_analyze.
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
% a Gaussian read (SD floor 5 % of the median SD, >= 1e-3), as s14_analyze.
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

function P = local_pfit(U)
% Maximum-likelihood logistic P(sw = 1) = 1 / (1 + exp(-(V_t - V50) / wp))
% (bounded: V50 0.5..2.0 V, wp 0.003..0.5 V) with the LR test against a constant
% P and ns = number of test biases with 0.1 <= observed P <= 0.9 (as s14_analyze).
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

function m = local_max(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = max(x); end
end

function s = local_ladder(St, D)
% LADDER line over all tags (as s14_analyze): per ladder bias the number of
% steps, the median read after the step, the median R at bias (end of the
% step), the steps with a compliance hit, the D writes that ended ready /
% overshoot on that step and Imax.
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
s = ['LADDER pooled per step bias (median read after the step, median R at bias at the end of the step, steps with ' ...
     'a compliance hit, D writes that ended ready / overshoot on it): ' strjoin(parts, ' | ')];
end

function s = local_g(v, d)
if isempty(v) || ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function png = local_plot(As, U, LV, fit, pb, png, lab)
% 2 x 2 figure: (a) R_fin per test bias by tag (mean +- SD), (b) s against the
% test bias by tag with the per-tag no-state fits and the pooled fit (dashed),
% (c) P(s > thr) per test bias by tag and pooled (95 % CI) with the pooled ML
% fit, (d) histograms of R_fin per test bias with the R0 histogram (grey).
c = As{1}.cfg;
thr = double(c.thr);
Vl = double(c.test.V(:)).';
nV = numel(Vl);
nT = numel(As);
tc = lines(max(nT, 1));
vc = turbo(nV + 1);
vc = vc(1:nV, :);
ox = 0.3 * ((1:nT) - (nT + 1) / 2) / max(nT, 1);
dv = 0.012 * ((1:nT) - (nT + 1) / 2);
vv = linspace(min(Vl) - 0.1, max(Vl) + 0.1, 200);
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 14 pool over %d tag(s): %s', nT, lab), 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    xa = zeros(0, 1);
    ya = zeros(0, 1);
    xm = NaN(1, nV);
    ym = NaN(1, nV);
    ys = zeros(1, nV);
    for i = 1:nV
        y = U.R_fin(U.ti == t & abs(U.V_t - Vl(i)) < 1e-9 & isfinite(U.R_fin));
        xa = [xa; i + ox(t) + zeros(numel(y), 1)]; %#ok<AGROW>
        ya = [ya; y]; %#ok<AGROW>
        if ~isempty(y); xm(i) = i + ox(t) + 0.04; ym(i) = mean(y); end
        if numel(y) >= 2; ys(i) = std(y); end
    end
    if isempty(ya); continue; end
    hh(end + 1) = plot(ax, xa, ya, 'o', 'Color', tc(t, :), 'MarkerSize', 4); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
    q = isfinite(ym);
    errorbar(ax, xm(q), ym(q), ys(q), 's', 'Color', tc(t, :), 'MarkerFaceColor', tc(t, :), 'MarkerSize', 5, ...
             'LineWidth', 1.2, 'LineStyle', 'none');
end
m0 = local_med(U.R0);
mD = local_med(U.R_D);
if isfinite(m0); yline(ax, m0, ':', 'median R0', 'Color', [0.45 0.45 0.45]); end
if isfinite(mD); yline(ax, mD, ':', 'median R_D', 'Color', [0.8 0.2 0.2]); end
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
set(ax, 'XTick', 1:nV, 'XTickLabel', cellstr(compose('%.3f', Vl)));
xlim(ax, [0.5, nV + 0.5]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 'R_{fin} (\Omega)');
title(ax, sprintf('(a) R_{fin} after %g s per test bias by tag (dot), mean \\pm SD (square)', c.rhold1_s));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    k = U.ti == t & isfinite(U.s) & isfinite(U.V_t);
    if ~any(k); continue; end
    hh(end + 1) = plot(ax, U.V_t(k) + dv(t), U.s(k), 'o', 'Color', tc(t, :), 'MarkerSize', 4); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
    F = As{t}.fit;
    if isfinite(F.a0); plot(ax, vv, 1 ./ (1 + exp(-(vv - F.a0) / F.w0)), '-', 'Color', tc(t, :), 'LineWidth', 1); end
end
if isfinite(fit.a0)
    hh(end + 1) = plot(ax, vv, 1 ./ (1 + exp(-(vv - fit.a0) / fit.w0)), 'k--', 'LineWidth', 1.5);
    hn{end + 1} = 'pooled fit';
end
yline(ax, thr, ':');
yl = ylim(ax);
ylim(ax, [min(yl(1), -0.2), max(yl(2), 1.2)]);
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's = (R0 - r1) / (R0 - R_{ref})');
title(ax, '(b) s per write by tag, per-tag no-state fits (solid), pooled fit (dashed)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    L1 = As{t}.LV;
    q = L1.n_sw > 0;
    if ~any(q); continue; end
    hh(end + 1) = plot(ax, L1.V(q) + dv(t), L1.p_sw(q), 'o-', 'Color', tc(t, :), 'MarkerSize', 5); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
end
q = LV.n_sw > 0;
if any(q)
    hh(end + 1) = errorbar(ax, LV.V(q), LV.p_sw(q), LV.p_sw(q) - LV.p_lo(q), LV.p_hi(q) - LV.p_sw(q), 'ks', ...
                           'MarkerFaceColor', 'k', 'MarkerSize', 6, 'LineStyle', 'none');
    hn{end + 1} = 'pooled (95% CI)';
end
if isfinite(pb.V50)
    hh(end + 1) = plot(ax, vv, 1 ./ (1 + exp(-(vv - pb.V50) / pb.wp)), 'k-', 'LineWidth', 1.2);
    hn{end + 1} = 'pooled ML fit';
end
ylim(ax, [-0.05 1.05]);
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, sprintf('P(s > %g)', thr));
title(ax, sprintf('(c) p-bit probability P(s > %g) by tag and pooled', thr));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
r0 = U.R0(isfinite(U.R0));
allv = [U.R_fin(isfinite(U.R_fin)); r0];
hh = gobjects(0);
hn = {};
if ~isempty(allv)
    lo = floor(min(allv));
    hi = ceil(max(allv));
    if hi <= lo; hi = lo + 1; end
    ed = linspace(lo, hi, max(min(40, ceil((hi - lo) / 0.5)), 5) + 1);
    if ~isempty(r0)
        hh(end + 1) = histogram(ax, r0, ed, 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
        hn{end + 1} = 'R0';
    end
    for i = 1:nV
        y = U.R_fin(abs(U.V_t - Vl(i)) < 1e-9 & isfinite(U.R_fin));
        if isempty(y); continue; end
        hh(end + 1) = histogram(ax, y, ed, 'FaceColor', vc(i, :), 'FaceAlpha', 0.4, 'EdgeColor', 'none'); %#ok<AGROW>
        hn{end + 1} = sprintf('R_fin at %.2f V', Vl(i)); %#ok<AGROW>
    end
end
if ~isempty(hh); legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none'); end
xlabel(ax, 'read (\Omega)');
ylabel(ax, 'count');
title(ax, '(d) R_{fin} histograms per test bias (all tags), R0 (grey)');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
