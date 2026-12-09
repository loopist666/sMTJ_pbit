function F = s11_fit(V, sw, Rs, nBoot, seed)
%S11_FIT  Logistic P curve of binary switch outcomes (stage 11 of the R4C5 campaign).
%   F = S11_FIT(V, sw, Rs, nBoot, seed) with, per cycle, V the test bias, sw
%   1 / 0 (NaN: dropped) and Rs a state covariate (R_std; [] or all NaN: no
%   state fit). Logistic P(V) = 1 / (1 + exp(-(V - V50) / w)), w = 2 mV +
%   exp(theta), maximum likelihood (fminsearch, three starts), bootstrap over
%   cycles (nBoot, default 200; seed, default 101) for the 95 % intervals.
%   Labels: too_few (< 4 cycles), none / all (no / every cycle switched),
%   steep (separated: every switched cycle at a higher bias than every other
%   one; V50 = middle of the gap, w unresolved), ok. V_half: linear
%   interpolation of the per-bias P at 1/2 (first crossing; NaN when the
%   lowest bias already has P >= 1/2 or no bias reaches it). State (label ok,
%   >= 6 cycles with a finite Rs, >= 2 distinct values): V50 = a + b x with
%   x = log Rs - mean, b in V per e-fold of Rs, likelihood-ratio p for b = 0
%   (chi-square, 1 df). Base MATLAB only.
%   F fields: n, k, label, V50, w, V50_ci, w_ci, gap ([highest bias without,
%   lowest bias with a switch] when separated), V_half, b, b_p, n_state, nll,
%   boot (rows V50 / w).
if nargin < 3; Rs = []; end
if nargin < 4 || isempty(nBoot); nBoot = 200; end
if nargin < 5 || isempty(seed); seed = 101; end
V = V(:);
sw = sw(:);
if isempty(Rs); Rs = NaN(size(V)); end
Rs = Rs(:);
u = isfinite(V) & isfinite(sw);
V = V(u);
y = double(sw(u) > 0.5);
Rs = Rs(u);
F = struct('n', numel(y), 'k', sum(y), 'label', 'too_few', 'V50', NaN, 'w', NaN, 'V50_ci', [NaN NaN], ...
           'w_ci', [NaN NaN], 'gap', [NaN NaN], 'V_half', NaN, 'b', NaN, 'b_p', NaN, 'n_state', 0, 'nll', NaN, ...
           'boot', zeros(0, 2));
F.V_half = local_half(V, y);
if F.n < 4; return; end
if F.k == 0; F.label = 'none'; return; end
if F.k == F.n; F.label = 'all'; return; end
lo = max(V(y == 0));
hi = min(V(y == 1));
if lo < hi
    F.label = 'steep';
    F.gap = [lo hi];
    F.V50 = (lo + hi) / 2;
    return;
end
F.label = 'ok';
v0 = F.V_half;
if ~isfinite(v0); v0 = median(V); end
[th, F.nll] = local_ml(V, y, v0, [0.01 0.03 0.1]);
F.V50 = th(1);
F.w = th(2);
rs = RandStream('mt19937ar', 'Seed', seed);
B = NaN(nBoot, 2);
for b = 1:nBoot
    ix = randi(rs, F.n, F.n, 1);
    if all(y(ix) == 1) || all(y(ix) == 0); continue; end
    B(b, :) = local_ml(V(ix), y(ix), F.V50, F.w);
end
B = B(all(isfinite(B), 2), :);
F.boot = B;
if size(B, 1) >= 20
    F.V50_ci = local_pct(B(:, 1), [2.5 97.5]);
    F.w_ci = local_pct(B(:, 2), [2.5 97.5]);
end
g = isfinite(Rs) & Rs > 0;
if sum(g) >= 6 && numel(unique(round(Rs(g), 3))) >= 2
    x = log(Rs(g)) - mean(log(Rs(g)));
    [~, n0] = local_ml(V(g), y(g), F.V50, max(F.w, 0.003));
    f1 = @(t) local_nll_state(t, V(g), y(g), x);
    t = fminsearch(f1, [F.V50, 0, log(max(F.w - 0.002, 1e-3))], ...
                   optimset('Display', 'off', 'MaxFunEvals', 6000, 'MaxIter', 3000, 'TolX', 1e-7, 'TolFun', 1e-9));
    n1 = min(f1(t), n0);
    F.b = t(2);
    F.b_p = erfc(sqrt(max(n0 - n1, 0)));    % LR = 2 (n0 - n1), p = erfc(sqrt(LR / 2))
    F.n_state = sum(g);
end
end

% ------------------------------------------------------------------------
function [th, nll] = local_ml(V, y, v0, w0)
% Maximum-likelihood [V50, w] from the starts v0 x w0 (w0 a list of widths).
f = @(t) local_nll(t, V, y);
nll = Inf;
th = [NaN NaN];
for w = w0(:).'
    t = fminsearch(f, [v0, log(max(w - 0.002, 1e-3))], ...
                   optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 2000, 'TolX', 1e-7, 'TolFun', 1e-9));
    v = f(t);
    if v < nll
        nll = v;
        th = [t(1), 0.002 + exp(t(2))];
    end
end
end

function v = local_nll(t, V, y)
p = 1 ./ (1 + exp(-(V - t(1)) / (0.002 + exp(t(2)))));
p = min(max(p, 1e-12), 1 - 1e-12);
v = -sum(y .* log(p) + (1 - y) .* log(1 - p));
end

function v = local_nll_state(t, V, y, x)
p = 1 ./ (1 + exp(-(V - (t(1) + t(2) * x)) / (0.002 + exp(t(3)))));
p = min(max(p, 1e-12), 1 - 1e-12);
v = -sum(y .* log(p) + (1 - y) .* log(1 - p));
end

function vh = local_half(V, y)
% Bias at which the per-bias P first reaches 1/2 (linear interpolation).
vh = NaN;
Vl = unique(V);
if isempty(Vl); return; end
P = arrayfun(@(v) mean(y(V == v)), Vl);
j = find(P >= 0.5, 1);
if isempty(j) || j == 1; return; end
vh = Vl(j - 1) + (0.5 - P(j - 1)) / (P(j) - P(j - 1)) * (Vl(j) - Vl(j - 1));
end

function q = local_pct(x, p)
% Percentiles (linear interpolation of the sorted values; base MATLAB).
x = sort(x(isfinite(x)));
q = NaN(1, numel(p));
if isempty(x); return; end
for j = 1:numel(p)
    pos = 1 + (numel(x) - 1) * p(j) / 100;
    i0 = floor(pos);
    i1 = min(i0 + 1, numel(x));
    q(j) = x(i0) + (pos - i0) * (x(i1) - x(i0));
end
end
