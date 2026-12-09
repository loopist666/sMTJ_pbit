function fit = smtj_logit_fit(d, y, ridge)
%SMTJ_LOGIT_FIT  Logistic fit P(y = 1 | d) = 1 / (1 + exp(-(d - d0) / w)) by IRLS.
%
%   fit = SMTJ_LOGIT_FIT(d, y) fits the slope a = 1/w and the offset
%   b = -d0/w by Newton / iteratively reweighted least squares with step
%   halving and a small ridge on a (default ridge = 1e-3). The ridge keeps w
%   finite when the bits are (quasi-)separated by d, which is what a quiet,
%   deterministic branch gives; fit.separable flags that case, and then w is
%   only an upper-bound-like regularized number, not a measured width.
%   fit = SMTJ_LOGIT_FIT(d, y, ridge) sets the ridge.
%
%   Inputs : d - offsets [mV] (any unit), y - bits (0/1 or logical); NaNs dropped.
%   Output : fit.ok, w, d0, a, b, se_w, se_d0 (from the inverse Hessian), n,
%            n_levels, separable, iter, loglik, p_mean.
%            ok is false with fewer than 4 points, fewer than 2 distinct d,
%            all-equal bits, or a fitted slope a <= 0.
%
%   See also RUN_SMTJ_TEST, SMTJ_ANALYZE.

if nargin < 3 || isempty(ridge); ridge = 1e-3; end
d = double(d(:));
y = double(y(:));
k = isfinite(d) & isfinite(y);
d = d(k);
y = double(y(k) > 0.5);
n = numel(d);
fit = struct('ok', false, 'w', NaN, 'd0', NaN, 'a', NaN, 'b', NaN, 'se_w', NaN, 'se_d0', NaN, ...
    'n', n, 'n_levels', numel(unique(d)), 'separable', false, 'iter', 0, 'loglik', NaN, ...
    'p_mean', mean(y));
if n < 4 || fit.n_levels < 2 || all(y == 1) || all(y == 0)
    return;
end
fit.separable = max(d(y == 0)) <= min(d(y == 1));

X = [ones(n, 1), d];
L = diag([0, ridge]);
beta = [log((sum(y) + 0.5) / (n - sum(y) + 0.5)); 0];
f0 = local_obj(X, y, beta, L);
H = eye(2);
for it = 1:200
    eta = X * beta;
    p = 1 ./ (1 + exp(-eta));
    W = max(p .* (1 - p), 1e-12);
    g = X' * (y - p) - L * beta;
    H = X' * (W .* X) + L;
    step = H \ g;
    t = 1;
    bn = beta + step;
    fn = local_obj(X, y, bn, L);
    while fn < f0 - 1e-12 && t > 1e-8
        t = t / 2;
        bn = beta + t * step;
        fn = local_obj(X, y, bn, L);
    end
    beta = bn;
    done = abs(fn - f0) < 1e-10 && max(abs(t * step)) < 1e-7;
    f0 = fn;
    fit.iter = it;
    if done; break; end
end
fit.loglik = f0 + 0.5 * beta' * L * beta;
a = beta(2);
b = beta(1);
fit.a = a;
fit.b = b;
if ~(a > 0) || ~all(isfinite(beta))
    return;
end
C = H \ eye(2);
fit.w = 1 / a;
fit.d0 = -b / a;
fit.se_w = sqrt(max(C(2, 2), 0)) / a^2;
gr = [-1 / a, b / a^2];
fit.se_d0 = sqrt(max(gr * C * gr', 0));
fit.ok = isfinite(fit.w) && isfinite(fit.d0);
end

% ------------------------------------------------------------------------
function f = local_obj(X, y, beta, L)
% Penalized log-likelihood (to be maximized).
eta = X * beta;
sp = max(eta, 0) + log1p(exp(-abs(eta)));     % log(1 + exp(eta)), stable
f = sum(y .* eta - sp) - 0.5 * beta' * L * beta;
end
