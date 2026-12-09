function F = s8_fit(Vsw, Vlast, Vlist, nBoot, seed)
%S8_FIT  Switching-voltage distribution of a stepped ramp (interval censored).
%   F = S8_FIT(Vsw, Vlast, Vlist) with, per cycle, Vsw the bias of the step at
%   which the cycle switched (NaN: it did not switch) and Vlast the bias of its
%   last completed step; Vlist the ramp biases (increasing). A cycle that
%   switched at step k lies in (Vlist(k-1), Vlist(k)] (k = 1: below Vlist(1));
%   one that did not lies above Vlast. Cycles with neither are dropped.
%   Logistic CDF P(V) = 1 / (1 + exp(-(V - V50) / w)), maximum likelihood
%   (fminsearch, w >= 2 mV); bootstrap over cycles (nBoot, default 200; seed,
%   default 81) for the SE and the 95 % interval. Empirical quartiles: the
%   smallest step bias at which the fraction switched reaches 1/4, 1/2, 3/4
%   (NaN if never). Per-step hazard h_k = switched at step k / at risk at
%   step k, with a logistic fit of h(V) (a memoryless p-bit per 2 s step).
%   F fields: n, n_sw, n_cens, n_first, q25, q50, q75, w_iqr ((q75 - q25) /
%   (2 ln 3)), V50, w, V50_se, w_se, V50_ci, w_ci, label ('ok', 'too_few',
%   'edge_low', 'edge_high', 'steep'), haz (table V / n_risk / n_sw / h),
%   hV50, hw, boot (nBoot x 2: V50, w), lo, hi (interval per cycle).
if nargin < 4 || isempty(nBoot); nBoot = 200; end
if nargin < 5 || isempty(seed); seed = 81; end
Vsw = Vsw(:);
Vlast = Vlast(:);
Vlist = sort(Vlist(:));
use = isfinite(Vsw) | isfinite(Vlast);
Vsw = Vsw(use);
Vlast = Vlast(use);
n = numel(Vsw);
sw = isfinite(Vsw);
[lo, hi] = local_bounds(Vsw, Vlast, Vlist);
F = struct('n', n, 'n_sw', sum(sw), 'n_cens', sum(~sw), 'n_first', sum(sw & abs(Vsw - Vlist(1)) < 1e-9), ...
           'q25', NaN, 'q50', NaN, 'q75', NaN, 'w_iqr', NaN, 'V50', NaN, 'w', NaN, 'V50_se', NaN, ...
           'w_se', NaN, 'V50_ci', [NaN NaN], 'w_ci', [NaN NaN], 'label', 'too_few', 'haz', table(), ...
           'hV50', NaN, 'hw', NaN, 'boot', zeros(0, 2), 'lo', lo, 'hi', hi);
if n == 0; return; end
E = arrayfun(@(v) mean(sw & Vsw <= v + 1e-9), Vlist);
qs = [0.25 0.5 0.75];
qv = NaN(1, 3);
for j = 1:3
    k = find(E >= qs(j) - 1e-12, 1);
    if ~isempty(k); qv(j) = Vlist(k); end
end
F.q25 = qv(1);
F.q50 = qv(2);
F.q75 = qv(3);
F.w_iqr = (qv(3) - qv(1)) / (2 * log(3));
F.haz = local_hazard(Vsw, Vlast, Vlist, sw);
if F.n_sw == 0
    F.label = 'edge_high';
elseif E(1) >= 0.5
    F.label = 'edge_low';
elseif F.n_cens > n / 2
    F.label = 'edge_high';
elseif F.n_sw < 3
    F.label = 'too_few';
elseif isscalar(unique(round(Vsw(sw), 6)))
    F.label = 'steep';
else
    F.label = 'ok';
end
if any(strcmp(F.label, {'ok', 'steep'}))
    th = local_ml(lo, hi, median(Vsw(sw)), max(F.w_iqr, 0.01));
    F.V50 = th(1);
    F.w = th(2);
    rs = RandStream('mt19937ar', 'Seed', seed);
    B = NaN(nBoot, 2);
    for b = 1:nBoot
        ix = randi(rs, n, n, 1);
        if ~any(isfinite(hi(ix))); continue; end
        B(b, :) = local_ml(lo(ix), hi(ix), F.V50, F.w);
    end
    B = B(all(isfinite(B), 2), :);
    F.boot = B;
    if size(B, 1) >= 20
        F.V50_se = std(B(:, 1));
        F.w_se = std(B(:, 2));
        F.V50_ci = local_pct(B(:, 1), [2.5 97.5]);
        F.w_ci = local_pct(B(:, 2), [2.5 97.5]);
    end
end
hz = F.haz;
u = hz.n_risk > 0;
if sum(hz.n_sw(u)) >= 2 && sum(hz.n_risk(u) - hz.n_sw(u)) >= 2
    k0 = find(hz.h >= 0.5, 1);
    if isempty(k0); v0 = Vlist(end); else; v0 = hz.V(k0); end
    nll = @(t) local_nll_haz(t, hz.V(u), hz.n_risk(u), hz.n_sw(u));
    t = fminsearch(nll, [v0, log(0.02)], optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 2000));
    F.hV50 = t(1);
    F.hw = 0.002 + exp(t(2));
end
end

% ------------------------------------------------------------------------
function [lo, hi] = local_bounds(Vsw, Vlast, Vlist)
% Interval (lo, hi] of every cycle.
n = numel(Vsw);
lo = -Inf(n, 1);
hi = Inf(n, 1);
for i = 1:n
    if isfinite(Vsw(i))
        k = find(abs(Vlist - Vsw(i)) < 1e-6, 1);
        if isempty(k); k = find(Vlist <= Vsw(i) + 1e-9, 1, 'last'); end
        if isempty(k) || k == 1
            lo(i) = -Inf;
        else
            lo(i) = Vlist(k - 1);
        end
        hi(i) = Vsw(i);
    else
        lo(i) = Vlast(i);
        hi(i) = Inf;
    end
end
end

function th = local_ml(lo, hi, v0, w0)
% Maximum-likelihood V50 and w (w = 2 mV + exp(theta2)).
wmin = 0.002;
nll = @(t) local_nll(t, lo, hi, wmin);
t0 = [v0, log(max(w0 - wmin, 1e-3))];
t = fminsearch(nll, t0, optimset('Display', 'off', 'TolX', 1e-7, 'TolFun', 1e-9, 'MaxFunEvals', 4000, ...
                                 'MaxIter', 2000));
th = [t(1), wmin + exp(t(2))];
end

function v = local_nll(t, lo, hi, wmin)
w = wmin + exp(t(2));
p = local_cdf(hi, t(1), w) - local_cdf(lo, t(1), w);
v = -sum(log(max(p, 1e-12)));
end

function v = local_nll_haz(t, V, nR, nS)
p = local_cdf(V, t(1), 0.002 + exp(t(2)));
p = min(max(p, 1e-12), 1 - 1e-12);
v = -sum(nS .* log(p) + (nR - nS) .* log(1 - p));
end

function F = local_cdf(V, V50, w)
F = 1 ./ (1 + exp(-(V - V50) / w));
F(V == -Inf) = 0;
F(V == Inf) = 1;
end

function hz = local_hazard(Vsw, Vlast, Vlist, sw)
% At risk at step k: switched at or after step k, or not switched and reached it.
nK = numel(Vlist);
nR = zeros(nK, 1);
nS = zeros(nK, 1);
for k = 1:nK
    v = Vlist(k);
    nR(k) = sum((sw & Vsw >= v - 1e-9) | (~sw & Vlast >= v - 1e-9));
    nS(k) = sum(sw & abs(Vsw - v) < 1e-6);
end
h = nS ./ max(nR, 1);
h(nR == 0) = NaN;
hz = table(Vlist, nR, nS, h, 'VariableNames', {'V', 'n_risk', 'n_sw', 'h'});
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
