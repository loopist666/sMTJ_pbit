function F = pbit_sigmoid_fit(V, P, wts)
%PBIT_SIGMOID_FIT  Fit P = 1 / (1 + exp(-(V - V50) / w)) to p-bit data.
%
%   F = PBIT_SIGMOID_FIT(V, P) fits the logistic curve to the probabilities P
%   measured at biases V (vectors; pairs with a NaN are dropped).
%   F = PBIT_SIGMOID_FIT(V, P, wts) weights each point (e.g. by hold duration).
%   The width w is signed: w > 0 when P rises with V.
%
%   With no point below 0.5 the side is 'all_high', with none above 0.5 it is
%   'all_low' (no fit; the caller moves the bias instead). Otherwise weighted
%   least squares on [V50, log|w|] with FMINSEARCH (no toolbox needed); the
%   sign of w comes from corrcoef(V, P).
%
%   Fields of F: V50_V, w_V, ok (fit finite and V50 within half a bias range
%   of the data), side ('fit' | 'bad_fit' | 'all_high' | 'all_low' |
%   'too_few'), n (points used), rmse.
%
%   See also PBIT_LEVELS, RUN_PBIT_TEST, PBIT_REPORT.

    if nargin < 3 || isempty(wts); wts = ones(size(V)); end
    V = double(V(:));
    P = double(P(:));
    wts = double(wts(:));
    if numel(P) ~= numel(V) || numel(wts) ~= numel(V)
        error('pbit_sigmoid_fit:SizeMismatch', 'V, P and weights must have the same length.');
    end
    keep = isfinite(V) & isfinite(P) & isfinite(wts) & wts > 0;
    V = V(keep);
    P = P(keep);
    wts = wts(keep);

    F.V50_V = NaN;
    F.w_V = NaN;
    F.ok = false;
    F.side = 'too_few';
    F.n = numel(V);
    F.rmse = NaN;
    if F.n < 2 || numel(unique(V)) < 2; return; end
    if ~any(P < 0.5); F.side = 'all_high'; return; end
    if ~any(P > 0.5); F.side = 'all_low'; return; end

    cc = corrcoef(V, P);
    s = sign(cc(1, 2));
    if ~(s == 1 || s == -1); s = 1; end

    [Vu, ~, g] = unique(V);
    Pu = accumarray(g, P .* wts) ./ accumarray(g, wts);
    v0 = mean(V);
    for i = 1:numel(Vu) - 1
        a = Pu(i) - 0.5;
        b = Pu(i + 1) - 0.5;
        if a * b <= 0 && a ~= b
            v0 = Vu(i) + (Vu(i + 1) - Vu(i)) * a / (a - b);
            break;
        end
    end
    rg = Vu(end) - Vu(1);
    sc = max(rg, 1e-3);
    w0 = max(rg / 4, 1e-4);

    % V50 = v0 + sc (q1 - 1), |w| = sc exp(q2): both start near 1 in scale
    model = @(q, v) 1 ./ (1 + exp(-(v - (v0 + sc * (q(1) - 1))) ./ (s * max(sc * exp(q(2)), 1e-5))));
    cost = @(q) sum(wts .* (P - model(q, V)).^2);
    opts = optimset('TolX', 1e-9, 'TolFun', 1e-12, 'MaxFunEvals', 4000, ...
        'MaxIter', 4000, 'Display', 'off');
    q = fminsearch(cost, [1, log(w0 / sc)], opts);
    q = fminsearch(cost, q, opts);

    F.V50_V = v0 + sc * (q(1) - 1);
    F.w_V = s * max(sc * exp(q(2)), 1e-5);
    F.rmse = sqrt(cost(q) / sum(wts));
    F.ok = isfinite(F.V50_V) && isfinite(F.w_V) ...
        && F.V50_V >= Vu(1) - 0.5 * rg && F.V50_V <= Vu(end) + 0.5 * rg;
    if F.ok
        F.side = 'fit';
    else
        F.side = 'bad_fit';
    end
end
