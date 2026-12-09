function s8_fit_test()
%S8_FIT_TEST  Synthetic checks of S8_FIT (no instrument): recovery of V50 / w
%   from interval-censored logistic thresholds on the stage 8 ramp, and the
%   edge labels.
Vlist = [0.90:0.02:1.20, 1.25, 1.30];
rs = RandStream('mt19937ar', 'Seed', 5);
cases = [1.10 0.03 36; 1.05 0.015 36; 1.15 0.05 18; 1.22 0.04 36];
for c = 1:size(cases, 1)
    V50 = cases(c, 1);
    w = cases(c, 2);
    n = cases(c, 3);
    u = rand(rs, n, 1);
    thr = V50 + w * log(u ./ (1 - u));
    [Vsw, Vlast] = local_steps(thr, Vlist);
    F = s8_fit(Vsw, Vlast, Vlist, 200, 7);
    fprintf(['CASE %d true V50 %.3f w %.3f n %d: n_sw %d cens %d first %d | fit V50 %.4f +- %.4f [%.3f %.3f], ' ...
             'w %.4f +- %.4f [%.3f %.3f], label %s | q25/50/75 %.2f/%.2f/%.2f w_iqr %.4f | hazard V50 %.4f w %.4f\n'], ...
            c, V50, w, n, F.n_sw, F.n_cens, F.n_first, F.V50, F.V50_se, F.V50_ci(1), F.V50_ci(2), F.w, F.w_se, ...
            F.w_ci(1), F.w_ci(2), F.label, F.q25, F.q50, F.q75, F.w_iqr, F.hV50, F.hw);
end
F = s8_fit(repmat(0.90, 10, 1), repmat(0.90, 10, 1), Vlist);
fprintf('EDGE all at first step: label %s (expect edge_low), V50 %.3f\n', F.label, F.V50);
F = s8_fit(NaN(10, 1), repmat(1.30, 10, 1), Vlist);
fprintf('EDGE none switched: label %s (expect edge_high)\n', F.label);
F = s8_fit(repmat(1.10, 10, 1), repmat(1.10, 10, 1), Vlist);
fprintf('EDGE all at 1.10 V: label %s (expect steep), V50 %.4f, w %.4f, CI V50 [%.3f %.3f]\n', F.label, F.V50, ...
        F.w, F.V50_ci(1), F.V50_ci(2));
F = s8_fit([1.10; 1.12; NaN(8, 1)], [1.10; 1.12; repmat(1.30, 8, 1)], Vlist);
fprintf('EDGE 2 of 10 switched: label %s (expect edge_high)\n', F.label);
F = s8_fit([1.10; 1.12; NaN], [1.10; 1.12; 1.30], Vlist);
fprintf('EDGE 2 of 3 switched: label %s (expect too_few)\n', F.label);
F = s8_fit([1.10; 1.12; 1.14; NaN; NaN], [1.10; 1.12; 1.14; 1.04; 1.30], Vlist);
fprintf('PARTIAL cycle censored at 1.04 V: n %d, n_sw %d, label %s, at risk at 1.06 V %d (expect 4)\n', F.n, ...
        F.n_sw, F.label, F.haz.n_risk(abs(F.haz.V - 1.06) < 1e-9));
end

function [Vsw, Vlast] = local_steps(thr, Vlist)
% The step at which each threshold is first reached; above the last step: NaN.
n = numel(thr);
Vsw = NaN(n, 1);
Vlast = repmat(Vlist(end), n, 1);
for i = 1:n
    k = find(Vlist >= thr(i), 1);
    if ~isempty(k)
        Vsw(i) = Vlist(k);
        Vlast(i) = Vlist(k);
    end
end
end
