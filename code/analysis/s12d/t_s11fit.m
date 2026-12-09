function t_s11fit(logf)
% Check of the bounded s-curve logistic (same model as s12d_analyze) on the
% stage 11 real data: s = (R0 - r1) / (R0 - R_std) per cycle from the A11 CYC lines.
txt = fileread(logf);
tok = regexp(txt, ['A11 (11a2?) CYC +(\d+) blk \d V \+([0-9.]+): R_std ([0-9.]+), R_rstN [0-9.]+, ' ...
                   'R0 ([0-9.]+)[^\n]*?r1 ([0-9.]+), q'], 'tokens');
n = numel(tok);
run = strings(n, 1); cyc = zeros(n, 1); V = zeros(n, 1); Rs = V; R0 = V; r1 = V;
for i = 1:n
    t = tok{i};
    run(i) = string(t{1}); cyc(i) = str2double(t{2}); V(i) = str2double(t{3});
    Rs(i) = str2double(t{4}); R0(i) = str2double(t{5}); r1(i) = str2double(t{6});
end
s = (R0 - r1) ./ (R0 - Rs);
fprintf('T11 cycles %d (11a %d, 11a2 %d)\n', n, nnz(run == "11a"), nnz(run == "11a2"));
grp = {"11a", "11a2", "11a2 c1-20", "11a2 c21-50", "11a c1-30", "11a c31-50", "all"};
for g = 1:numel(grp)
    switch grp{g}
        case "11a2 c1-20"; k = run == "11a2" & cyc <= 20;
        case "11a2 c21-50"; k = run == "11a2" & cyc > 20;
        case "11a c1-30"; k = run == "11a" & cyc <= 30;
        case "11a c31-50"; k = run == "11a" & cyc > 30;
        case "all"; k = true(n, 1);
        otherwise; k = run == grp{g};
    end
    k = k & isfinite(s);
    x = log(Rs(k));
    xc = x - mean(x);
    [t0, r0] = local_lsq(V(k), s(k), xc, false);
    [t1, r1s] = local_lsq(V(k), s(k), xc, true);
    LR = max(nnz(k) * log(r0 / max(r1s, 1e-300)), 0);
    fprintf(['T11 %-12s n %2d R_std %.1f..%.1f (gm %.1f): no-state V_h %.3f w %.3f sd %.3f | state V_h %.3f ' ...
             'w %.3f dV10 %.3f V (LR p %.2g) sd %.3f\n'], grp{g}, nnz(k), min(Rs(k)), max(Rs(k)), exp(mean(x)), ...
            t0(1), t0(2), sqrt(r0 / max(nnz(k) - 2, 1)), t1(1), t1(2), t1(3) * log(1.1), erfc(sqrt(LR / 2)), ...
            sqrt(r1s / max(nnz(k) - 3, 1)));
end
uv = unique(V).';
for v = uv
    a = s(run == "11a" & V == v);
    b = s(run == "11a2" & V == v);
    fprintf('T11 V %.2f: 11a s %s | 11a2 s %s\n', v, mat2str(round(a.', 2)), mat2str(round(b.', 2)));
end
end

function [th, rss] = local_lsq(V, y, xc, useB)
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
lw = min(max(t(2), log(0.005)), log(0.5));
b = 0;
if useB; b = min(max(t(3), -3), 3); end
vh = min(max(t(1) + b * xc, 0.5), 2);
m = 1 ./ (1 + exp(-(V - vh) / exp(lw)));
r = sum((y - m) .^ 2);
end
