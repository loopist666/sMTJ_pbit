function R = s7_map7d(csvPath)
%S7_MAP7D One-step maps of the Stage 7d pulse train (offline, reads s7_holds.csv only).
%   log R_post = a + b * (log R_pre - log 70) per block and per hold kind
%   (trainR = RESET hold, trainS = SET hold). Combines the two maps into the
%   cycle map and reports its fixed point and its per-cycle convergence factor.
%   Also checks block 5 against the block 1 maps (same biases).
T = readtable(csvPath, 'TextType', 'char');
roles = {'trainR', 'trainS'};
x0 = log(70);
fprintf('MAP7D file %s, %d holds\n', csvPath, height(T));
R = struct('V', cell(5, 2), 'a', [], 'b', [], 'sb', [], 's', [], 'n', [], 'x', [], 'y', []);
for blk = 1:5
    for r = 1:2
        m = strcmp(T.role, roles{r}) & T.blk == blk & isfinite(T.R_pre) & isfinite(T.R_post);
        x = log(T.R_pre(m)) - x0;
        y = log(T.R_post(m)) - x0;
        X = [ones(numel(x), 1), x];
        c = X \ y;
        e = y - X * c;
        s = sqrt(sum(e .^ 2) / max(numel(y) - 2, 1));
        C = s ^ 2 * ((X.' * X) \ eye(2));
        R(blk, r).V = median(T.bias_V(m));
        R(blk, r).a = c(1);
        R(blk, r).b = c(2);
        R(blk, r).sb = sqrt(C(2, 2));
        R(blk, r).s = s;
        R(blk, r).n = numel(y);
        R(blk, r).x = x;
        R(blk, r).y = y;
        fprintf(['MAP7D block %d %s %+.2f V: n %d, a %+.4f, b %.3f +- %.3f, resid SD %.4f, ' ...
                 'R_pre range [%.1f %.1f] Ohm\n'], blk, roles{r}, R(blk, r).V, numel(y), c(1), c(2), ...
                sqrt(C(2, 2)), s, exp(min(x) + x0), exp(max(x) + x0));
    end
    aR = R(blk, 1).a;
    bR = R(blk, 1).b;
    aS = R(blk, 2).a;
    bS = R(blk, 2).b;
    g = bS * bR;
    xs = (aS + bS * aR) / (1 - g);
    xr = aR + bR * xs;
    fprintf(['MAP7D block %d cycle map: factor bS*bR %.3f (log gap closes %.1f %% per cycle), ' ...
             'fixed point after SET %.1f Ohm, after RESET %.1f Ohm\n'], blk, g, 100 * (1 - g), ...
            exp(xs + x0), exp(xr + x0));
end
for r = 1:2
    a1 = R(1, r).a;
    b1 = R(1, r).b;
    e5 = R(5, r).y - (a1 + b1 * R(5, r).x);
    fprintf(['MAP7D block 5 vs block 1 %s map: block 5 points minus block 1 line (extrapolated): ' ...
             'mean %+.2f %%, SD %.2f %% (block 1 resid SD %.2f %%)\n'], roles{r}, 100 * mean(e5), ...
            100 * std(e5), 100 * R(1, r).s);
end
% pooled maps by bias across all blocks (common b per kind, offsets per bias)
for r = 1:2
    m = strcmp(T.role, roles{r}) & isfinite(T.R_pre) & isfinite(T.R_post);
    v = round(T.bias_V(m), 3);
    x = log(T.R_pre(m)) - x0;
    y = log(T.R_post(m)) - x0;
    uv = unique(v);
    X = zeros(numel(x), numel(uv) + 1);
    for k = 1:numel(uv)
        X(:, k) = v == uv(k);
    end
    X(:, end) = x;
    c = X \ y;
    e = y - X * c;
    s = sqrt(sum(e .^ 2) / max(numel(y) - size(X, 2), 1));
    C = s ^ 2 * ((X.' * X) \ eye(size(X, 2)));
    fprintf('MAP7D pooled %s: common b %.3f +- %.3f, resid SD %.4f, offsets', roles{r}, c(end), ...
            sqrt(C(end, end)), s);
    for k = 1:numel(uv)
        fprintf(' %+.2f V: %+.4f', uv(k), c(k));
    end
    fprintf('\n');
end
end
