function s9_post(poolCsv)
%S9_POST Post-hoc OLS on the pooled Stage 9 cycles: trend + own type + previous type.
%   s9_post(poolCsv) reads s9_pool_cycles.csv (written by s9_pool) and fits, for
%   V_rd, log(R0) and log(R_end):
%     M1: y ~ run + cycle-in-run + RESET staircase + SET staircase
%     M2: M1 + previous cycle RESET staircase + previous cycle SET staircase
%   Warm-up cycles (block 0) are not fitted but serve as "previous" for cycle 2.
%   Base MATLAB only (t p-values via betainc).

T = readtable(poolCsv, 'TextType', 'string');
runs = unique(T.run, 'stable');
n = height(T);
prevR = nan(n, 1);
prevS = nan(n, 1);
ownR = double(T.type == "A" | T.type == "C");
ownS = double(T.type == "A" | T.type == "B");
for i = 1:n
    j = find(T.run == T.run(i) & T.cyc == T.cyc(i) - 1, 1);
    if ~isempty(j)
        prevR(i) = ownR(j);
        prevS(i) = ownS(j);
    end
end
keep = T.blk > 0 & ~isnan(prevR);
runD = double(T.run == runs(end));
cycC = T.cyc - mean(T.cyc(keep));
fprintf('POST rows %d, fitted %d (warm-up excluded), runs %s\n', n, nnz(keep), strjoin(runs', ' '));

ys = {T.V_rd, log(T.R0), log(T.R_end)};
yn = {'V_rd [V]', 'log R0', 'log R_end'};
for k = 1:numel(ys)
    y = ys{k};
    X1 = [ones(n, 1), runD, cycC, ownR, ownS];
    nm1 = {'const', 'run2', 'cycle', 'R_stair', 'S_stair'};
    X2 = [X1, prevR, prevS];
    nm2 = [nm1, {'prevR_stair', 'prevS_stair'}];
    local_fit(y(keep), X1(keep, :), nm1, sprintf('%s M1', yn{k}));
    local_fit(y(keep), X2(keep, :), nm2, sprintf('%s M2', yn{k}));
end

% Step changes: V_rd(k) - V_rd(k-1) grouped by the previous cycle's type.
types = ["A" "B" "C" "D"];
for t = types
    dv = [];
    for i = 1:n
        j = find(T.run == T.run(i) & T.cyc == T.cyc(i) - 1, 1);
        if ~isempty(j) && T.type(j) == t
            dv(end + 1) = T.V_rd(i) - T.V_rd(j); %#ok<AGROW>
        end
    end
    if isempty(dv)
        fprintf('POST STEP after %s: none\n', t);
    else
        fprintf('POST STEP after %s: n %d, dV_rd median %+.3f V, mean %+.3f V, values %s\n', ...
            t, numel(dv), median(dv), mean(dv), mat2str(round(dv, 3)));
    end
end
end

function local_fit(y, X, nm, tag)
ok = all(isfinite([y, X]), 2);
y = y(ok);
X = X(ok, :);
[nr, np] = size(X);
dof = nr - np;
b = X \ y;
r = y - X * b;
s2 = (r' * r) / max(dof, 1);
C = s2 * inv(X' * X); %#ok<MINV>
se = sqrt(max(diag(C), 0));
tv = b ./ se;
p = betainc(dof ./ (dof + tv .^ 2), dof / 2, 0.5);
r2 = 1 - (r' * r) / sum((y - mean(y)) .^ 2);
parts = cell(1, np);
for i = 1:np
    parts{i} = sprintf('%s %+.4g (se %.3g, p %.2g)', nm{i}, b(i), se(i), p(i));
end
fprintf('POST %s: n %d, dof %d, R2 %.3f, RMS %.4g | %s\n', tag, nr, dof, r2, sqrt(s2), strjoin(parts, '; '));
end
