function P = s11_pool(As, outDir)
%S11_POOL  Pools the stage 11 runs of the R4C5 campaign (single-pulse SET P curve).
%   P = S11_POOL(As, outDir) takes a cell of the structs of s11_analyze (one
%   per run), concatenates their cycle tables with a column run (the tag) and
%   returns P with fields lines (1 x n cell, each starting with 'POOL '), png,
%   C (pooled cycles), PV (pooled per-bias table), F (pooled fit, R_std as the
%   state covariate), D (fit with the V50 difference between the first two
%   runs: D.b = V50(run 2) - V50(run 1), D.b_p its likelihood-ratio p).
%   Lines: one per run (R_cal, cycles, fit), then per bias the switched / n of
%   every run, pooled P [Wilson 95 %] and the two-sided Fisher p of the first
%   two runs, the pooled fit, the run difference, eta2 and the two-group split
%   of the pooled q. With outDir: s11_pool_cycles.csv, s11_pool_summary.txt and
%   stage11_pool.png (P per run with the fits, q per run, reads per cycle).
P = struct('lines', {{}}, 'png', '', 'C', table(), 'PV', table(), 'F', struct(), 'D', struct());
nR = numel(As);
tags = cell(1, nR);
Cs = cell(nR, 1);
for r = 1:nR
    tags{r} = As{r}.tag;
    c = As{r}.C;
    c.run = repmat(string(tags{r}), height(c), 1);
    c.ri = r * ones(height(c), 1);
    Cs{r} = c;
    P.lines{end + 1} = sprintf('POOL RUN %s: R_cal %s Ohm, %d cycles, %d with a test read; %s', tags{r}, ...
                               local_g(As{r}.R_cal, 2), height(c), sum(isfinite(c.q)), ...
                               local_fitline('fit', As{r}.F));
end
C = vertcat(Cs{:});
P.C = C;
Vl = unique(C.V(isfinite(C.V)));
z = NaN(numel(Vl), 1);
PV = table(Vl(:), z, z, z, z, z, z, z, 'VariableNames', {'V', 'n', 'k', 'P', 'P_lo', 'P_hi', 'q50', 'fisher_p'});
for j = 1:numel(Vl)
    g = C.V == Vl(j) & isfinite(C.sw);
    PV.n(j) = sum(g);
    PV.k(j) = sum(C.sw(g));
    txt = '';
    kk = zeros(1, nR);
    nn = zeros(1, nR);
    for r = 1:nR
        h = g & C.ri == r;
        kk(r) = sum(C.sw(h));
        nn(r) = sum(h);
        txt = [txt, sprintf('%s %d / %d, ', tags{r}, kk(r), nn(r))]; %#ok<AGROW>
    end
    if PV.n(j) > 0
        PV.P(j) = PV.k(j) / PV.n(j);
        [PV.P_lo(j), PV.P_hi(j)] = local_wilson(PV.k(j), PV.n(j));
        PV.q50(j) = median(C.q(g));
    end
    if nR >= 2 && nn(1) > 0 && nn(2) > 0
        PV.fisher_p(j) = local_fisher(kk(1), nn(1), kk(2), nn(2));
    end
    P.lines{end + 1} = sprintf('POOL PERV %+.2f V: %spooled %d / %d (P %s [%s %s]), median q %s; Fisher p (runs 1 / 2) %s', ...
                               Vl(j), txt, PV.k(j), PV.n(j), local_g(PV.P(j), 2), local_g(PV.P_lo(j), 2), ...
                               local_g(PV.P_hi(j), 2), local_g(PV.q50(j), 3), local_g(PV.fisher_p(j), 3));
end
P.PV = PV;
P.F = s11_fit(C.V, C.sw, C.R_std, 200, 103);
P.lines{end + 1} = local_fitline('POOL FIT', P.F);
P.lines{end + 1} = sprintf('POOL STATE V50 shift per +10 %% R_std %s V (LR p %s, %d cycles)', ...
                           local_g(P.F.b * log(1.1), 4), local_g(P.F.b_p, 3), P.F.n_state);
P.D = struct('b', NaN, 'b_p', NaN, 'label', 'n/a');
if nR >= 2
    u = C.ri <= 2;
    D = s11_fit(C.V(u), C.sw(u), exp(double(C.ri(u) == 2)), 0, 105);
    P.D = D;
    P.lines{end + 1} = sprintf('POOL RUNDIFF V50(%s) - V50(%s) %s V (LR p %s; common-curve label %s)', tags{2}, ...
                               tags{1}, local_g(D.b, 4), local_g(D.b_p, 3), D.label);
end
y = log(C.q(isfinite(C.q) & C.q > 0));
v = C.V(isfinite(C.q) & C.q > 0);
e2 = NaN;
if numel(y) >= 4 && sum((y - mean(y)).^2) > 0
    ssw = 0;
    for x = unique(v).'
        g = v == x;
        ssw = ssw + sum((y(g) - mean(y(g))).^2);
    end
    e2 = 1 - ssw / sum((y - mean(y)).^2);
end
P.lines{end + 1} = sprintf('POOL GRADED eta2(log q | V) %s over %d cycles; high branch %d cycles', local_g(e2, 3), ...
                           numel(y), sum(C.high == 1));
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(C, fullfile(outDir, 's11_pool_cycles.csv'));
fid = fopen(fullfile(outDir, 's11_pool_summary.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
try
    P.png = local_plot(As, C, P, outDir);
catch ex
    P.lines{end + 1} = ['POOL png failed: ' ex.message];
end
end

% ------------------------------------------------------------------------
function png = local_plot(As, C, P, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 520], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nR = numel(As);
cc = lines(max(nR, 2));
mk = 'osd^v><ph';
ax = nexttile(tl);
hold(ax, 'on');
vv = linspace(min(C.V) - 0.05, max(C.V) + 0.05, 200);
for r = 1:nR
    pv = As{r}.PV;
    dx = 0.004 * (r - (nR + 1) / 2);
    errorbar(ax, pv.V + dx, pv.P, pv.P - pv.P_lo, pv.P_hi - pv.P, mk(1 + mod(r - 1, 9)), 'Color', cc(r, :), ...
             'MarkerFaceColor', cc(r, :), 'DisplayName', As{r}.tag);
    F = As{r}.F;
    if isfinite(F.V50) && isfinite(F.w)
        plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), '-', 'Color', cc(r, :), 'HandleVisibility', 'off');
    end
end
F = P.F;
if isfinite(F.V50) && isfinite(F.w)
    plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), 'k--', 'LineWidth', 1.3, 'DisplayName', 'pooled fit');
end
hold(ax, 'off');
ylim(ax, [-0.05 1.05]);
grid(ax, 'on');
legend(ax, 'Location', 'northwest', 'FontSize', 8);
xlabel(ax, 'test SET bias [V]');
ylabel(ax, 'P(switch)');
title(ax, sprintf('P curve per run (pooled: %s, V50 %s V, w %s V)', F.label, local_g(F.V50, 3), local_g(F.w, 4)));
ax = nexttile(tl);
hold(ax, 'on');
for r = 1:nR
    g = C.ri == r & isfinite(C.q);
    dx = 0.004 * (r - (nR + 1) / 2);
    plot(ax, C.V(g) + dx, C.q(g), mk(1 + mod(r - 1, 9)), 'Color', cc(r, :), 'DisplayName', As{r}.tag);
end
yline(ax, As{1}.thr, 'r--', 'HandleVisibility', 'off');
hold(ax, 'off');
grid(ax, 'on');
legend(ax, 'Location', 'southwest', 'FontSize', 8);
xlabel(ax, 'test SET bias [V]');
ylabel(ax, 'q = r1 / R0');
title(ax, 'response per run (red: switch threshold)');
ax = nexttile(tl);
x0 = 0;
hold(ax, 'on');
for r = 1:nR
    g = C.ri == r;
    x = x0 + C.cyc(g);
    semilogy(ax, x, C.R_std(g), 'v-', 'Color', cc(r, :), 'DisplayName', [As{r}.tag ' R_{std}']);
    semilogy(ax, x, C.R0(g), 'o-', 'Color', cc(r, :), 'MarkerSize', 4, 'DisplayName', [As{r}.tag ' R0']);
    x0 = max(x) + 2;
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
legend(ax, 'Location', 'best', 'FontSize', 7);
xlabel(ax, 'cycle (runs in sequence)');
ylabel(ax, 'read [\Omega]');
title(ax, 'state per cycle');
title(tl, sprintf('Stage 11 pool: %s', strjoin(cellfun(@(a) a.tag, As, 'UniformOutput', false), ', ')));
png = fullfile(outDir, 'stage11_pool.png');
exportgraphics(fig, png, 'Resolution', 110);
end

% ------------------------------------------------------------------------
function s = local_fitline(pre, F)
% One line for a fit struct of s11_fit.
s = sprintf(['%s %s: n %d, switched %d; V50 %s V [%s %s], w %s V [%s %s]; separated between %s and %s V; ' ...
             'empirical P = 1/2 near %s V'], pre, F.label, F.n, F.k, local_g(F.V50, 3), local_g(F.V50_ci(1), 3), ...
            local_g(F.V50_ci(2), 3), local_g(F.w, 4), local_g(F.w_ci(1), 4), local_g(F.w_ci(2), 4), ...
            local_g(F.gap(1), 2), local_g(F.gap(2), 2), local_g(F.V_half, 3));
end

function [lo, hi] = local_wilson(k, n)
% Wilson 95 % interval of k / n.
z = 1.96;
p = k / n;
d = 1 + z^2 / n;
c = (p + z^2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function p = local_fisher(k1, n1, k2, n2)
% Two-sided Fisher exact p of the 2 x 2 table [k1, n1 - k1; k2, n2 - k2].
K = k1 + k2;
N = n1 + n2;
x = max(0, K - n2):min(K, n1);
lp = local_lnc(n1, x) + local_lnc(n2, K - x) - local_lnc(N, K);
p0 = local_lnc(n1, k1) + local_lnc(n2, K - k1) - local_lnc(N, K);
p = min(1, sum(exp(lp(lp <= p0 + 1e-9))));
end

function v = local_lnc(n, k)
% log of the binomial coefficient (n over k).
v = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1);
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end
