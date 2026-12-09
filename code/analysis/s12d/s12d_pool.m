function P = s12d_pool(As, pDir)
%S12D_POOL  Stage 12 (D write + U probe sawtooth) pool over run tags.
%
%   P = S12D_POOL(As, pDir) takes the S12D_ANALYZE results As (cell, in run
%   order) and returns P with fields lines (P12D ...), png and fit (state model
%   over all tags). Lines: P12D TAG (per tag), P12D RUNDIFF (no-state s curve
%   per tag against one common curve, LR test), P12D POOL (state model over
%   all tags), P12D LABEL. With pDir: stage12d_pool.png and stage12d_pool.txt.
%   MATLAB only.
if nargin < 2; pDir = ''; end
if isstruct(As); As = {As}; end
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
    r1 = Ui.R_std(Ui.k == 1 & isfinite(Ui.R_std));
    L{end + 1} = sprintf(['P12D TAG %s: R_cal %.4g Ohm; D ready %d/%d, V_D median %s V, R_v median %s Ohm; R_std(k = 1) ' ...
                          'median %s Ohm (n %d); state model V_h %s V at %s Ohm, shift per +10%% R_std %s V (p %s); ' ...
                          'no-state V_h %s V, w %s V (n %d); label %s'], A.tag, A.R_cal, nnz(rd), nnz(st), ...
                         local_g(local_med(Di.V_D(rd & Di.n_steps > 0)), 3), local_g(local_med(Di.R_v), 4), ...
                         local_g(local_med(r1), 4), numel(r1), local_g(F.a, 4), local_g(exp(F.mlog), 4), ...
                         local_g(F.dV10, 3), local_g(F.p_b, 2), local_g(F.a0, 4), local_g(F.w0, 3), F.n, A.label); %#ok<AGROW>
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
k = isfinite(U.s) & isfinite(U.V_t) & isfinite(U.R_std) & U.R_std > 0;
V = U.V_t(k);
y = U.s(k);
x = log(U.R_std(k));
n = numel(y);
fit = struct('n', n, 'a', NaN, 'b', NaN, 'w', NaN, 'mlog', NaN, 'p_b', NaN, 'dV10', NaN, 'a0', NaN, 'w0', NaN, ...
             'p_diff', NaN);
if n >= 5 && numel(unique(V)) >= 2
    fit.mlog = mean(x);
    xc = x - fit.mlog;
    [t0, rss0] = local_lsq(V, y, xc, false);
    fit.a0 = t0(1);
    fit.w0 = t0(2);
    if var(xc) > 0
        [t1, rss1] = local_lsq(V, y, xc, true);
        fit.a = t1(1);
        fit.w = t1(2);
        fit.b = t1(3);
        fit.p_b = erfc(sqrt(max(n * log(rss0 / max(rss1, 1e-300)), 0) / 2));
        fit.dV10 = fit.b * log(1.1);
    end
    if nT >= 2 && okS
        df = 2 * (nT - 1);
        LR = max(n * log(rss0 / max(rssS, 1e-300)), 0);
        fit.p_diff = gammainc(LR / 2, df / 2, 'upper');
    end
end
a0s = cellfun(@(A) A.fit.a0, As);
L{end + 1} = sprintf(['P12D RUNDIFF no-state V_h per tag %s V (spread %s V); one common curve vs one curve per tag: LR p ' ...
                      '%s (p >= 0.05: the tags agree)'], mat2str(round(a0s, 3)), local_g(max(a0s) - min(a0s), 3), ...
                     local_g(fit.p_diff, 2));
L{end + 1} = sprintf(['P12D POOL n %d: state model V_h %s V at R_std %s Ohm, w %s V, shift per +10%% R_std %s V (LR p ' ...
                      '%s); no-state V_h %s V, w %s V'], n, local_g(fit.a, 4), local_g(exp(fit.mlog), 4), ...
                     local_g(fit.w, 3), local_g(fit.dV10, 3), local_g(fit.p_b, 2), local_g(fit.a0, 4), ...
                     local_g(fit.w0, 3));
st = D.outcome ~= "not_run";
rd = D.outcome == "ready";
dOK = nnz(st) >= 2 && nnz(rd) / nnz(st) >= 0.6;
fol = isfinite(fit.p_b) && fit.p_b < 0.05 && fit.w < 0.45;
rep = nT >= 2 && isfinite(fit.p_diff) && fit.p_diff >= 0.05;
parts = {};
if dOK; parts{end + 1} = 'D write works'; else; parts{end + 1} = 'D write fails'; end
if fol; parts{end + 1} = 'curve follows state'; end
if rep; parts{end + 1} = 'reproducible across tags'; end
lab = strjoin(parts, ' + ');
L{end + 1} = sprintf(['P12D LABEL %s (loose: D ready >= 60%% over all tags; state LR p < 0.05 over all tags; RUNDIFF ' ...
                      'p >= 0.05); D ready %d/%d over %d tags'], lab, nnz(rd), nnz(st), nT);
P = struct('lines', {L}, 'png', '', 'fit', fit, 'label', lab);
if isempty(pDir); return; end
if ~exist(pDir, 'dir'); mkdir(pDir); end
try
    P.png = local_plot(As, U, D, fit, fullfile(pDir, 'stage12d_pool.png'), lab);
catch ex
    P.lines{end + 1} = ['P12D png failed: ' ex.message];
end
fid = fopen(fullfile(pDir, 'stage12d_pool.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [th, rss] = local_lsq(V, y, xc, useB)
% Least squares of the logistic with fminsearch from a few starts; th = [a w b]
% (b = 0 without the state term; bounds in local_rss: w 0.005..0.5 V, b -3..3 V, V_h 0.5..2.0 V).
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
% Bounded: w 0.005..0.5 V, b -3..3 V per e-fold, V_h 0.5..2.0 V.
lw = min(max(t(2), log(0.005)), log(0.5));
b = 0;
if useB; b = min(max(t(3), -3), 3); end
vh = min(max(t(1) + b * xc, 0.5), 2);
m = 1 ./ (1 + exp(-(V - vh) / exp(lw)));
r = sum((y - m) .^ 2);
end

function m = local_med(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = median(x); end
end

function s = local_g(v, d)
if isempty(v) || ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function png = local_plot(As, U, D, fit, png, lab)
% 2 x 2 figure: R_std / R0 over the units of all tags, s curves per tag, post-D
% state per episode, no-state V_h per k-group against its median R_std.
nT = numel(As);
col = lines(max(nT, 1));
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 12 pool (%s): %s', strjoin(cellfun(@(A) A.tag, As, 'UniformOutput', false), ', '), lab), ...
      'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
off = 0;
for i = 1:nT
    u = U.ti == i;
    d = D.ti == i;
    plot(ax, off + U.u(u), U.R_std(u), 'o', 'Color', col(i, :), 'MarkerFaceColor', col(i, :), 'MarkerSize', 4);
    plot(ax, off + U.u(u), U.R0(u), 'x', 'Color', col(i, :));
    plot(ax, off + D.u(d), D.R_v(d), 'd', 'Color', [0.8 0.2 0.2], 'MarkerFaceColor', [0.8 0.2 0.2]);
    off = off + max([U.u(u); D.u(d); 0]) + 2;
    xline(ax, off - 1, '-', 'Color', [0.6 0.6 0.6]);
end
xlabel(ax, 'unit index, tags in run order');
ylabel(ax, 'read (\Omega)');
title(ax, '(a) R_{std} (dot), R0 (x), R_v after the D write (red diamond)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
vv = linspace(min(U.V_t) - 0.1, max(U.V_t) + 0.1, 200);
for i = 1:nT
    u = U.ti == i;
    plot(ax, U.V_t(u) + 0.006 * (i - (nT + 1) / 2), U.s(u), 'o', 'Color', col(i, :), 'MarkerSize', 5);
    F = As{i}.fit;
    if isfinite(F.a0)
        plot(ax, vv, 1 ./ (1 + exp(-(vv - F.a0) / F.w0)), '-', 'Color', col(i, :));
    end
end
if isfinite(fit.a0)
    plot(ax, vv, 1 ./ (1 + exp(-(vv - fit.a0) / fit.w0)), 'k--');
end
ylim(ax, [-0.2 1.2]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's');
title(ax, '(b) SET fraction per tag (colour) with no-state fits; pooled dashed');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:nT
    u = U.ti == i & U.k == 1;
    d = D.ti == i;
    plot(ax, U.e(u), U.R_std(u), 'o-', 'Color', col(i, :), 'MarkerFaceColor', col(i, :));
    plot(ax, D.e(d), D.R_v(d), 'd:', 'Color', col(i, :));
end
xlabel(ax, 'episode');
ylabel(ax, 'read (\Omega)');
title(ax, '(c) post-D state: R_{std} of the first U cycle (dot), R_v of the D write (diamond)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:nT
    G = As{i}.fit.grp;
    if isempty(G); continue; end
    plot(ax, G(:, 5), G(:, 2), 'o-', 'Color', col(i, :), 'MarkerFaceColor', col(i, :));
end
if isfinite(fit.b)
    rr = linspace(min(U.R_std(isfinite(U.R_std))), max(U.R_std(isfinite(U.R_std))), 50);
    plot(ax, rr, fit.a + fit.b * (log(rr) - fit.mlog), 'k--');
end
xlabel(ax, 'median R_{std} of the k-group (\Omega)');
ylabel(ax, 'V_h (V)');
title(ax, '(d) no-state V_h per k-group vs state; pooled state model dashed');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
