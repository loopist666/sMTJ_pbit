function P = s10_pool(As, outDir)
%S10_POOL  Pools the stage 10 runs (write test of the slow state) of the R4C5 campaign.
%   P = S10_POOL(As, outDir) takes a cell of the structs of s10_analyze (one
%   per run), concatenates their unit and effect tables with a column run (the
%   tag) and returns P with fields lines (1 x n cell, each starting with
%   'POOL ') and png. Lines:
%     POOL RUN per run: R_cal, sequence, probes with data, the labels of its
%       writes, medians over the probes;
%     POOL WRITE D / U: label counts and medians of dV1 / dV3 / dR1 / dR3;
%     POOL SEP: post1 V_rdc and post1 final read after D vs after U: medians,
%       separation (median U - median D), gap (min U - max D) and the exact
%       two-sided Mann-Whitney p (all splits of the pooled values, midranks);
%     POOL REPRO: SD and range of post1 V_rdc and post1 final read per kind;
%     POOL RELAX: V_rdc slope over the probes after the writes, per kind.
%   With outDir: s10_pool_units.csv, s10_pool_effects.csv,
%   s10_pool_summary.txt and stage10_pool.png (1 x 3): V_rdc per probe vs unit
%   per run; V_rdc around every write (0 = the probe before it), coloured by
%   kind; the reads after the D SET holds per D write. Base MATLAB only.
if nargin < 2; outDir = ''; end
if isstruct(As); As = num2cell(As); end
nR = numel(As);
P = struct('lines', {cell(1, 0)}, 'png', '');
if nR == 0
    P.lines = {'POOL no runs'};
    return;
end
Us = cell(nR, 1);
Es = cell(nR, 1);
for r = 1:nR
    A = As{r};
    Ut = A.U;
    Ut.run = repmat(string(A.tag), height(Ut), 1);
    Et = A.E;
    Et.run = repmat(string(A.tag), height(Et), 1);
    Us{r} = Ut;
    Es{r} = Et;
    rc = NaN;
    if isfield(A, 'R_cal') && ~isempty(A.R_cal); rc = double(A.R_cal); end
    pr = Ut.kind == "P" & Ut.has > 0;
    P.lines{end + 1} = sprintf(['POOL RUN %s: R_cal %s Ohm, sequence %s, %d probes with data, writes %s; ' ...
                                'medians over the probes: R0 %s Ohm, V_rdc %s, final read %s Ohm'], char(A.tag), ...
                               local_g(rc, 2), A.seq, sum(pr), local_labs(Et), local_g(local_med(Ut.R0(pr)), 1), ...
                               local_v(local_med(Ut.V_rdc(pr))), local_g(local_med(Ut.R_fin(pr)), 1));
end
Up = vertcat(Us{:});
Ep = vertcat(Es{:});
for kd = 'DU'
    g = Ep.kind == string(kd);
    lab = Ep.label(g);
    P.lines{end + 1} = sprintf(['POOL WRITE %s: %d writes, labels down %d / none %d / up %d / mixed %d / n/a %d; ' ...
                                'median dV1 %s V, dV3 %s V, dR1 %s %%, dR3 %s %%'], kd, sum(g), sum(lab == "down"), ...
                               sum(lab == "none"), sum(lab == "up"), sum(lab == "mixed"), sum(lab == "n/a"), ...
                               local_sg(local_med(Ep.dV1(g)), 2), local_sg(local_med(Ep.dV3(g)), 2), ...
                               local_sg(100 * local_med(Ep.dR1(g)), 1), local_sg(100 * local_med(Ep.dR3(g)), 1));
end
gD = Ep.kind == "D";
gU = Ep.kind == "U";
P.lines{end + 1} = local_sepline('V_rdc', Ep.V_post1(gD), Ep.V_post1(gU), 2, 'V');
P.lines{end + 1} = local_sepline('final read', Ep.R_post1(gD), Ep.R_post1(gU), 1, 'Ohm');
P.lines{end + 1} = sprintf(['POOL REPRO post1 V_rdc [V] after D: %s; after U: %s; post1 final read [Ohm] after D: %s; ' ...
                            'after U: %s'], local_spread(Ep.V_post1(gD), 2), local_spread(Ep.V_post1(gU), 2), ...
                           local_spread(Ep.R_post1(gD), 1), local_spread(Ep.R_post1(gU), 1));
P.lines{end + 1} = sprintf(['POOL RELAX V_rdc slope over the probes after a write: after D median %s V/probe (%d), ' ...
                            'after U median %s V/probe (%d)'], local_sg(local_med(Ep.relax(gD)), 3), ...
                           sum(isfinite(Ep.relax(gD))), local_sg(local_med(Ep.relax(gU)), 3), ...
                           sum(isfinite(Ep.relax(gU))));
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(Up, fullfile(outDir, 's10_pool_units.csv'));
writetable(Ep, fullfile(outDir, 's10_pool_effects.csv'));
try
    P.png = local_plot(As, Ep, outDir);
catch ex
    P.lines{end + 1} = ['POOL png failed: ' ex.message];
    P.png = '';
end
fid = fopen(fullfile(outDir, 's10_pool_summary.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function png = local_plot(As, Ep, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 520], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nR = numel(As);
mk = {'o', 's', '^', 'd', 'v', 'p'};
ls = {'-', '--', '-.', ':'};
tags = cellfun(@(a) char(a.tag), As(:).', 'UniformOutput', false);
% 1: V_rdc per probe vs unit
ax = nexttile(tl);
hold(ax, 'on');
for r = 1:nR
    U = As{r}.U;
    st = [ls{mod(r - 1, 4) + 1} mk{mod(r - 1, 6) + 1}];
    pr = find(U.kind == "P" & U.has > 0 & isfinite(U.V_rdc));
    plot(ax, U.unit(pr), U.V_rdc(pr), ls{mod(r - 1, 4) + 1}, 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    for u = pr(:).'
        cc = local_col(U.last(u));
        plot(ax, u, U.V_rdc(u), mk{mod(r - 1, 6) + 1}, 'Color', cc, 'MarkerFaceColor', cc, 'MarkerSize', 6, ...
             'LineStyle', 'none', 'HandleVisibility', 'off');
    end
    for u = find(U.kind ~= "P").'
        xline(ax, u + 0.08 * (r - 1), ls{mod(r - 1, 4) + 1}, 'Color', local_col(U.kind(u)), ...
              'HandleVisibility', 'off');
    end
    plot(ax, NaN, NaN, st, 'Color', 'k', 'DisplayName', tags{r});
end
yline(ax, As{1}.Vcap, 'k:', 'HandleVisibility', 'off');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'unit');
ylabel(ax, 'V_{rd} (censored runs at the dotted cap) [V]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'V_{rd} per probe (colour = last write; vertical lines = writes)');
% 2: V_rdc around every write
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:height(Ep)
    y = [Ep.V_pre(i), Ep.V_post1(i), Ep.V_post2(i), Ep.V_post3(i)];
    r = find(strcmp(tags, char(Ep.run(i))), 1);
    if isempty(r); r = 1; end
    cc = local_col(Ep.kind(i));
    plot(ax, 0:3, y, [ls{mod(r - 1, 4) + 1} mk{mod(r - 1, 6) + 1}], 'Color', cc, 'MarkerFaceColor', cc, ...
         'HandleVisibility', 'off');
end
plot(ax, NaN, NaN, '-', 'Color', local_col("D"), 'LineWidth', 1.5, 'DisplayName', 'around a D write');
plot(ax, NaN, NaN, '-', 'Color', local_col("U"), 'LineWidth', 1.5, 'DisplayName', 'around a U write');
hold(ax, 'off');
grid(ax, 'on');
set(ax, 'XTick', 0:3, 'XTickLabel', {'before', 'probe 1', 'probe 2', 'probe 3'});
xlim(ax, [-0.2 3.2]);
ylabel(ax, 'V_{rd} [V]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'V_{rd} around every write (line / marker style = run)');
% 3: reads after the D SET holds
ax = nexttile(tl);
hold(ax, 'on');
k = 0;
for r = 1:nR
    A = As{r};
    for u = find(A.U.kind == "D" & A.U.has > 0).'
        q = A.dset{u};
        if isempty(q); continue; end
        k = k + 1;
        plot(ax, q(:, 1), q(:, 2), [ls{mod(r - 1, 4) + 1} mk{mod(r - 1, 6) + 1}], ...
             'DisplayName', sprintf('%s unit %d', tags{r}, u));
    end
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'SET repetition in the D write');
ylabel(ax, 'read after the SET hold [\Omega]');
if k > 0; legend(ax, 'Location', 'best', 'FontSize', 7); end
title(ax, sprintf('D writes: reads after the direct SETs (%d writes)', k));
title(tl, sprintf('Stage 10 pooled over %s (write test)', strjoin(tags, ', ')), 'Interpreter', 'none');
png = fullfile(outDir, 'stage10_pool.png');
exportgraphics(fig, png, 'Resolution', 110);
end

% ------------------------------------------------------------------------
function s = local_sepline(nm, a, b, d, unit)
% POOL SEP line for one quantity (a: after D, b: after U).
a = a(isfinite(a));
b = b(isfinite(b));
a = a(:).';
b = b(:).';
p = local_mw(a, b);
s = sprintf(['POOL SEP post1 %s after D %s, after U %s %s: medians %s / %s, separation (median U - median D) %s, ' ...
             'gap (min U - max D) %s %s, exact Mann-Whitney p %s'], nm, local_list(a, d), local_list(b, d), unit, ...
            local_g(local_med(a), d), local_g(local_med(b), d), local_sg(local_med(b) - local_med(a), d), ...
            local_sg(local_gap(a, b), d), unit, local_g(p, 3));
end

function p = local_mw(x, y)
% Exact two-sided Mann-Whitney p over all assignments of the pooled values
% (midranks for ties); NaN if a group is empty; normal approximation above
% 2e5 assignments.
x = x(:);
y = y(:);
nx = numel(x);
ny = numel(y);
p = NaN;
if nx < 1 || ny < 1; return; end
r = local_rank([x; y]);
N = nx + ny;
W = sum(r(1:nx));
mu = nx * (N + 1) / 2;
if nchoosek(N, nx) <= 2e5
    C = nchoosek(1:N, nx);
    Wa = sum(reshape(r(C), size(C)), 2);
    p = mean(abs(Wa - mu) >= abs(W - mu) - 1e-9);
else
    z = abs(W - mu) / sqrt(nx * ny * (N + 1) / 12);
    p = erfc(z / sqrt(2));
end
end

function r = local_rank(z)
% Ranks with midranks for ties.
[s, o] = sort(z(:));
n = numel(s);
r0 = zeros(n, 1);
i = 1;
while i <= n
    j = i;
    while j < n && s(j + 1) == s(i)
        j = j + 1;
    end
    r0(i:j) = (i + j) / 2;
    i = j + 1;
end
r = zeros(n, 1);
r(o) = r0;
end

function s = local_spread(x, d)
x = x(isfinite(x));
if numel(x) >= 2
    s = sprintf(sprintf('SD %%.%df, range %%.%df..%%.%df (%%d)', d + 1, d, d), std(x), min(x), max(x), numel(x));
elseif isscalar(x)
    s = sprintf(sprintf('one value %%.%df', d), x);
else
    s = 'no values';
end
end

function s = local_labs(E)
if height(E) == 0; s = 'none'; return; end
s = strjoin(cellstr(E.kind + " " + E.label), ', ');
end

function c = local_col(k)
switch char(k)
    case 'D'; c = [0.10 0.40 0.85];
    case 'U'; c = [0.85 0.15 0.10];
    otherwise; c = [0.45 0.45 0.45];
end
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function g = local_gap(lo, hi)
if isempty(lo) || isempty(hi); g = NaN; else; g = min(hi) - max(lo); end
end

function s = local_list(v, d)
if isempty(v); s = '[]'; return; end
s = ['[' strjoin(arrayfun(@(x) sprintf(sprintf('%%.%df', d), x), v, 'UniformOutput', false), ' ') ']'];
end

function s = local_v(v)
if isfinite(v); s = sprintf('%+.2f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end

function s = local_sg(v, d)
if isfinite(v); s = sprintf(sprintf('%%+.%df', d), v); else; s = 'NaN'; end
end
