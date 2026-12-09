function P = s9_pool(As, outDir)
%S9_POOL  Pools the stage 9 runs of the R4C5 campaign (2 x 2 RESET / SET).
%   P = S9_POOL(As, outDir) takes a cell of the structs of s9_analyze (one per
%   run), concatenates their cycle tables with a column run (the tag) and
%   returns P with fields lines (1 x n cell, each starting with 'POOL ') and
%   png. Lines: one per run (R_cal, cycles, abrupt SET per type, medians),
%   then S9_STATS of the pooled table. With outDir: s9_pool_cycles.csv,
%   s9_pool_summary.txt and stage9_pool.png (2 x 3): the SET segments per
%   type over all runs (abrupt drops marked x, warm-up dotted grey), the
%   abrupt SET fraction per type (pooled bars, one marker per run) and dip1
%   vs rebound per cycle coloured by type (abrupt cycles ringed).
if nargin < 2; outDir = ''; end
if isstruct(As); As = num2cell(As); end
nR = numel(As);
P = struct('lines', {cell(1, 0)}, 'png', '');
if nR == 0
    P.lines = {'POOL no runs'};
    return;
end
tt = 'ABCD';
Cs = cell(nR, 1);
for r = 1:nR
    A = As{r};
    C = A.C;
    C.type = string(C.type);
    C.run = repmat(string(A.tag), height(C), 1);
    Cs{r} = C;
    u = C.blk > 0;
    ab = isfinite(C.V_abr);
    p = cell(1, 4);
    for j = 1:4
        g = u & C.type == string(tt(j));
        p{j} = sprintf('%s %d/%d', tt(j), sum(g & ab), sum(g));
    end
    rc = NaN;
    if isfield(A, 'R_cal') && ~isempty(A.R_cal); rc = double(A.R_cal); end
    P.lines{end + 1} = sprintf(['POOL RUN %s: R_cal %s Ohm, %d cycles (%d after the warm-up), abrupt SET per type ' ...
                                '%s; medians: R0 %s Ohm, V_rd %s, last SET read %s Ohm'], char(A.tag), ...
                               local_g(rc, 2), height(C), sum(u), strjoin(p, ', '), ...
                               local_g(local_med(C.R0(u)), 1), local_v(local_med(C.V_rd(u))), ...
                               local_g(local_med(C.R_end(u)), 1));
end
Cp = vertcat(Cs{:});
P.lines = [P.lines, s9_stats(Cp, 'POOL ')];
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(Cp, fullfile(outDir, 's9_pool_cycles.csv'));
try
    P.png = local_plot(As, Cs, Cp, outDir);
catch ex
    P.lines{end + 1} = ['POOL png failed: ' ex.message];
    P.png = '';
end
fid = fopen(fullfile(outDir, 's9_pool_summary.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function png = local_plot(As, Cs, Cp, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
tt = 'ABCD';
nR = numel(As);
ls = {'-', '--', '-.', ':'};
mk = {'o', 's', '^', 'd', 'v', 'p'};
tags = cellfun(@(a) char(a.tag), As(:).', 'UniformOutput', false);
for j = 1:4
    ax = nexttile(tl);
    hold(ax, 'on');
    k = 0;
    n = 0;
    for r = 1:nR
        C = Cs{r};
        for i = 1:height(C)
            if C.type(i) ~= string(tt(j)) || i > numel(As{r}.setc); continue; end
            q = As{r}.setc{i};
            if isempty(q); continue; end
            if C.blk(i) == 0
                plot(ax, q(:, 1), q(:, 2), ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
            else
                plot(ax, q(:, 1), q(:, 2), ls{mod(r - 1, 4) + 1}, 'Color', local_col(tt(j)), ...
                     'HandleVisibility', 'off');
                n = n + 1;
                k = k + double(isfinite(C.j_abr(i)));
            end
            if isfinite(C.j_abr(i)) && C.j_abr(i) <= size(q, 1)
                jj = C.j_abr(i);
                plot(ax, q(jj, 1), q(jj, 2), 'kx', 'MarkerSize', 10, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    for r = 1:nR
        plot(ax, NaN, NaN, ls{mod(r - 1, 4) + 1}, 'Color', local_col(tt(j)), 'DisplayName', tags{r});
    end
    plot(ax, NaN, NaN, 'kx', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'abrupt drop');
    yline(ax, As{1}.f_rd, 'k--', 'HandleVisibility', 'off');
    hold(ax, 'off');
    grid(ax, 'on');
    xlabel(ax, 'SET bias [V] (+0.01 V per repeat within a staircase level)');
    ylabel(ax, 'read after the hold / R0');
    legend(ax, 'Location', 'southwest', 'FontSize', 7);
    title(ax, sprintf('type %s (%s): abrupt in %d / %d', tt(j), local_kind(tt(j)), k, n));
end
ax = nexttile(tl);
u = Cp.blk > 0;
ab = isfinite(Cp.V_abr);
fr = NaN(1, 4);
kk = zeros(1, 4);
nn = zeros(1, 4);
for j = 1:4
    g = u & Cp.type == string(tt(j));
    nn(j) = sum(g);
    kk(j) = sum(g & ab);
    if nn(j) > 0; fr(j) = kk(j) / nn(j); end
end
hold(ax, 'on');
b = bar(ax, 1:4, fr, 0.6, 'FaceColor', 'flat', 'HandleVisibility', 'off');
for j = 1:4
    b.CData(j, :) = local_col(tt(j));
    text(ax, j, max(fr(j), 0) + 0.06, sprintf('%d / %d', kk(j), nn(j)), 'HorizontalAlignment', 'center');
end
for r = 1:nR
    C = Cs{r};
    ur = C.blk > 0;
    ar = isfinite(C.V_abr);
    fx = NaN(1, 4);
    for j = 1:4
        g = ur & C.type == string(tt(j));
        if any(g); fx(j) = sum(g & ar) / sum(g); end
    end
    x = (1:4) + 0.12 * (r - (nR + 1) / 2);
    plot(ax, x, fx, mk{mod(r - 1, 6) + 1}, 'Color', 'k', 'MarkerFaceColor', 'w', 'MarkerSize', 7, ...
         'LineStyle', 'none', 'DisplayName', tags{r});
end
hold(ax, 'off');
set(ax, 'XTick', 1:4, 'XTickLabel', {'A stair/stair', 'B fast/stair', 'C stair/ramp', 'D fast/ramp'});
xlim(ax, [0.4 4.6]);
ylim(ax, [0 1.15]);
grid(ax, 'on');
legend(ax, 'Location', 'northeast', 'FontSize', 7);
ylabel(ax, 'fraction of cycles with an abrupt SET');
title(ax, 'abrupt SET per type (bars: pooled, markers: runs; warm-up excluded)');
ax = nexttile(tl);
hold(ax, 'on');
ok = isfinite(Cp.dip1) & isfinite(Cp.reb);
for j = 1:4
    g = ok & Cp.type == string(tt(j));
    plot(ax, Cp.dip1(g & u), Cp.reb(g & u), 'o', 'MarkerFaceColor', local_col(tt(j)), 'MarkerEdgeColor', 'none', ...
         'MarkerSize', 7, 'LineStyle', 'none', 'DisplayName', tt(j));
    if any(g & ~u)
        plot(ax, Cp.dip1(g & ~u), Cp.reb(g & ~u), 'o', 'MarkerEdgeColor', local_col(tt(j)), 'MarkerSize', 7, ...
             'LineStyle', 'none', 'HandleVisibility', 'off');
    end
end
plot(ax, Cp.dip1(ok & ab), Cp.reb(ok & ab), 'ko', 'MarkerSize', 13, 'LineWidth', 1.3, 'LineStyle', 'none', ...
     'DisplayName', 'abrupt SET');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'dip1 = read after the first SET hold / R0');
ylabel(ax, 'rebound = highest read after the low point / low point');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('dip and rebound per cycle (%d shown, %d without both; hollow = warm-up)', sum(ok), sum(~ok)));
title(tl, sprintf('Stage 9 pooled over %s (2 x 2 RESET / SET)', strjoin(tags, ', ')), 'Interpreter', 'none');
png = fullfile(outDir, 'stage9_pool.png');
exportgraphics(fig, png, 'Resolution', 110);
end

% ------------------------------------------------------------------------
function c = local_col(t)
switch char(t)
    case 'A'; c = [0.85 0.10 0.10];
    case 'B'; c = [0.95 0.55 0.10];
    case 'C'; c = [0.10 0.40 0.85];
    case 'D'; c = [0.35 0.35 0.35];
    otherwise; c = [0.60 0.60 0.60];
end
end

function s = local_kind(t)
switch t
    case 'A'; s = 'RESET staircase, SET staircase';
    case 'B'; s = 'RESET fast, SET staircase';
    case 'C'; s = 'RESET staircase, SET ramp';
    otherwise; s = 'RESET fast, SET ramp';
end
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function s = local_v(v)
if isfinite(v); s = sprintf('%+.3f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end
