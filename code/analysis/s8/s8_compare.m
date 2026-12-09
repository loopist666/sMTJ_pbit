function C = s8_compare(As, outDir)
%S8_COMPARE  Run-to-run comparison of stage 8 runs (SET ramp, R4C5 campaign).
%   C = S8_COMPARE(As, outDir) with As a cell of S8_ANALYZE outputs. Per run:
%   cycles, cycles switched (read-based), median, logistic V50 +- se, w +- se,
%   label, cycles with an abrupt drop at bias, median R0. First run vs every
%   later run: dV50 with a bootstrap 95 % interval (differences of the
%   bootstrap draws, percentile); difference of the mean switching step index
%   (a full ramp without a switch counts as nK + 1) with a two-sided
%   permutation p (2000 permutations, seed 83); largest ECDF difference. Loose
%   label: 'reproducible' if |dV50| <= 0.02 V and the interval covers 0,
%   'shifted' otherwise; if a fit is not 'ok' / 'steep', medians only. Pooled
%   fits of all cycles (read-based and abrupt; abrupt censored at V_last_abr
%   when present); trends of V_rd and R0 over the
%   global cycle index. With outDir: c8_runs.csv, c8_pairs.csv, c8_summary.txt
%   and stage8_compare.png. C fields: lines (cell of char), runs, pairs
%   (tables), Fpool, Fpool_abr (S8_FIT structs), png.
if nargin < 2; outDir = ''; end
As = As(~cellfun(@isempty, As));
nR = numel(As);
C = struct('lines', {{}}, 'runs', table(), 'pairs', table(), 'Fpool', [], 'Fpool_abr', [], 'png', '');
if nR == 0
    C.lines = {'C8 no runs'};
    return;
end
Vlist = As{1}.Vlist(:).';
tags = cellfun(@(a) char(a.tag), As(:), 'UniformOutput', false);
[runs, idx] = local_runs(As, Vlist, tags);
pairs = local_pairs(As, idx, Vlist, tags);
Vsw = cell2mat(cellfun(@(a) a.C.V_rd, As(:), 'UniformOutput', false));
Vab = cell2mat(cellfun(@(a) a.C.V_abr, As(:), 'UniformOutput', false));
Vl = cell2mat(cellfun(@(a) a.C.V_last, As(:), 'UniformOutput', false));
Vla = cell2mat(cellfun(@local_vla, As(:), 'UniformOutput', false));
C.Fpool = s8_fit(Vsw, Vl, Vlist, 200, 84);
C.Fpool_abr = s8_fit(Vab, Vla, Vlist, 200, 85);
if strcmp(C.Fpool_abr.label, 'edge_high') && any(~isfinite(Vab) & isfinite(Vsw))
    C.Fpool_abr.label = 'mostly_gradual';
end
C.runs = runs;
C.pairs = pairs;
C.lines = local_lines(As, runs, pairs, C);
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(runs, fullfile(outDir, 'c8_runs.csv'));
writetable(pairs, fullfile(outDir, 'c8_pairs.csv'));
try
    C.png = local_plot(As, runs, C, Vlist, outDir);
catch ex
    C.lines{end + 1} = ['C8 png failed: ' ex.message];
end
fid = fopen(fullfile(outDir, 'c8_summary.txt'), 'w');
fprintf(fid, '%s\n', C.lines{:});
fclose(fid);
end

function v = local_vla(a)
% Abrupt-drop censoring step per cycle (V_last_abr of S8_ANALYZE, else V_last).
if ismember('V_last_abr', a.C.Properties.VariableNames)
    v = a.C.V_last_abr;
else
    v = a.C.V_last;
end
end

% ------------------------------------------------------------------------
function [runs, idx] = local_runs(As, Vlist, tags)
nR = numel(As);
z = NaN(nR, 1);
runs = table(string(tags), z, z, z, z, z, z, z, z, strings(nR, 1), z, z, z, 'VariableNames', ...
             {'tag', 'n', 'n_sw', 'q50', 'V50', 'V50_se', 'w', 'w_se', 'w_iqr', 'label', 'n_abr', ...
              'abr_frac', 'R0_med'});
idx = cell(nR, 1);
for r = 1:nR
    A = As{r};
    F = A.Frd;
    runs.n(r) = F.n;
    runs.n_sw(r) = F.n_sw;
    runs.q50(r) = F.q50;
    runs.V50(r) = F.V50;
    runs.V50_se(r) = F.V50_se;
    runs.w(r) = F.w;
    runs.w_se(r) = F.w_se;
    runs.w_iqr(r) = F.w_iqr;
    runs.label(r) = string(F.label);
    runs.n_abr(r) = sum(isfinite(A.C.V_abr));
    runs.abr_frac(r) = runs.n_abr(r) / max(height(A.C), 1);
    runs.R0_med(r) = local_med(A.C.R0);
    idx{r} = local_index(A.C, Vlist);
end
end

function P = local_pairs(As, idx, Vlist, tags)
nP = numel(As) - 1;
z = NaN(nP, 1);
P = table(strings(nP, 1), z, z, z, z, z, z, z, strings(nP, 1), 'VariableNames', ...
          {'pair', 'dV50', 'dV50_lo', 'dV50_hi', 'dq50', 'd_index', 'p_perm', 'D_ecdf', 'label'});
F1 = As{1}.Frd;
E1 = local_E(F1, Vlist);
for r = 2:numel(As)
    i = r - 1;
    F2 = As{r}.Frd;
    P.pair(i) = string(sprintf('%s vs %s', tags{1}, tags{r}));
    P.dq50(i) = F2.q50 - F1.q50;
    if local_fitok(F1) && local_fitok(F2)
        P.dV50(i) = F2.V50 - F1.V50;
        m = min(size(F1.boot, 1), size(F2.boot, 1));
        if m >= 20
            ci = local_pct(F2.boot(1:m, 1) - F1.boot(1:m, 1), [2.5 97.5]);
            P.dV50_lo(i) = ci(1);
            P.dV50_hi(i) = ci(2);
        end
    end
    [P.d_index(i), P.p_perm(i)] = local_perm(idx{1}, idx{r}, 2000, 83);
    P.D_ecdf(i) = max(abs(local_E(F2, Vlist) - E1));
    P.label(i) = string(local_label(P.dV50(i), P.dV50_lo(i), P.dV50_hi(i), P.dq50(i), F1, F2));
end
end

function tf = local_fitok(F)
tf = any(strcmp(F.label, {'ok', 'steep'})) && isfinite(F.V50);
end

function s = local_label(dV, lo, hi, dq, F1, F2)
% Loose run-to-run label.
if F1.n_sw == 0 && F2.n_sw == 0
    s = 'no switching in either';
elseif F1.n_sw == 0 || F2.n_sw == 0
    s = 'shifted (no switching in one run)';
elseif isfinite(dV) && isfinite(lo)
    if abs(dV) <= 0.02 && lo <= 0 && hi >= 0
        s = 'reproducible';
    else
        s = 'shifted';
    end
elseif isfinite(dq)
    if abs(dq) <= 0.02 + 1e-9
        s = 'similar medians (medians only)';
    else
        s = 'different medians (medians only)';
    end
else
    s = 'not comparable';
end
end

function k = local_index(Ct, Vlist)
% Switching step index per cycle (nK + 1: full ramp without a switch; NaN: neither).
nK = numel(Vlist);
n = height(Ct);
k = NaN(n, 1);
for i = 1:n
    if isfinite(Ct.V_rd(i))
        j = find(abs(Vlist - Ct.V_rd(i)) < 1e-6, 1);
        if ~isempty(j); k(i) = j; end
    elseif isfinite(Ct.V_last(i)) && abs(Ct.V_last(i) - Vlist(end)) < 1e-6
        k(i) = nK + 1;
    end
end
end

function [d, p] = local_perm(a, b, nPerm, seed)
% Difference of the mean switching step index (b - a) and its two-sided permutation p.
a = a(isfinite(a));
b = b(isfinite(b));
d = NaN;
p = NaN;
if numel(a) < 3 || numel(b) < 3; return; end
d = mean(b) - mean(a);
x = [a; b];
na = numel(a);
n = numel(x);
rs = RandStream('mt19937ar', 'Seed', seed);
c = 0;
for k = 1:nPerm
    o = randperm(rs, n);
    dk = mean(x(o(na + 1:end))) - mean(x(o(1:na)));
    if abs(dk) >= abs(d) - 1e-12; c = c + 1; end
end
p = (1 + c) / (1 + nPerm);
end

function E = local_E(F, Vlist)
% Fraction of cycles switched at or below each step (censored cycles never count).
if F.n == 0
    E = NaN(1, numel(Vlist));
    return;
end
E = arrayfun(@(v) mean(isfinite(F.hi) & F.hi <= v + 1e-9), Vlist);
end

% ------------------------------------------------------------------------
function L = local_lines(As, runs, P, C)
L = {};
for r = 1:height(runs)
    L{end + 1} = char(sprintf(['C8 RUN %s: %d cycles, %d switched (read), median %s, V50 %s +- %s V, w %s +- %s V ' ...
                               '(w_iqr %s V), label %s; abrupt drop at bias in %d of %d cycles; R0 median %s Ohm'], ...
                              char(runs.tag(r)), runs.n(r), runs.n_sw(r), local_v(runs.q50(r)), ...
                              local_g(runs.V50(r), 4), local_g(runs.V50_se(r), 4), local_g(runs.w(r), 4), ...
                              local_g(runs.w_se(r), 4), local_g(runs.w_iqr(r), 4), char(runs.label(r)), ...
                              runs.n_abr(r), height(As{r}.C), local_g(runs.R0_med(r), 1))); %#ok<AGROW>
end
for i = 1:height(P)
    L{end + 1} = char(sprintf(['C8 PAIR %s: dV50 %s mV (95 %% %s..%s), d median %s mV, d mean step index %s ' ...
                               '(permutation p %s), largest ECDF difference %s -> %s'], char(P.pair(i)), ...
                              local_sg(1e3 * P.dV50(i), 1), local_sg(1e3 * P.dV50_lo(i), 1), ...
                              local_sg(1e3 * P.dV50_hi(i), 1), local_sg(1e3 * P.dq50(i), 0), ...
                              local_sg(P.d_index(i), 2), local_e(P.p_perm(i)), local_g(P.D_ecdf(i), 2), ...
                              char(P.label(i)))); %#ok<AGROW>
end
L{end + 1} = local_poolline('C8 POOL read', C.Fpool);
L{end + 1} = local_poolline('C8 POOL abrupt', C.Fpool_abr);
[g, vr, r0] = local_global(As);
[b1, p1] = local_trend(vr, g);
[b2, p2] = local_trend(log(r0), g);
L{end + 1} = char(sprintf(['C8 TREND over the global cycle index (%d cycles): V_rd %s mV per cycle (p %s), ' ...
                           'R0 %s %% per cycle (p %s)'], numel(g), local_sg(1e3 * b1, 2), local_e(p1), ...
                          local_sg(100 * b2, 2), local_e(p2)));
lab = P.label;
if isempty(lab)
    v = 'single run (no comparison)';
elseif all(lab == "reproducible")
    v = sprintf('reproducible across %d runs (|dV50| <= 20 mV, interval covers 0)', height(runs));
elseif any(startsWith(lab, "shifted"))
    v = sprintf('shifted in %d of %d pairs', sum(startsWith(lab, "shifted")), numel(lab));
else
    v = strjoin(cellstr(unique(lab)), '; ');
end
L{end + 1} = ['C8 VERDICT (loose): ' char(v)];
end

function s = local_poolline(name, F)
s = char(sprintf(['%s: %d of %d cycles switched, %d censored, %d at the first step; median %s [q25 %s, q75 %s]; ' ...
                  'V50 %s +- %s V (95 %% %s..%s), w %s +- %s V (%s..%s), label %s'], name, F.n_sw, F.n, F.n_cens, ...
                 F.n_first, local_v(F.q50), local_v(F.q25), local_v(F.q75), local_g(F.V50, 4), local_g(F.V50_se, 4), ...
                 local_g(F.V50_ci(1), 3), local_g(F.V50_ci(2), 3), local_g(F.w, 4), local_g(F.w_se, 4), ...
                 local_g(F.w_ci(1), 3), local_g(F.w_ci(2), 3), F.label));
end

function [g, vr, r0, va, rb] = local_global(As)
% Global cycle index (runs in order), V_rd, R0, V_abr and the run boundaries.
n = cellfun(@(a) height(a.C), As(:));
g = (1:sum(n)).';
vr = cell2mat(cellfun(@(a) a.C.V_rd, As(:), 'UniformOutput', false));
r0 = cell2mat(cellfun(@(a) a.C.R0, As(:), 'UniformOutput', false));
va = cell2mat(cellfun(@(a) a.C.V_abr, As(:), 'UniformOutput', false));
rb = cumsum(n);
end

% ------------------------------------------------------------------------
function png = local_plot(As, runs, C, Vlist, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 520], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nR = numel(As);
cm = lines(max(nR, 2));
vv = linspace(Vlist(1) - 0.02, Vlist(end) + 0.02, 200);
ax = nexttile(tl);
hold(ax, 'on');
for r = 1:nR
    F = As{r}.Frd;
    stairs(ax, [Vlist(1) - 0.02, Vlist], [0, local_E(F, Vlist)], '-', 'Color', cm(r, :), 'LineWidth', 1.2, ...
           'DisplayName', char(sprintf('%s (%d of %d)', char(runs.tag(r)), F.n_sw, F.n)));
    if isfinite(F.V50) && isfinite(F.w)
        plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), '--', 'Color', cm(r, :), 'HandleVisibility', 'off');
    end
end
if isfinite(C.Fpool.V50) && isfinite(C.Fpool.w)
    plot(ax, vv, 1 ./ (1 + exp(-(vv - C.Fpool.V50) / C.Fpool.w)), 'k-', 'LineWidth', 1.5, ...
         'DisplayName', 'pooled fit');
end
hold(ax, 'off');
grid(ax, 'on');
xlim(ax, [vv(1) vv(end)]);
ylim(ax, [0 1]);
xlabel(ax, 'ramp step bias [V]');
ylabel(ax, 'fraction switched (read)');
legend(ax, 'Location', 'northwest', 'FontSize', 7);
title(ax, sprintf('read-based switching voltage; pooled V50 %s V, w %s V', local_g(C.Fpool.V50, 3), ...
                  local_g(C.Fpool.w, 3)));
ax = nexttile(tl);
[g, vr, r0, va, rb] = local_global(As);
yyaxis(ax, 'left');
plot(ax, g, vr, 'o-', 'DisplayName', 'V_{rd}');
hold(ax, 'on');
plot(ax, g, va, 's', 'DisplayName', 'V_{abr}');
hold(ax, 'off');
ylabel(ax, 'switching step bias [V]');
yyaxis(ax, 'right');
plot(ax, g, r0, '.-', 'DisplayName', 'R0');
ylabel(ax, 'R0 [\Omega]');
for r = 1:nR - 1
    xline(ax, rb(r) + 0.5, 'k:', 'HandleVisibility', 'off');
end
grid(ax, 'on');
xlabel(ax, 'cycle (all runs in order)');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('per cycle over %d runs (dotted: run boundaries)', nR));
ax = nexttile(tl);
hold(ax, 'on');
for r = 1:nR
    Q = local_curvemat(As{r}.curves, Vlist);
    md = NaN(1, numel(Vlist));
    q1 = md;
    q3 = md;
    for j = 1:numel(Vlist)
        pq = local_pct(Q(:, j), [25 50 75]);
        q1(j) = pq(1);
        md(j) = pq(2);
        q3(j) = pq(3);
    end
    errorbar(ax, Vlist + 0.002 * (r - (nR + 1) / 2), md, md - q1, q3 - md, 'o-', 'Color', cm(r, :), ...
             'MarkerSize', 3, 'DisplayName', char(runs.tag(r)));
end
yline(ax, As{1}.f_rd, 'k--', 'HandleVisibility', 'off');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'ramp step bias [V]');
ylabel(ax, 'read after the step / R0 (median, IQR)');
legend(ax, 'Location', 'southwest', 'FontSize', 7);
title(ax, 'read along the ramp per run');
title(tl, sprintf('Stage 8 run comparison: %s', strjoin(cellstr(runs.tag), ', ')), 'Interpreter', 'none');
png = fullfile(outDir, 'stage8_compare.png');
exportgraphics(fig, png, 'Resolution', 110);
end

function Q = local_curvemat(curves, Vlist)
% Cycles x steps matrix of read / R0 (NaN where a step is missing).
Q = NaN(numel(curves), numel(Vlist));
for i = 1:numel(curves)
    q = curves{i};
    if isempty(q); continue; end
    for j = 1:size(q, 1)
        k = find(abs(Vlist - q(j, 1)) < 1e-6, 1);
        if ~isempty(k); Q(i, k) = q(j, 2); end
    end
end
end

% ------------------------------------------------------------------------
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

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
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

function s = local_e(v)
if isfinite(v); s = sprintf('%.2g', v); else; s = 'NaN'; end
end

function [b, p] = local_trend(y, x)
% OLS slope of y on x and its two-sided p.
y = y(:);
x = x(:);
u = isfinite(y) & isfinite(x);
y = y(u);
x = x(u);
b = NaN;
p = NaN;
if numel(y) < 4 || max(x) - min(x) <= 0; return; end
X = [ones(numel(x), 1), x];
c = X \ y;
res = y - X * c;
df = numel(y) - 2;
Cv = (sum(res.^2) / df) * ((X.' * X) \ eye(2));
b = c(2);
se = sqrt(Cv(2, 2));
if se > 0; p = betainc(df / (df + (b / se)^2), df / 2, 0.5); end
end
