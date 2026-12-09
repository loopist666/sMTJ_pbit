function Q = s12w_pool(As, pDir)
%S12W_POOL  Stage 12 (multi-level write-verify): pool the run tags.
%
%   Q = S12W_POOL(As, pDir) takes the S12W_ANALYZE results of the run tags (in
%   order) and returns Q.lines (P12W BAND / SEP / SHIFT / LABEL) and Q.png
%   (stage12w_pool.png in pDir). Per band: ready k / n with a Wilson interval,
%   the written level (R_fin of ready writes) and the median V_last per tag; the
%   shift of V_last between the first and the last tag (mean difference of
%   the band-centred values, permutation p); the separation of neighbouring
%   levels over all tags; a loose label (rule of S12W_ANALYZE). MATLAB only.
if nargin < 2; pDir = ''; end
W = table();
tags = cell(1, numel(As));
for i = 1:numel(As)
    tags{i} = As{i}.tag;
    Wi = As{i}.W;
    Wi.itag = i * ones(height(Wi), 1);
    W = [W; Wi]; %#ok<AGROW>
end
B = As{1}.bands;
Vc = As{1}.Vc;
nB = size(B, 1);
nT = numel(As);
L = {};
r = W.outcome == "ready";
st = W.outcome ~= "not_run";
mu = NaN(1, nB); sd = NaN(1, nB); mn = NaN(1, nB); mx = NaN(1, nB); pr = NaN(1, nB); nn = zeros(1, nB);
for b = 1:nB
    s = st & W.band == b;
    k = nnz(s & r);
    nn(b) = nnz(s);
    [lo, hi] = local_wilson(k, nn(b));
    if nn(b) > 0; pr(b) = k / nn(b); end
    x = W.R_fin(s & r);
    x = x(isfinite(x));
    if ~isempty(x); mu(b) = mean(x); mn(b) = min(x); mx(b) = max(x); end
    if numel(x) >= 2; sd(b) = std(x); end
    vt = NaN(1, nT);
    for t = 1:nT
        v = W.V_last(s & r & W.itag == t);
        v = v(isfinite(v));
        if ~isempty(v); vt(t) = median(v); end
    end
    L{end + 1} = sprintf(['P12W BAND %d [%.2f, %.2f] Ohm: ready %d/%d (%.0f%%, CI %.0f..%.0f%%); level %s +- %s Ohm ' ...
                          '[%s..%s]; V_last median per tag %s V (Vc %.3f)'], b, B(b, 1), B(b, 2), k, nn(b), ...
                         100 * pr(b), 100 * lo, 100 * hi, local_g(mu(b), 4), local_g(sd(b), 2), local_g(mn(b), 4), ...
                         local_g(mx(b), 4), mat2str(round(vt, 3)), Vc(b)); %#ok<AGROW>
end
dp = NaN(1, max(nB - 1, 0));
for b = 1:nB - 1
    dp(b) = abs(mu(b) - mu(b + 1)) / sqrt((sd(b) ^ 2 + sd(b + 1) ^ 2) / 2);
    ov = mn(b) <= mx(b + 1) && mn(b + 1) <= mx(b);
    L{end + 1} = sprintf('P12W SEP bands %d/%d: levels %s / %s Ohm, d'' %s, ranges overlap %d', b, b + 1, ...
                         local_g(mu(b), 4), local_g(mu(b + 1), 4), local_g(dp(b), 3), ov); %#ok<AGROW>
end
if nT >= 2
    res = NaN(height(W), 1);
    for b = 1:nB
        s = r & W.band == b & isfinite(W.V_last);
        if any(s); res(s) = W.V_last(s) - median(W.V_last(s)); end
    end
    a1 = res(W.itag == 1 & isfinite(res));
    a2 = res(W.itag == nT & isfinite(res));
    [dm, p] = local_perm(a1, a2);
    L{end + 1} = sprintf(['P12W SHIFT V_last (band-centred) %s -> %s: %s mV (permutation p %s; n %d / %d); R0 median ' ...
                          '%s -> %s Ohm; R_std median %s -> %s Ohm'], tags{1}, tags{nT}, local_g(1e3 * dm, 3), ...
                         local_g(p, 2), numel(a1), numel(a2), local_g(local_med(W.R0(W.itag == 1)), 4), ...
                         local_g(local_med(W.R0(W.itag == nT)), 4), local_g(local_med(W.R_std(W.itag == 1)), 4), ...
                         local_g(local_med(W.R_std(W.itag == nT)), 4));
end
good = find(pr >= 0.6 & nn >= 3);
sepOK = true;
for k = 1:numel(good) - 1
    if good(k + 1) == good(k) + 1 && ~(dp(good(k)) >= 2); sepOK = false; end
end
if numel(good) >= 3 && sepOK
    lab = 'multi-level writable';
elseif numel(good) >= 2
    lab = 'partly writable';
else
    lab = 'not writable';
end
d2 = W.R_fin(r) - W.R_v(r);
d2 = d2(isfinite(d2));
if ~isempty(d2) && median(abs(d2)) > median(B(:, 2) - B(:, 1)) / 2
    lab = [lab ' + drifts out of the band in the read hold'];
end
L{end + 1} = sprintf('P12W LABEL %s over %d tags (%s); bands ready >= 60%%: %s; ready overall %d/%d', lab, nT, ...
                     strjoin(tags, ' '), mat2str(good), nnz(r & st), nnz(st));
Q = struct('lines', {L}, 'png', '', 'label', lab, 'W', W);
if isempty(pDir); return; end
if ~exist(pDir, 'dir'); mkdir(pDir); end
writetable(W, fullfile(pDir, 's12w_pool_writes.csv'));
try
    Q.png = local_plot(W, B, Vc, tags, lab, fullfile(pDir, 'stage12w_pool.png'));
catch ex
    Q.lines{end + 1} = ['P12W png failed: ' ex.message];
end
fid = fopen(fullfile(pDir, 's12w_pool_summary.txt'), 'w');
fprintf(fid, '%s\n', Q.lines{:});
fclose(fid);
end

function [dm, p] = local_perm(a, b)
% Difference of means b - a with a two-sided permutation p (2000, fixed seed).
dm = NaN; p = NaN;
if numel(a) < 2 || numel(b) < 2; return; end
dm = mean(b) - mean(a);
x = [a(:); b(:)];
na = numel(a);
rs = RandStream('mt19937ar', 'Seed', 13);
nP = 2000;
c = 0;
for i = 1:nP
    y = x(randperm(rs, numel(x)));
    if abs(mean(y(na + 1:end)) - mean(y(1:na))) >= abs(dm) - 1e-12; c = c + 1; end
end
p = (c + 1) / (nP + 1);
end

function [lo, hi] = local_wilson(k, n)
lo = NaN; hi = NaN;
if n <= 0; return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function m = local_med(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = median(x); end
end

function s = local_g(v, d)
if ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function png = local_plot(W, B, Vc, tags, lab, png)
% 2 x 2: levels per band and tag, V_last over all writes, steps, read hold drift.
nB = size(B, 1);
nT = numel(tags);
col = lines(max(nB, 1));
mk = {'o', 's', '^', 'd', 'v', 'p'};
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 12 pooled (%s): %s', strjoin(tags, ', '), lab), 'Interpreter', 'none');
r = W.outcome == "ready";
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nB
    patch(ax, [b - 0.4 b + 0.4 b + 0.4 b - 0.4], [B(b, 1) B(b, 1) B(b, 2) B(b, 2)], col(b, :), 'FaceAlpha', 0.15, ...
          'EdgeColor', 'none');
end
for t = 1:nT
    off = (t - (nT + 1) / 2) * 0.12;
    m = mk{1 + mod(t - 1, numel(mk))};
    k = W.itag == t;
    plot(ax, zeros(nnz(k), 1) + off, W.R_std(k), m, 'Color', [0.3 0.3 0.3]);
    plot(ax, (nB + 1) * ones(nnz(k), 1) + off, W.R0(k), m, 'Color', [0.6 0.6 0.6]);
    for b = 1:nB
        k2 = k & r & W.band == b;
        plot(ax, b * ones(nnz(k2), 1) + off, W.R_fin(k2), m, 'Color', col(b, :), 'MarkerFaceColor', col(b, :));
    end
end
xticks(ax, 0:nB + 1);
xticklabels(ax, [{'R_std'}, arrayfun(@(b) sprintf('band %d', b), 1:nB, 'UniformOutput', false), {'R0'}]);
ylabel(ax, 'R (\Omega)');
title(ax, '(a) levels: R_{fin} of ready writes per band, ends R_{std} and R0 (marker = tag)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
nw = 0;
for t = 1:nT
    k = find(W.itag == t);
    x = nw + W.w(k);
    for b = 1:nB
        s = W.band(k) == b & r(k);
        plot(ax, x(s), W.V_last(k(s)), mk{1 + mod(t - 1, numel(mk))}, 'Color', col(b, :), 'MarkerFaceColor', col(b, :));
        s = W.band(k) == b & ~r(k);
        plot(ax, x(s), W.V_last(k(s)), 'x', 'Color', col(b, :), 'MarkerSize', 9);
    end
    if ~isempty(k); nw = nw + max(W.w(k)); end
    xline(ax, nw + 0.5, ':');
end
for b = 1:nB; yline(ax, Vc(b), '--', 'Color', col(b, :)); end
xlabel(ax, 'write (tags in order)');
ylabel(ax, 'V_{last} (V)');
title(ax, '(b) last ladder bias per write (x: not ready / overshoot), Vc dashed');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nB
    x = W.n_steps(W.band == b & W.outcome ~= "not_run");
    if ~isempty(x); histogram(ax, x, 'BinMethod', 'integers', 'FaceColor', col(b, :), 'FaceAlpha', 0.5); end
end
xlabel(ax, 'ladder steps per write');
ylabel(ax, 'count');
title(ax, '(c) steps per write by band');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nB
    k = r & W.band == b;
    d = W.R_fin(k) - W.R_v(k);
    plot(ax, b + 0.15 * (rand(nnz(k), 1) - 0.5), d, 'o', 'Color', col(b, :), 'MarkerFaceColor', col(b, :));
    yline(ax, (B(b, 2) - B(b, 1)) / 2, ':', 'Color', col(b, :));
end
yline(ax, 0, 'k-');
xticks(ax, 1:nB);
xlabel(ax, 'band');
ylabel(ax, 'R_{fin} - R_v (\Omega)');
title(ax, '(d) change over the read hold after the write (dotted: half band)');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
