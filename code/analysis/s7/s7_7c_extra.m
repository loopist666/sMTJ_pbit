function s7_7c_extra(runDir, holdsCsv, outDir)
% S7_7C_EXTRA  Offline extra analysis of Stage 7 7c (levels), finished runs only.
%   Levels per repetition, read-hold drift law (log-time vs linear), spikes.
H = readtable(holdsCsv, 'TextType', 'string');
D = readtable(fullfile(runDir, 'measurement_data.csv'), 'TextType', 'string');
if ~exist(outDir, 'dir'); mkdir(outDir); end
fid = fopen(fullfile(outDir, 's7_7c_extra.txt'), 'w');
c = onCleanup(@() fclose(fid));

att = H(H.role == "att", :);
lv = unique(att.x1);
nL = numel(lv);
M = nan(nL, 3);
S0 = nan(nL, 3);
local_pr(fid, 'LEVELS by repetition (read after writing, Ohm)\n');
for i = 1:nL
    a = sortrows(att(att.x1 == lv(i), :), 'cyc');
    n = min(3, height(a));
    M(i, 1:n) = a.R_post(1:n).';
    S0(i, 1:n) = a.R_pre(1:n).';
    local_pr(fid, '|V| %.2f: cyc [%s] start [%s] after [%s]\n', lv(i), ...
        num2str(a.cyc.'), num2str(a.R_pre.', '%.2f '), num2str(a.R_post.', '%.2f '));
end
m23 = mean(M(:, 2:3), 2);
s23 = std(M(:, 2:3), 0, 2);
dp = diff(m23) ./ sqrt((s23(1:end-1).^2 + s23(2:end).^2) / 2);
local_pr(fid, 'reps 2-3: mean [%s] Ohm, SD [%s], adjacent d'' [%s]\n', ...
    num2str(m23.', '%.1f '), num2str(s23.', '%.2f '), num2str(dp.', '%.1f '));
local_pr(fid, 'rep 1 minus mean(reps 2-3): [%s] Ohm\n', num2str((M(:, 1) - m23).', '%.1f '));
local_pr(fid, 'ratio after/start per level (mean of 3): [%s]\n', ...
    num2str(mean(M ./ S0, 2, 'omitnan').', '%.3f '));

rh = sortrows(H(H.role == "rhold", :), 'cyc');
nR = height(rh);
T = nan(nR, 9);
traces = cell(nR, 1);
local_pr(fid, '\nREAD HOLDS: y = R(t)/R(1 s) - 1, fit over t >= 1 s\n');
for k = 1:nR
    sel = D.phase_index == rh.phase_index(k) & D.sample_kind == "bias";
    t = D.t_hold_s(sel);
    R = D.resistance_Ohm(sel);
    ok = isfinite(t) & isfinite(R) & t > 0;
    t = t(ok);
    R = R(ok);
    R1 = median(R(t >= 0.8 & t <= 1.2));
    y = R / R1 - 1;
    f = t >= 1;
    X = [ones(sum(f), 1), log10(t(f))];
    b = X \ y(f);
    e1 = std(y(f) - X * b);
    X2 = [ones(sum(f), 1), t(f)];
    b2 = X2 \ y(f);
    e2 = std(y(f) - X2 * b2);
    R0 = median(R(t <= 0.5));
    Re = median(R(t >= t(end) - 2));
    R5 = median(R(abs(t - 5) <= 0.5));
    fr5 = (R5 - R0) / (Re - R0);
    r = R - movmedian(R, 11);
    rs = 1.4826 * median(abs(r - median(r)));
    up = sum(r > 6 * rs);
    dn = sum(r < -6 * rs);
    z = (r - mean(r)) / std(r);
    sk = mean(z .^ 3);
    T(k, :) = [rh.x1(k), R0, 100 * (Re / R0 - 1), 100 * b(2), 100 * e1, 100 * e2, 100 * fr5, up, dn];
    traces{k} = [t, R / R1];
    local_pr(fid, ['cyc %2d |V| %.2f: R0 %.2f, drift %+.2f %%, %.3f %%/decade (resid SD %.3f %%; linear-t resid SD %.3f %%), ' ...
        '5 s reached %.0f %% of the drift, spikes up %d down %d, skew %.2f\n'], ...
        rh.cyc(k), T(k, 1), T(k, 2), T(k, 3), T(k, 4), T(k, 5), T(k, 6), T(k, 7), up, dn, sk);
end
local_pr(fid, '\nper level (median over 3 holds): |V| | drift %% | %%/decade | log resid SD | lin resid SD | 5 s fraction %% | spikes up | down\n');
for i = 1:nL
    q = T(T(:, 1) == lv(i), :);
    local_pr(fid, '%.2f | %+.2f | %.3f | %.3f | %.3f | %.0f | %d | %d\n', lv(i), median(q(:, 3)), median(q(:, 4)), ...
        median(q(:, 5)), median(q(:, 6)), median(q(:, 7)), sum(q(:, 8)), sum(q(:, 9)));
end
local_pr(fid, 'all: log-t better than linear-t in %d of %d holds; spikes up %d, down %d\n', ...
    sum(T(:, 5) < T(:, 6)), nR, sum(T(:, 8)), sum(T(:, 9)));

fig = figure('Visible', 'off', 'Position', [50 50 1400 520]);
cm = lines(nL);
subplot(1, 2, 1);
hold on;
for k = 1:nR
    i = find(lv == T(k, 1), 1);
    semilogx(traces{k}(:, 1), traces{k}(:, 2), '-', 'Color', cm(i, :));
end
set(gca, 'XScale', 'log');
grid on;
xlabel('t in read hold [s] (log)');
ylabel('R(t) / R(1 s)');
title('7c read holds (-10 mV): drift vs log t');
hh = gobjects(nL, 1);
for i = 1:nL
    hh(i) = plot(nan, nan, '-', 'Color', cm(i, :), 'LineWidth', 1.5);
end
legend(hh, compose('%.2f V', lv), 'Location', 'northwest');
subplot(1, 2, 2);
hold on;
for j = 1:3
    plot(lv, M(:, j), 'o-', 'DisplayName', sprintf('rep %d', j));
end
errorbar(lv + 0.01, m23, s23, 'k.', 'DisplayName', 'reps 2-3 mean +- SD');
grid on;
xlabel('write |V| [V] (0: none)');
ylabel('read after writing [Ohm]');
title('7c levels by repetition');
legend('Location', 'northwest');
exportgraphics(fig, fullfile(outDir, 's7_7c_extra.png'), 'Resolution', 110);
close(fig);
end

function local_pr(fid, varargin)
s = char(sprintf(varargin{:}));
fprintf('%s', s);
fprintf(fid, '%s', s);
end
