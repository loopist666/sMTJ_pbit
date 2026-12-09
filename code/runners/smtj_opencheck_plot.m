function smtj_opencheck_plot(out, pngPath, titleTxt)
%SMTJ_OPENCHECK_PLOT  |I| and |R| versus bias for an SMTJ_OPENCHECK result.
if nargin < 3; titleTxt = '018S R4C4 open check, compliance 1 mA'; end
rows = out.rows;
ph = {rows.phase};
V = [rows.V_set_V];
I = [rows.I_A];
st = strcmp(ph, 'step');
fz = strcmp(ph, 'zero');
ff = strcmp(ph, 'final');
f = figure('Visible', 'off', 'Position', [100 100 1100 450]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');
ax = nexttile(tl);
hold(ax, 'on');
vv = linspace(-1, 1, 401);
vv(abs(vv) < 0.005) = NaN;
fill(ax, [vv(isfinite(vv)) fliplr(vv(isfinite(vv)))], ...
    [abs(vv(isfinite(vv))) / 20, fliplr(abs(vv(isfinite(vv))) / 40)], [0.85 0.92 1], ...
    'EdgeColor', 'none', 'DisplayName', 'expected 20-40 \Omega (repo)');
yline(ax, 1e-3, 'k--', 'DisplayName', 'compliance 1 mA');
semilogy(ax, V(st), max(abs(I(st)), 1e-13), 'o', 'Color', [0.85 0.2 0.1], 'DisplayName', 'ladder readings');
semilogy(ax, V(fz) + 0.004 * randn(1, nnz(fz)), max(abs(I(fz)), 1e-13), '.', 'Color', [0.4 0.4 0.4], ...
    'MarkerSize', 10, 'DisplayName', 'readings at 0 V');
if any(ff)
    semilogy(ax, V(ff), max(abs(I(ff)), 1e-13), 's', 'Color', [0.1 0.5 0.1], 'DisplayName', 'final -10 mV');
end
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'V_{set} (V)');
ylabel(ax, '|I| (A)');
legend(ax, 'Location', 'southwest');
title(ax, '|I| vs bias');
ax2 = nexttile(tl);
hold(ax2, 'on');
ok = (st | ff) & isfinite(I) & I ~= 0;
R = V(ok) ./ I(ok);
semilogy(ax2, V(ok), abs(R), 'o', 'Color', [0.2 0.3 0.8], 'DisplayName', '|V/I|');
yline(ax2, 30, 'b:', 'DisplayName', '30 \Omega (repo, -1 V)');
set(ax2, 'YScale', 'log');
grid(ax2, 'on');
xlabel(ax2, 'V_{set} (V)');
ylabel(ax2, '|R| = |V/I| (\Omega)');
legend(ax2, 'Location', 'best');
title(ax2, '|R| vs bias');
title(tl, titleTxt, 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 110);
close(f);
fprintf('OPENCHECK plot: %s\n', pngPath);
end
