% s2_wide_zoom_inspect.m -- Offline detailed table & 4-panel zoom for s2_wide_1p5v
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
cd(K);
setup_paths('zhengliang_lin');

cc = checkcode(which('device_018S_R4C4_smtj'));
dev = device_018S_R4C4_smtj();
fprintf('Gate check: checkcode=%d, comp_gate=%d, lim_gate=%d, lock=%d\n', ...
    numel(cc), dev.safety.compliance_confirmed, dev.safety.limits_confirmed, ...
    exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);

rd = 'C:\Agent_assist_project\4200_agent_assisted_testing\users\zhengliang_lin\data\raw\2026-12-25_021822_device_018S_R4C4_smtj_smtj_s2_wide_1p5v';
T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');

fprintf('\n=== Segment-by-Segment Summary ===\n');
uSeg = unique(T.seg_index(isfinite(T.seg_index)), 'stable');
for k = 1:numel(uSeg)
    s = uSeg(k);
    m = (T.seg_index == s) & (T.phase == "hold") & isfinite(T.R_ohm);
    if ~any(m); continue; end
    lab = char(T.seg_label(find(m, 1, 'first')));
    rol = char(T.seg_role(find(m, 1, 'first')));
    vv  = median(T.V_set_V(m));
    rv  = abs(T.R_ohm(m));
    iv  = T.I_A(m);
    fprintf('Seg %2d %-22s (%-8s, %+.2f V): n=%3d | R_start=%10.4g, R_med=%10.4g, R_min=%10.4g, R_max=%10.4g, R_end=%10.4g | I_max=%.4g A | hits=%d\n', ...
        s, lab, rol, vv, numel(rv), rv(1), median(rv), min(rv), max(rv), rv(end), max(abs(iv)), sum(T.compliance_hit(m)));
end

outDir = fullfile(W, 'results', 's2_wide_1p5v_2026-12-25_021822_device_018S_R4C4_smtj_smtj_s2_wide_1p5v');
pngZoom = fullfile(outDir, 's2_wide_zoom.png');
f = figure('Visible', 'off', 'Position', [60 60 1320 780]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Seg 13 (+0.80 V): Jump out of HR (~190 kOhm -> ~48 Ohm)
ax1 = nexttile(tl);
m13 = (T.seg_index == 13) & isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.05);
semilogy(ax1, T.t_seg_s(m13), abs(T.R_ohm(m13)), 'b.-', 'LineWidth', 1.1, 'MarkerSize', 7);
grid(ax1, 'on');
xlabel(ax1, 'Segment Time t_{seg} (s)');
ylabel(ax1, '|R| (\Omega, log scale)');
title(ax1, '(a) +0.80 V: Jump Out of HR (~180 k\Omega \rightarrow 47.9 \Omega)');

% (b) Seg 17 (+1.00 V): Low-R discrete multi-state switching (44.0 <-> 47.5 Ohm)
ax2 = nexttile(tl);
m17 = (T.seg_index == 17) & (T.phase == "hold") & isfinite(T.R_ohm);
plot(ax2, T.t_seg_s(m17), abs(T.R_ohm(m17)), 'k.-', 'LineWidth', 1.0, 'MarkerSize', 7);
hold(ax2, 'on');
yline(ax2, 44.03, 'b--', '44.03 \Omega');
yline(ax2, 47.47, 'r--', '47.47 \Omega');
grid(ax2, 'on');
xlabel(ax2, 'Hold Time t_{seg} (s)');
ylabel(ax2, '|R| (\Omega)');
title(ax2, '(b) +1.00 V Hold: Discrete Switching (44.0 \Omega \leftrightarrow 47.5 \Omega)');

% (c) Seg 19 (-1.15 V): Low-R / Mid-R dynamics
ax3 = nexttile(tl);
m19 = (T.seg_index == 19) & isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.05);
semilogy(ax3, T.t_seg_s(m19), abs(T.R_ohm(m19)), 'm.-', 'LineWidth', 1.1, 'MarkerSize', 7);
grid(ax3, 'on');
xlabel(ax3, 'Segment Time t_{seg} (s)');
ylabel(ax3, '|R| (\Omega, log scale)');
title(ax3, '(c) -1.15 V Ramp & Hold: 25.7 \Omega \rightarrow 1.6 k\Omega RESET');

% (d) Seg 23 (-1.30 V): Multi-decade hopping & final rupture to GOhm
ax4 = nexttile(tl);
m23 = (T.seg_index == 23) & isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.05);
semilogy(ax4, T.t_seg_s(m23), max(abs(T.R_ohm(m23)), 1), 'r.-', 'LineWidth', 1.1, 'MarkerSize', 7);
grid(ax4, 'on');
xlabel(ax4, 'Segment Time t_{seg} (s)');
ylabel(ax4, '|R| (\Omega, log scale)');
title(ax4, '(d) -1.30 V: 23.2 \Omega \leftrightarrow 145 k\Omega \leftrightarrow 708 k\Omega \rightarrow G\Omega Open');

title(tl, '018S R4C4 Key Switching Events (+0.80 V .. -1.30 V, 2026-12-25 02:18)', 'Interpreter', 'none');
exportgraphics(f, pngZoom, 'Resolution', 130);
close(f);
fprintf('Saved zoomed figure: %s\n', pngZoom);
