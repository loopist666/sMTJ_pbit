% s2a_zoom_inspect.m -- Offline detailed trace inspection & zoomed figure for S2a run
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
cd(K);
setup_paths('zhengliang_lin');

cc = checkcode(which('device_018S_R4C4_smtj'));
dev = device_018S_R4C4_smtj();
fprintf('Gate check: checkcode=%d, comp_gate=%d, lim_gate=%d, lock=%d\n', ...
    numel(cc), dev.safety.compliance_confirmed, dev.safety.limits_confirmed, ...
    exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);

rd = 'C:\Agent_assist_project\4200_agent_assisted_testing\users\zhengliang_lin\data\raw\2026-12-25_013853_device_018S_R4C4_smtj_smtj_s2a_sweep_low';
T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');

fprintf('\n=== All segments summary (including ref_base and ramps) ===\n');
uSeg = unique(T.seg_index(isfinite(T.seg_index)), 'stable');
for k = 1:numel(uSeg)
    s = uSeg(k);
    m = (T.seg_index == s);
    mh = m & (T.phase == "hold");
    mr = m & (T.phase == "ramp");
    lab = char(T.seg_label(find(m, 1, 'first')));
    rol = char(T.seg_role(find(m, 1, 'first')));
    if any(mh)
        rv = abs(T.R_ohm(mh));
        vv = median(T.V_set_V(mh));
        % Also run pbit_levels with min_rel_step = 0.015
        lv = pbit_levels(rv, T.t_seg_s(mh), struct('min_rel_step', 0.015));
        fprintf('Seg %2d %-22s (%-8s, %+.3f V): n=%3d | R_start=%.4g, R_med=%.4g, R_min=%.4g, R_max=%.4g, R_end=%.4g | modes=%d %s, switch=%d, step=%.1f%%, n_trans=%d (grad=%d), p_hiR=%.3f\n', ...
            s, lab, rol, vv, numel(rv), rv(1), median(rv), min(rv), max(rv), rv(end), ...
            lv.n_modes, mat2str(round(lv.mode_Ohm, 2)), lv.switching, 100*lv.rel_step, lv.n_trans, lv.n_gradual, lv.p_hiR);
    end
    if any(mr) && s >= 17
        fprintf('  Ramp of seg %d (%s):\n', s, lab);
        idxR = find(mr);
        for j = 1:numel(idxR)
            r = idxR(j);
            fprintf('    t=%.2f s | V=%+.3f V | I=%+.4g A | R=%.4g Ohm | hit=%d\n', ...
                T.t_s(r), T.V_set_V(r), T.I_A(r), T.R_ohm(r), T.compliance_hit(r));
        end
    end
end

% Generate high-clarity 4-panel zoomed diagnostic plot
outDir = fullfile(W, 'results', 's2a_sweep_low_2026-12-25_013853_device_018S_R4C4_smtj_smtj_s2a_sweep_low');
pngZoom = fullfile(outDir, 's2a_regime_zoom.png');
f = figure('Visible', 'off', 'Position', [60 60 1300 780]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel 1: Log-scale |R(t)| across entire S2a run showing 3 distinct regimes (~38 Ohm -> ~260 Ohm -> ~212 kOhm)
ax1 = nexttile(tl);
ok = isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.01);
semilogy(ax1, T.t_s(ok), abs(T.R_ohm(ok)), '.', 'MarkerSize', 6);
hold(ax1, 'on');
fRef = (T.seg_role == "ref_base") & (T.phase == "hold");
semilogy(ax1, T.t_s(fRef), abs(T.R_ohm(fRef)), 'ro', 'MarkerSize', 4, 'DisplayName', '-0.05 V ref\_base');
grid(ax1, 'on');
xlabel(ax1, 'Time (s)');
ylabel(ax1, '|R| (\Omega, log scale)');
title(ax1, '(a) Full S2a Trajectory: 38 \Omega \rightarrow 210-310 \Omega \rightarrow 212 k\Omega');
legend(ax1, {'Active Bias Holds/Ramps', '-0.05 V Baseline Checks'}, 'Location', 'northwest');

% Panel 2: Zoom on +-0.25 V and +-0.30 V holds (onset of low-R fluctuations)
ax2 = nexttile(tl);
hold(ax2, 'on');
segLow = [10 12 14 16];
labsLow = {'-0.25 V', '+0.25 V', '-0.30 V', '+0.30 V'};
for j = 1:numel(segLow)
    m = (T.seg_index == segLow(j)) & (T.phase == "hold");
    plot(ax2, T.t_seg_s(m), abs(T.R_ohm(m)), '.-', 'DisplayName', labsLow{j});
end
grid(ax2, 'on');
xlabel(ax2, 'Hold Time t_{seg} (s)');
ylabel(ax2, '|R| (\Omega)');
title(ax2, '(b) Low-R Fluctuation Onset at \pm0.25 V & \pm0.30 V');
legend(ax2, 'Location', 'best');

% Panel 3: Zoom on -0.400 V hold (seg 18: 209 Ohm <-> 306 Ohm switching)
ax3 = nexttile(tl);
m18 = (T.seg_index == 18) & (T.phase == "hold");
plot(ax3, T.t_seg_s(m18), abs(T.R_ohm(m18)), 'k.-', 'LineWidth', 1.0, 'MarkerSize', 7);
hold(ax3, 'on');
yline(ax3, 209.3, 'b--', '209.3 \Omega (State 1)');
yline(ax3, 306.0, 'r--', '306.0 \Omega (State 2)');
grid(ax3, 'on');
xlabel(ax3, 'Hold Time t_{seg} (s)');
ylabel(ax3, '|R| (\Omega)');
title(ax3, '(c) -0.400 V Hold: Intermediate Regime (209 \Omega \leftrightarrow 306 \Omega)');

% Panel 4: Zoom on +0.400 V ramp & hold (seg 20: transition into ~212 kOhm HR tunnel state)
ax4 = nexttile(tl);
m20 = (T.seg_index == 20) & isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.04);
semilogy(ax4, T.t_seg_s(m20), abs(T.R_ohm(m20)), 'm.-', 'LineWidth', 1.2, 'MarkerSize', 8);
grid(ax4, 'on');
xlabel(ax4, 'Segment Time t_{seg} (s)');
ylabel(ax4, '|R| (\Omega, log scale)');
title(ax4, '(d) +0.400 V Ramp & Hold: Transition to 212 k\Omega HR State');

title(tl, '018S R4C4 S2a Incremental Sweep Diagnostic (2026-12-25 01:38)', 'Interpreter', 'none');
exportgraphics(f, pngZoom, 'Resolution', 130);
close(f);
fprintf('Saved zoomed figure: %s\n', pngZoom);
