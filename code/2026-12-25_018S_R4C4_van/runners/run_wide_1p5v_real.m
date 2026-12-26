% run_wide_1p5v_real.m -- Post-edit dry-run + real Wide-Range +-1.50 V exploration on 4200A
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(W, 'code', 'runners'));
addpath(fullfile(W, 'code', 'analysis'));

fprintf('=== [0] Post-edit checkcode & test_dry_run ===\n');
cc1 = checkcode(which('device_018S_R4C4_smtj'));
cc2 = checkcode(fullfile(W, 'code', 'runners', 'smtj_wide_1p5v_plan.m'));
fprintf('checkcode: device=%d, wide_plan=%d\n', numel(cc1), numel(cc2));
assert(isempty(cc1) && isempty(cc2), 'wide_real:Checkcode');

okDry = test_dry_run();
assert(logical(okDry), 'wide_real:DryRun');

fprintf('\n=== [1] Real 4200A execution: s2_wide_1p5v (+-0.40 .. +-1.50 V, 12 Ohm..5 MOhm) ===\n');
plan = smtj_wide_1p5v_plan(struct('quick', false));
out = run_smtj(@device_018S_R4C4_smtj, 'real', plan, struct(), ...
    struct('analyzer', 'smtj_multistate_analyze', 'label', 'wide_explore'));

fprintf('WIDE_STATUS=%s | VERDICT=%s | REASON=%s\n', out.status, out.verdict, out.reason);
fprintf('WIDE_RUN_DIR=%s\n', out.run_dir);
fprintf('lock_present_after_wide=%d\n', exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);

if ~isempty(out.run_dir) && isfolder(out.run_dir)
    [~, rid] = fileparts(out.run_dir);
    wRes = fullfile(W, 'results', ['s2_wide_1p5v_' rid]);
    ana = smtj_multistate_analyze(out.run_dir, struct('out_dir', wRes, 'plots', true));
    fprintf('WORKSPACE_RESULTS_DIR=%s\n', wRes);

    % Also generate a log-scale wide-dynamic-range diagnostic plot
    T = readtable(fullfile(out.run_dir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
    f = figure('Visible', 'off', 'Position', [60 60 1320 780]);
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(tl);
    ok = isfinite(T.R_ohm) & (abs(T.V_set_V) >= 0.015) & (T.R_ohm > 0);
    semilogy(ax1, T.t_s(ok), abs(T.R_ohm(ok)), '.', 'MarkerSize', 6);
    hold(ax1, 'on');
    fRef = (T.seg_role == "ref_base") & (T.phase == "hold") & isfinite(T.R_ohm) & (T.R_ohm > 0);
    if any(fRef)
        semilogy(ax1, T.t_s(fRef), abs(T.R_ohm(fRef)), 'ro', 'MarkerSize', 5);
    end
    grid(ax1, 'on');
    xlabel(ax1, 'Time (s)');
    ylabel(ax1, '|R| (\Omega, log scale)');
    title(ax1, '(a) Full |R(t)| Trajectory (Blue: Bias Holds/Ramps, Red: -0.10 V Ref)');

    ax2 = nexttile(tl);
    if ~isempty(ana.holds)
        vb = [ana.holds.V_V];
        rm = [ana.holds.R_med_ohm];
        ms = [ana.holds.is_multistate];
        semilogy(ax2, vb(~ms), rm(~ms), 'bo', 'MarkerSize', 7, 'LineWidth', 1.2, 'DisplayName', 'Single-state');
        hold(ax2, 'on');
        if any(ms)
            semilogy(ax2, vb(ms), rm(ms), 'rs', 'MarkerSize', 9, 'LineWidth', 1.6, 'DisplayName', 'Multi-state');
        end
        legend(ax2, 'Location', 'best');
    end
    grid(ax2, 'on');
    xlabel(ax2, 'V_{bias} (V)');
    ylabel(ax2, 'Median |R| (\Omega, log scale)');
    title(ax2, '(b) Median Resistance vs Bias (\pm0.40 V .. \pm1.50 V)');

    ax3 = nexttile(tl);
    if any(fRef)
        uR = unique(T.seg_index(fRef), 'stable');
        rRef = zeros(numel(uR), 1);
        for j = 1:numel(uR)
            rRef(j) = median(abs(T.R_ohm(fRef & (T.seg_index == uR(j)))));
        end
        semilogy(ax3, 0:(numel(uR)-1), rRef, 'ro-', 'LineWidth', 1.2, 'MarkerFaceColor', [0.85 0.2 0.1]);
    end
    grid(ax3, 'on');
    xlabel(ax3, 'Step Checkpoint Index (0 = Init)');
    ylabel(ax3, 'R(-0.10 V) (\Omega, log scale)');
    title(ax3, '(c) Post-Step -0.10 V Reference Resistance Evolution');

    ax4 = nexttile(tl);
    okI = isfinite(T.I_A) & (abs(T.V_set_V) >= 0.015);
    semilogy(ax4, T.V_set_V(okI), max(abs(T.I_A(okI)), 1e-11), '.', 'MarkerSize', 6);
    grid(ax4, 'on');
    xlabel(ax4, 'V_{set} (V)');
    ylabel(ax4, '|I| (A, log scale)');
    title(ax4, '(d) Wide-Range |I| vs V_{set} Characteristic');

    title(tl, sprintf('018S R4C4 Wide-Range Exploration (+-1.50 V): %s', rid), 'Interpreter', 'none');
    exportgraphics(f, fullfile(wRes, 'wide_1p5v_diagnostic.png'), 'Resolution', 130);
    close(f);
end
