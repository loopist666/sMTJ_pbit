% plot_r4c5_holds.m -- agent scratch: R(t) of every survey_hi hold (real run
% 2026-12-08_191803), one tile per hold, with the reads before / after.
% Prints R at the start / end of each hold (median of the first / last 2 s).
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
rd = fullfile(K, 'users', 'zhengliang_lin', 'data', 'raw', '2026-12-08_191803_device_018S_R4C5_pbit_pbit_test');
T = readtable(fullfile(rd, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', 'TextType', 'string');
ok = T.instrument_status == "ok";
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
r = T.sample_kind == "read" & ok;
ids = unique(T.hold_index(b)).';
fig = figure('Visible', 'off', 'Position', [50 50 1800 1250]);
tl = tiledlayout(fig, 6, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, '018S R4C5 survey\_hi (real): R(t) per hold; dashed = read before / after (-10 mV)');
tr = T.timestamp_s(r); Rr = T.resistance_Ohm(r);
for h = ids
    s = b & T.hold_index == h;
    t = T.t_hold_s(s); R = T.resistance_Ohm(s); V = T.bias_V(find(s, 1));
    hit = T.compliance_hit(s) > 0;
    t0 = min(T.timestamp_s(s));
    jb = find(tr < t0, 1, 'last'); ja = find(tr > t0, 1, 'first');
    Rb = NaN; Ra = NaN;
    if ~isempty(jb); Rb = Rr(jb); end
    if ~isempty(ja); Ra = Rr(ja); end
    u0 = t <= min(t) + 2; u1 = t >= max(t) - 2;
    fprintf('HOLD %2d %+.2f V: n %3d, R start %.4g, end %.4g, min %.4g, max %.4g Ohm; read before %.4g, after %.4g Ohm; hits %d\n', ...
            h, V, numel(t), median(R(u0)), median(R(u1)), min(R), max(R), Rb, Ra, nnz(hit));
    ax = nexttile(tl);
    c = [0.85 0.1 0.1]; if V < 0; c = [0.1 0.2 0.85]; end
    plot(ax, t, R, '.', 'Color', c, 'MarkerSize', 4);
    hold(ax, 'on');
    if any(hit); plot(ax, t(hit), R(hit), 'k.', 'MarkerSize', 6); end
    yl = [min([R; Rb; Ra]) max([R; Rb; Ra])];
    if ~(yl(2) > yl(1)); yl = yl + [-1 1]; end
    ylim(ax, yl + [-0.05 0.05] * diff(yl));
    if isfinite(Rb); yline(ax, Rb, '--k'); end
    if isfinite(Ra); yline(ax, Ra, '--', 'Color', [0.2 0.6 0.2]); end
    title(ax, sprintf('#%d %+.2f V', h, V), 'FontSize', 8);
    set(ax, 'FontSize', 7); grid(ax, 'on');
end
out = fullfile(S, 'hw', 'r4c5_survey_hi_holds.png');
print(fig, out, '-dpng', '-r90');
close(fig);
fprintf('READS:');
fprintf(' %.4g', Rr);
fprintf('\nPLOT %s\n', out);
