function rep = pbit_report(runDir, outDir, opt)
%PBIT_REPORT  Plots and tables of one RUN_PBIT_TEST run (offline, instrument idle).
%
%   rep = PBIT_REPORT(runDir, outDir)
%   rep = PBIT_REPORT(runDir, outDir, opt)
%
%   Reads measurement_data.csv (and pbit_decisions.csv for the track plot and
%   the map rounds marked 'drift') of the run directory, which is never
%   changed, and writes into outDir (created when missing):
%       pbit_overview.png  R at bias (dots) and reads (circles) against time, and
%                          the applied voltage
%       pbit_PV.png        P_hiR against V: switching holds (grey o), holds
%                          that did not switch (light x: a two-level split of a
%                          drift, not a probability), the map rounds
%                          (colour, with the fit of each round), fit of all rounds
%       pbit_track.png     track phase: R, bias and window P_hiR against time
%       pbit_dwell.png     dwell-time CCDF of both states for up to four holds
%                          with the most complete dwells, with exp(-t / mean)
%       pbit_rates.png     switching rates against V (filled: Markov-corrected,
%                          open: raw counts)
%       pbit_report_holds.csv, pbit_report_rounds.csv, pbit_summary.txt
%   A plot without data is skipped; a failed plot is noted in the summary.
%
%   Every hold (the samples at bias of one hold_index with t_hold >= settle_s)
%   is analysed again with PBIT_LEVELS: first alone, then with the reference
%   levels = medians of the levels of the switching holds that had their own
%   levels, so that all holds use the same levels. The longest switching hold
%   is cross-checked with ANALYZE_IT_LEVELS (Gaussian mixture + HMM on |I|;
%   its P_high is the high-CURRENT fraction, about 1 - P_hiR).
%
%   opt fields: detector struct() (PBIT_LEVELS settings), settle_s 0.5,
%   title '' (default: the run id). Unknown field = error.
%
%   rep fields: lines (text lines, also in pbit_summary.txt; printed when no
%   output is requested), holds (table), rounds (struct array; drift = the
%   round was marked 'drift'), fit (PBIT_SIGMOID_FIT of the map holds outside
%   drift rounds), ref ([R_low R_high] or []), hmm (struct or []), files (cell).
%
%   See also RUN_PBIT_TEST, RUN_PBIT_PLAN, PBIT_LEVELS, PBIT_SIGMOID_FIT,
%   ANALYZE_IT_LEVELS.

narginchk(2, 3);
if nargin < 3 || isempty(opt); opt = struct(); end
o = local_opt(opt);
runDir = regexprep(char(runDir), '[\\/]+$', '');
outDir = char(outDir);
parts = regexp(runDir, '[\\/]', 'split');
runId = parts{end};
if isempty(o.title); o.title = runId; end
if ~isfolder(outDir); mkdir(outDir); end
rep = struct('lines', {{}}, 'holds', table(), 'rounds', struct([]), 'fit', [], ...
             'ref', [], 'hmm', [], 'files', {{}});
csv = fullfile(runDir, 'measurement_data.csv');
T = table();
if isfile(csv)
    T = readtable(csv, 'VariableNamingRule', 'preserve', 'TextType', 'string');
end
if height(T) == 0
    rep.lines = {sprintf('%s: no samples', runId)};
    rep.files = {local_write_lines(outDir, rep.lines)};
    if nargout == 0; fprintf('%s\n', rep.lines{:}); end
    return;
end

% ---- holds ---------------------------------------------------------------
b = T.sample_kind == "bias";
rd = T.sample_kind == "read";
hid = T.hold_index;
ids = unique(hid(b & hid > 0));
nh = numel(ids);
V = NaN(nh, 1); ph = NaN(nh, 1); rnd = NaN(nh, 1); t0 = NaN(nh, 1); dur = NaN(nh, 1);
ptype = strings(nh, 1);
tt = cell(nh, 1); RR = cell(nh, 1); II = cell(nh, 1);
for i = 1:nh
    m = find(b & hid == ids(i));
    j = m(1);
    V(i) = T.bias_V(j);
    ph(i) = T.phase_index(j);
    ptype(i) = T.phase_type(j);
    rnd(i) = T.round_index(j);
    t0(i) = T.timestamp_s(j) - T.t_hold_s(j);
    dur(i) = max(T.t_hold_s(m));
    s = m(T.t_hold_s(m) >= o.settle_s);
    tt{i} = T.t_hold_s(s);
    RR{i} = T.resistance_Ohm(s);
    II{i} = T.measured_current_A(s);
end
L0 = cell(nh, 1);
for i = 1:nh
    L0{i} = pbit_levels(RR{i}, tt{i}, o.detector);
end
good = false(nh, 1);
if nh > 0
    good = cellfun(@(q) q.switching && strcmp(q.levels_source, 'own'), L0);
end
ref = [];
if any(good)
    ref = [median(cellfun(@(q) q.R_low_Ohm, L0(good))), median(cellfun(@(q) q.R_high_Ohm, L0(good)))];
end
Ls = L0;
if ~isempty(ref)
    for i = 1:nh
        Ls{i} = pbit_levels(RR{i}, tt{i}, o.detector, ref);
    end
end
rep.ref = ref;
H = local_hold_table(ids, ph, ptype, rnd, V, t0, dur, Ls);
rep.holds = H;

% ---- map rounds: P_hiR(V) fits -------------------------------------------
rounds = struct('phase_index', {}, 'round_index', {}, 'n_holds', {}, 'n_switching', {}, ...
                'side', {}, 'V50_V', {}, 'w_V', {}, 'rmse', {}, 'ok', {}, 'drift', {});
F = pbit_sigmoid_fit([], []);
if nh > 0
    isMap = H.phase_type == "map" & H.n_points > 0;
    dr = local_drift_rounds(runDir);            % rounds RUN_PBIT_TEST marked 'drift'
    use = isMap;
    keys = unique([H.phase_index(isMap), H.round_index(isMap)], 'rows');
    for k = 1:size(keys, 1)
        m = isMap & H.phase_index == keys(k, 1) & H.round_index == keys(k, 2);
        isDr = any(dr(:, 1) == keys(k, 1) & dr(:, 2) == keys(k, 2));
        if isDr; use = use & ~m; end
        Fk = pbit_sigmoid_fit(H.bias_V(m), H.p_hiR(m), H.duration_s(m));
        rounds(end + 1) = struct('phase_index', keys(k, 1), 'round_index', keys(k, 2), ...
            'n_holds', nnz(m), 'n_switching', nnz(H.switching(m) > 0), 'side', Fk.side, ...
            'V50_V', Fk.V50_V, 'w_V', Fk.w_V, 'rmse', Fk.rmse, 'ok', Fk.ok, 'drift', isDr); %#ok<AGROW>
    end
    F = pbit_sigmoid_fit(H.bias_V(use), H.p_hiR(use), H.duration_s(use));
end
rep.rounds = rounds;
rep.fit = F;

% ---- text summary --------------------------------------------------------
txt = {sprintf('%s: %d samples (%d at bias, %d reads), %d holds, %.0f s', runId, height(T), ...
               nnz(b), nnz(rd), nh, max(T.timestamp_s))};
[pu, ia] = unique(T.phase_index, 'stable');
pn = arrayfun(@(k) sprintf('%d %s', pu(k), T.phase_type(ia(k))), (1:numel(pu)).', 'UniformOutput', false);
txt{end + 1} = ['phases: ' strjoin(pn.', ', ')];
if any(rd)
    Rr = T.resistance_Ohm(rd);
    txt{end + 1} = sprintf('reads at %+.2f V: first %.4g Ohm, last %.4g Ohm, range %.4g to %.4g Ohm (%d reads)', ...
        T.applied_voltage_V(find(rd, 1)), Rr(1), Rr(end), min(Rr), max(Rr), numel(Rr));
end
if isempty(ref)
    txt{end + 1} = 'levels: no switching hold with its own levels';
else
    txt{end + 1} = sprintf('levels (median of %d switching holds with own levels): R_low %.4g Ohm, R_high %.4g Ohm (ratio %.3f)', ...
        nnz(good), ref(1), ref(2), ref(2) / ref(1));
end
sw = false(nh, 1);
if nh > 0; sw = H.switching > 0; end
if any(sw)
    txt{end + 1} = sprintf('switching holds: %d of %d (bias %+.4f to %+.4f V)', nnz(sw), nh, ...
        min(H.bias_V(sw)), max(H.bias_V(sw)));
else
    txt{end + 1} = sprintf('switching holds: 0 of %d', nh);
end
for k = 1:numel(rounds)
    q = rounds(k);
    dTxt = '';
    if q.drift; dTxt = ' (drift: V50 moved during the round; not in the fit of all rounds)'; end
    txt{end + 1} = sprintf('map %d round %d: %s, V50 %.4f V, w %.3g V, rmse %.3g, %d/%d holds switching%s', ...
        q.phase_index, q.round_index, q.side, q.V50_V, q.w_V, q.rmse, q.n_switching, q.n_holds, dTxt); %#ok<AGROW>
end
if ~isempty(rounds)
    txt{end + 1} = sprintf('map, all rounds: %s, V50 %.4f V, w %.3g V (%d holds; %d drift round(s) left out)', ...
        F.side, F.V50_V, F.w_V, F.n, nnz([rounds.drift]));
    okR = [rounds.ok] & ~[rounds.drift];
    if nnz(okR) >= 2
        v50 = [rounds(okR).V50_V];
        txt{end + 1} = sprintf('V50 of the rounds: mean %.4f V, std %.2f mV, range %.2f mV (%d rounds)', ...
            mean(v50), 1e3 * std(v50), 1e3 * (max(v50) - min(v50)), numel(v50));
    end
end
ib = [];
if any(sw)
    [~, ib] = max(H.duration_s .* sw);
    q = Ls{ib};
    txt{end + 1} = sprintf(['longest switching hold #%d (%s, %+.4f V, %.0f s): P_hiR %.3f, %d transitions ' ...
        '(%d gradual), rates low->high %.3g Hz / high->low %.3g Hz (raw %.3g / %.3g), mean dwell low %.3g s (%d) / ' ...
        'high %.3g s (%d)'], H.hold_index(ib), H.phase_type(ib), H.bias_V(ib), H.duration_s(ib), q.p_hiR, ...
        q.n_trans, q.n_gradual, q.rate_LH_hz, q.rate_HL_hz, q.rate_LH_raw_hz, q.rate_HL_raw_hz, ...
        q.dwell_low_mean_s, q.n_dwell_low, q.dwell_high_mean_s, q.n_dwell_high);
elseif nh > 0
    [~, ib] = max(H.duration_s);
end
if ~isempty(ib)
    try
        a = analyze_it_levels(tt{ib}, II{ib}, struct('compliance_A', T.compliance_A(find(b, 1))));
        wn = strjoin(reshape(cellstr(a.warn), 1, []), ' | ');
        rep.hmm = struct('hold_index', H.hold_index(ib), 'K', a.K, 'P_high', a.P_high, ...
                         'rate_hz', a.rate_hz, 'dwell_mean_s', reshape(a.dwell_mean_s, 1, []), ...
                         'warn', wn);
        txt{end + 1} = sprintf(['HMM check (analyze_it_levels) on hold #%d: K = %d, P_high(|I|) = %.3f ' ...
            '(1 - P_hiR = %.3f), rate %.3g /s, mean dwells [%s] s %s'], H.hold_index(ib), a.K, a.P_high, ...
            1 - H.p_hiR(ib), a.rate_hz, num2str(reshape(a.dwell_mean_s, 1, []), '%.3g '), wn);
    catch ex
        txt{end + 1} = sprintf('HMM check failed: %s', ex.message);
    end
end
if nh > 0
    isTr = H.phase_type == "track";
    if any(isTr)
        vt = H.bias_V(isTr);
        txt{end + 1} = sprintf('track: %d holds, bias %+.4f -> %+.4f V (min %+.4f, max %+.4f), mean P_hiR %.3f over %.0f s', ...
            nnz(isTr), vt(1), vt(end), min(vt), max(vt), mean(H.p_hiR(isTr), 'omitnan'), sum(H.duration_s(isTr)));
    end
    for i = reshape(find(H.phase_type == "hold"), 1, [])
        txt{end + 1} = sprintf('hold #%d %+.4f V, %.0f s: P_hiR %.3f, %d transitions, rates %.3g / %.3g Hz', ...
            H.hold_index(i), H.bias_V(i), H.duration_s(i), H.p_hiR(i), H.n_trans(i), H.rate_LH_hz(i), ...
            H.rate_HL_hz(i)); %#ok<AGROW>
    end
end

% ---- files ---------------------------------------------------------------
files = {};
if nh > 0
    files{end + 1} = fullfile(outDir, 'pbit_report_holds.csv');
    writetable(H, files{end});
end
if ~isempty(rounds)
    files{end + 1} = fullfile(outDir, 'pbit_report_rounds.csv');
    writetable(struct2table(rounds, 'AsArray', true), files{end});
end
[files, txt] = local_try_plot(files, txt, 'overview', ...
    @() local_plot_overview(T, b, rd, o.title, fullfile(outDir, 'pbit_overview.png')));
if nh > 0
    [files, txt] = local_try_plot(files, txt, 'P(V)', ...
        @() local_plot_pv(H, rounds, F, o.title, fullfile(outDir, 'pbit_PV.png')));
    [files, txt] = local_try_plot(files, txt, 'track', ...
        @() local_plot_track(runDir, T, b, o.title, fullfile(outDir, 'pbit_track.png')));
    [files, txt] = local_try_plot(files, txt, 'dwell', ...
        @() local_plot_dwell(H, Ls, o.title, fullfile(outDir, 'pbit_dwell.png')));
    [files, txt] = local_try_plot(files, txt, 'rates', ...
        @() local_plot_rates(H, o.title, fullfile(outDir, 'pbit_rates.png')));
end
files{end + 1} = local_write_lines(outDir, txt);
rep.lines = txt;
rep.files = files;
if nargout == 0; fprintf('%s\n', txt{:}); end
end

% ========================================================================
function o = local_opt(opt)
o = struct('detector', struct(), 'settle_s', 0.5, 'title', '');
f = fieldnames(opt);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('pbit_report:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opt.(f{k});
end
end

function dr = local_drift_rounds(runDir)
% [phase_index round_index] of the map rounds that RUN_PBIT_TEST marked 'drift'
% in pbit_decisions.csv (none when the file or its columns are missing).
dr = zeros(0, 2);
dcsv = fullfile(runDir, 'pbit_decisions.csv');
if ~isfile(dcsv); return; end
try
    D = readtable(dcsv, 'VariableNamingRule', 'preserve', 'TextType', 'string');
catch
    return;
end
if height(D) == 0 || ~all(ismember({'action', 'phase_index', 'round_index'}, D.Properties.VariableNames))
    return;
end
k = reshape(string(D.action) == "drift", [], 1);
ph = reshape(double(D.phase_index), [], 1);
rn = reshape(double(D.round_index), [], 1);
% reshape after indexing: in a one-row table ph(false) is 0x0, not 0x1
dr = reshape(unique([reshape(ph(k), [], 1), reshape(rn(k), [], 1)], 'rows'), [], 2);
end

function H = local_hold_table(ids, ph, ptype, rnd, V, t0, dur, Ls)
% One row per hold with the PBIT_LEVELS results.
g = @(f) cellfun(@(q) double(q.(f)), Ls);
src = strings(numel(Ls), 1);
for i = 1:numel(Ls)
    src(i) = string(Ls{i}.levels_source);
end
H = table(ids, ph, ptype, rnd, V, t0, dur, g('n'), g('K'), src, g('R_low_Ohm'), g('R_high_Ohm'), ...
    g('sep_sigma'), g('p_hiR'), g('n_trans'), g('n_gradual'), g('rate_LH_hz'), g('rate_HL_hz'), ...
    g('rate_LH_raw_hz'), g('rate_HL_raw_hz'), g('dwell_low_mean_s'), g('dwell_high_mean_s'), ...
    g('n_dwell_low'), g('n_dwell_high'), g('frac_out'), g('switching'), 'VariableNames', ...
    {'hold_index', 'phase_index', 'phase_type', 'round_index', 'bias_V', 't_start_s', 'duration_s', ...
     'n_points', 'K', 'levels_source', 'R_low_Ohm', 'R_high_Ohm', 'sep_sigma', 'p_hiR', 'n_trans', ...
     'n_gradual', 'rate_LH_hz', 'rate_HL_hz', 'rate_LH_raw_hz', 'rate_HL_raw_hz', 'dwell_low_mean_s', ...
     'dwell_high_mean_s', 'n_dwell_low', 'n_dwell_high', 'frac_out', 'switching'});
end

function [files, txt] = local_try_plot(files, txt, name, fcn)
try
    f = fcn();
    if ~isempty(f); files{end + 1} = f; end
catch ex
    txt{end + 1} = sprintf('plot %s failed: %s', name, ex.message);
end
end

function [fig, c] = local_fig(w, h)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 w h]);
c = onCleanup(@() close(fig));
end

function local_logy(ax, R)
R = R(isfinite(R) & R > 0);
if ~isempty(R) && max(R) / min(R) > 3; set(ax, 'YScale', 'log'); end
end

function file = local_plot_overview(T, b, rd, ttl, file)
[fig, c] = local_fig(1200, 750); %#ok<ASGLU>
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl);
hold(ax1, 'on');
plot(ax1, T.timestamp_s(b), T.resistance_Ohm(b), '.', 'MarkerSize', 4, 'DisplayName', 'at bias');
if any(rd)
    plot(ax1, T.timestamp_s(rd), T.resistance_Ohm(rd), 'ko', 'MarkerFaceColor', 'y', 'DisplayName', 'read');
end
local_logy(ax1, T.resistance_Ohm(b));
ylabel(ax1, 'R (Ohm)', 'Interpreter', 'none');
grid(ax1, 'on');
legend(ax1, 'Location', 'best', 'Interpreter', 'none');
title(ax1, ttl, 'Interpreter', 'none');
ax2 = nexttile(tl);
stairs(ax2, T.timestamp_s, T.applied_voltage_V);
xlabel(ax2, 't (s)', 'Interpreter', 'none');
ylabel(ax2, 'V (V)', 'Interpreter', 'none');
grid(ax2, 'on');
linkaxes([ax1 ax2], 'x');
exportgraphics(fig, file, 'Resolution', 110);
end

function file = local_plot_pv(H, rounds, F, ttl, file)
ok = isfinite(H.p_hiR);
if ~any(ok); file = ''; return; end
sw = ok & H.switching > 0;
[fig, c] = local_fig(900, 650); %#ok<ASGLU>
ax = axes(fig);
hold(ax, 'on');
if any(sw)
    plot(ax, H.bias_V(sw), H.p_hiR(sw), 'o', 'Color', [0.45 0.45 0.45], 'DisplayName', 'switching holds');
end
if any(ok & ~sw)
    plot(ax, H.bias_V(ok & ~sw), H.p_hiR(ok & ~sw), 'x', 'Color', [0.7 0.7 0.7], ...
         'DisplayName', 'not switching (two-level split of a drift, not a probability)');
end
vb = H.bias_V(ok);
pad = max(0.005, 0.05 * (max(vb) - min(vb)));   % keeps the end points off the axes
vv = linspace(min(vb) - pad, max(vb) + pad, 300);
cols = lines(max(1, numel(rounds)));
for k = 1:numel(rounds)
    q = rounds(k);
    m = ok & H.phase_type == "map" & H.phase_index == q.phase_index & H.round_index == q.round_index;
    plot(ax, H.bias_V(m), H.p_hiR(m), 'o', 'MarkerFaceColor', cols(k, :), 'MarkerEdgeColor', 'k', ...
         'DisplayName', sprintf('map %d round %d', q.phase_index, q.round_index));
    if q.ok
        plot(ax, vv, 1 ./ (1 + exp(-(vv - q.V50_V) / q.w_V)), '-', 'Color', cols(k, :), ...
             'HandleVisibility', 'off');
    end
end
if F.ok
    plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50_V) / F.w_V)), 'k-', 'LineWidth', 1.5, ...
         'DisplayName', sprintf('all rounds: V50 %.4f V, w %.3g V', F.V50_V, F.w_V));
end
xlim(ax, [min(vb) - pad, max(vb) + pad]);
ylim(ax, [-0.05 1.05]);
grid(ax, 'on');
xlabel(ax, 'V (V)', 'Interpreter', 'none');
ylabel(ax, 'P_hiR (time fraction in the high-R state)', 'Interpreter', 'none');
legend(ax, 'Location', 'best', 'Interpreter', 'none');
title(ax, ttl, 'Interpreter', 'none');
exportgraphics(fig, file, 'Resolution', 110);
end

function file = local_plot_track(runDir, T, b, ttl, file)
m = b & T.phase_type == "track";
if ~any(m); file = ''; return; end
D = table();
dcsv = fullfile(runDir, 'pbit_decisions.csv');
if isfile(dcsv)
    try
        D = readtable(dcsv, 'VariableNamingRule', 'preserve', 'TextType', 'string');
    catch
        D = table();
    end
end
hasP = height(D) > 0 && all(ismember({'phase_type', 'p_hiR', 'timestamp_s'}, D.Properties.VariableNames));
[fig, c] = local_fig(1200, 850); %#ok<ASGLU>
tl = tiledlayout(fig, 2 + double(hasP), 1, 'TileSpacing', 'compact');
ax1 = nexttile(tl);
plot(ax1, T.timestamp_s(m), T.resistance_Ohm(m), '.', 'MarkerSize', 4);
local_logy(ax1, T.resistance_Ohm(m));
ylabel(ax1, 'R (Ohm)', 'Interpreter', 'none');
grid(ax1, 'on');
title(ax1, [ttl '  track'], 'Interpreter', 'none');
ax2 = nexttile(tl);
stairs(ax2, T.timestamp_s(m), T.bias_V(m));
ylabel(ax2, 'bias (V)', 'Interpreter', 'none');
grid(ax2, 'on');
axs = [ax1 ax2];
if hasP
    k = D.phase_type == "track" & isfinite(D.p_hiR);
    ax3 = nexttile(tl);
    plot(ax3, D.timestamp_s(k), D.p_hiR(k), 'o-');
    yline(ax3, 0.5, 'k--');
    ylim(ax3, [-0.05 1.05]);
    ylabel(ax3, 'window P_hiR', 'Interpreter', 'none');
    grid(ax3, 'on');
    axs(end + 1) = ax3;
end
xlabel(axs(end), 't (s)', 'Interpreter', 'none');
linkaxes(axs, 'x');
exportgraphics(fig, file, 'Resolution', 110);
end

function file = local_plot_dwell(H, Ls, ttl, file)
nd = max(H.n_dwell_low, H.n_dwell_high);
cand = find(H.switching > 0 & nd >= 10);
if isempty(cand); file = ''; return; end
[~, ord] = sort(nd(cand), 'descend');
cand = cand(ord(1:min(4, numel(ord))));
[fig, c] = local_fig(1100, 800); %#ok<ASGLU>
tl = tiledlayout(fig, 'flow', 'TileSpacing', 'compact');
title(tl, [ttl '  dwell times'], 'Interpreter', 'none');
col = [0 0.35 0.8; 0.85 0.2 0.1];
nm = {'low R', 'high R'};
for i = reshape(cand, 1, [])
    ax = nexttile(tl);
    hold(ax, 'on');
    dd = {Ls{i}.dwell_low_s, Ls{i}.dwell_high_s};
    for s = 1:2
        d = sort(dd{s}(:));
        n = numel(d);
        if n < 10; continue; end
        stairs(ax, d, (n:-1:1).' / n, 'Color', col(s, :), ...
               'DisplayName', sprintf('%s: %d dwells, mean %.3g s', nm{s}, n, mean(d)));
        x = linspace(0, max(d), 100);
        plot(ax, x, exp(-x / mean(d)), '--', 'Color', col(s, :), 'HandleVisibility', 'off');
    end
    set(ax, 'YScale', 'log');
    grid(ax, 'on');
    xlabel(ax, 'dwell (s)', 'Interpreter', 'none');
    ylabel(ax, 'P(dwell > t)', 'Interpreter', 'none');
    legend(ax, 'Location', 'best', 'Interpreter', 'none');
    title(ax, sprintf('hold #%d %s %+.4f V', H.hold_index(i), H.phase_type(i), H.bias_V(i)), ...
          'Interpreter', 'none');
end
exportgraphics(fig, file, 'Resolution', 110);
end

function file = local_plot_rates(H, ttl, file)
sw = H.switching > 0;
if ~any(sw); file = ''; return; end
[fig, c] = local_fig(900, 650); %#ok<ASGLU>
ax = axes(fig);
hold(ax, 'on');
v = H.bias_V(sw);
plot(ax, v, H.rate_LH_hz(sw), 'o', 'Color', [0 0.35 0.8], 'MarkerFaceColor', [0 0.35 0.8], ...
     'DisplayName', 'low->high R, corrected');
plot(ax, v, H.rate_HL_hz(sw), 's', 'Color', [0.85 0.2 0.1], 'MarkerFaceColor', [0.85 0.2 0.1], ...
     'DisplayName', 'high->low R, corrected');
plot(ax, v, H.rate_LH_raw_hz(sw), 'o', 'Color', [0 0.35 0.8], 'DisplayName', 'low->high R, raw');
plot(ax, v, H.rate_HL_raw_hz(sw), 's', 'Color', [0.85 0.2 0.1], 'DisplayName', 'high->low R, raw');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'V (V)', 'Interpreter', 'none');
ylabel(ax, 'rate (1/s)', 'Interpreter', 'none');
legend(ax, 'Location', 'best', 'Interpreter', 'none');
title(ax, [ttl '  switching rates'], 'Interpreter', 'none');
exportgraphics(fig, file, 'Resolution', 110);
end

function f = local_write_lines(outDir, txt)
f = fullfile(outDir, 'pbit_summary.txt');
fid = fopen(f, 'w');
if fid < 0; f = ''; return; end
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', txt{:});
end
