function A = s7_analyze(runDir, M, outDir)
%S7_ANALYZE  Offline analysis of one stage 7 run of the R4C5 campaign (no instrument).
%   A = S7_ANALYZE(runDir, M, outDir) reads runDir/measurement_data.csv and M,
%   the run description of pbit_r4c5_stage7.m (the second output of its
%   local_plan, or the JSON copy decoded with jsondecode): tag, kind, lo / hi /
%   rec_hi and roles / blk / cyc / x1 / x2 per plan phase. One row per hold
%   (hold phases and prepare steps): bias, R at bias at the start / end
%   (medians of the first / last 3 valid samples), the reads just before /
%   after (R_pre / R_post) and the role / block / cycle / x1 / x2 of its plan
%   phase. Then, by M.kind:
%     train     reads after SET / RESET per block and cycle; stationary
%               statistics (cycles >= 6); RESET side (Vr) and SET side (Vs)
%               comparisons; repeat blocks against their first block
%     levels    read after writing per level (adjacent d'); read holds:
%               drift, detrended noise, lag-1, steps (RTN check)
%     duration  RESET ratio per (|V|, d); log ratio per doubling of d; R at
%               bias kinetics
%     stair     per (loop, segment, V): step ratios, cumulative index, final
%               R; back segments; loop 2 against loop 1; read holds
%   Exploration (loose labels only). Base MATLAB only. With outDir:
%   s7_holds.csv, s7_summary.txt and <tag>_stage7.png are written there.
%   A fields: lines, summary (cells of char), png (char; '' without outDir or
%   after a plot error), H (table).
if nargin < 3; outDir = ''; end
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
[H, tr] = local_holds(T);
H = local_map(H, M);
A = struct('lines', {{}}, 'summary', {{}}, 'png', '', 'H', H);
[A.lines, A.summary] = local_general(T, H, M);
tl = [];
fig = [];
if ~isempty(outDir)
    fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    try
        local_plot_reads(nexttile(tl), T, H);
    catch ex
        A.lines{end + 1} = ['reads plot failed: ' ex.message];
    end
end
switch char(M.kind)
    case 'train'
        [l2, s2] = local_train(H, tl);
    case 'levels'
        [l2, s2] = local_levels(H, tr, tl);
    case 'duration'
        [l2, s2] = local_duration(H, tr, tl);
    case 'stair'
        [l2, s2] = local_stair(H, tr, tl);
    otherwise
        l2 = {sprintf('unknown kind %s', char(M.kind))};
        s2 = l2;
end
A.lines = [A.lines, l2];
A.summary = [A.summary, s2];
if ~isempty(outDir)
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    writetable(H, fullfile(outDir, 's7_holds.csv'));
    try
        title(tl, sprintf('Stage 7 %s (%s): %s', char(M.tag), char(M.kind), local_runname(runDir)), ...
              'Interpreter', 'none');
        A.png = fullfile(outDir, sprintf('%s_stage7.png', char(M.tag)));
        exportgraphics(fig, A.png, 'Resolution', 110);
    catch ex
        A.lines{end + 1} = ['png failed: ' ex.message];
        A.png = '';
    end
    close(fig);
    fid = fopen(fullfile(outDir, 's7_summary.txt'), 'w');
    fprintf(fid, '%s\n', A.lines{:});
    fclose(fid);
end
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples; tr{k} = [t_hold, R] of the
% valid samples of hold k (finite, R > 0, no compliance hit), sorted by t.
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
ids = unique(T.hold_index(b));
n = numel(ids);
z = NaN(n, 1);
H = table(ids(:), z, strings(n, 1), z, z, z, z, z, z, z, z, z, z, 'VariableNames', ...
          {'hold_index', 'phase_index', 'ptype', 'bias_V', 't0', 't1', 'n', 'n_hits', 'Rb0', 'Rb1', ...
           'R_pre', 'R_post', 'Imax_mA'});
tr = cell(n, 1);
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0 & T.compliance_hit == 0;
[tR, is] = sort(T.timestamp_s(rd));
vR = R(rd);
vR = vR(is);
for k = 1:n
    s = find(b & T.hold_index == ids(k));
    H.phase_index(k) = T.phase_index(s(1));
    H.ptype(k) = T.phase_type(s(1));
    H.bias_V(k) = round(T.bias_V(s(1)), 3);
    ts = T.timestamp_s(s);
    H.t0(k) = min(ts);
    H.t1(k) = max(ts);
    H.n(k) = numel(s);
    c = T.compliance_hit(s) > 0;
    H.n_hits(k) = nnz(c);
    H.Imax_mA(k) = 1e3 * max(abs(T.measured_current_A(s)));
    th = T.t_hold_s(s);
    r = R(s);
    u = isfinite(r) & r > 0 & ~c & isfinite(th);
    [th, i2] = sort(th(u));
    r = r(u);
    r = r(i2);
    tr{k} = [th, r];
    if ~isempty(r)
        m = min(3, numel(r));
        H.Rb0(k) = median(r(1:m));
        H.Rb1(k) = median(r(end - m + 1:end));
    end
    j = find(tR < H.t0(k), 1, 'last');
    if ~isempty(j); H.R_pre(k) = vR(j); end
    j = find(tR > H.t1(k), 1, 'first');
    if ~isempty(j); H.R_post(k) = vR(j); end
end
H.ratio = H.R_post ./ H.R_pre;
end

function H = local_map(H, M)
% Role / block / cycle / x1 / x2 of the plan phase of every hold.
n = height(H);
H.role = strings(n, 1);
H.blk = NaN(n, 1);
H.cyc = NaN(n, 1);
H.x1 = NaN(n, 1);
H.x2 = NaN(n, 1);
ro = cellstr(M.roles);
bl = local_num(M.blk);
cy = local_num(M.cyc);
v1 = local_num(M.x1);
v2 = local_num(M.x2);
nP = min([numel(ro), numel(bl), numel(cy), numel(v1), numel(v2)]);
for k = 1:n
    p = H.phase_index(k);
    if isfinite(p) && p >= 1 && p <= nP
        H.role(k) = string(ro{p});
        H.blk(k) = bl(p);
        H.cyc(k) = cy(p);
        H.x1(k) = v1(p);
        H.x2(k) = v2(p);
    end
end
end

function v = local_num(x)
% Numeric column from a numeric array or a jsondecode cell (null -> NaN).
if iscell(x)
    v = NaN(numel(x), 1);
    for k = 1:numel(x)
        if ~isempty(x{k}); v(k) = double(x{k}); end
    end
else
    v = double(x(:));
end
end

function [L, S] = local_general(T, H, M)
% Counts, currents, first / last read; per prepare role: acted phases, steps,
% reads after the last step inside the band, the bias of the last step.
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
Rr = R(rd);
I = abs(T.measured_current_A(ok));
I = I(isfinite(I));
L = {sprintf(['GEN %s (%s): %d holds (%d hold phases, %d prepare steps), %d reads, %d samples not ok, ' ...
              '%d compliance hits, max |I| %.1f mA, last sample at %.0f s'], char(M.tag), char(M.kind), ...
             height(H), sum(H.ptype == "hold"), sum(H.ptype == "prepare"), numel(Rr), sum(~ok), ...
             sum(T.compliance_hit > 0), 1e3 * max([I; 0]), max([T.timestamp_s; 0]))};
if ~isempty(Rr)
    L{end + 1} = sprintf('GEN reads: first %.2f Ohm, last %.2f Ohm, range %.2f..%.2f Ohm', Rr(1), Rr(end), ...
                         min(Rr), max(Rr));
end
ro = cellstr(M.roles);
nm = {'rec', 'set', 'fix', 'set2'};
for i = 1:numel(nm)
    nPl = sum(strcmp(ro, nm{i}));
    if nPl == 0; continue; end
    k = find(H.role == nm{i});
    ph = unique(H.phase_index(k));
    fin = NaN(numel(ph), 1);
    vl = NaN(numel(ph), 1);
    for j = 1:numel(ph)
        kk = k(H.phase_index(k) == ph(j));
        fin(j) = H.R_post(kk(end));
        vl(j) = H.bias_V(kk(end));
    end
    switch nm{i}
        case 'fix'
            inb = fin >= M.lo;
            bnd = sprintf('>= %g', M.lo);
        case 'rec'
            inb = fin <= M.rec_hi;
            bnd = sprintf('<= %g', M.rec_hi);
        otherwise
            inb = fin <= M.hi;
            bnd = sprintf('<= %g', M.hi);
    end
    uv = unique(vl);
    cnt = arrayfun(@(a) sum(vl == a), uv);
    if isempty(uv)
        bstr = 'none';
    else
        bstr = strjoin(arrayfun(@(a, c) sprintf('%+.2f V x%d', a, c), uv(:).', cnt(:).', ...
                                'UniformOutput', false), ', ');
    end
    L{end + 1} = sprintf(['PREP %s: %d in plan, %d acted (%d steps), read after the last step %s Ohm: %d of %d, ' ...
                          'median %.2f Ohm; last-step bias %s'], nm{i}, nPl, numel(ph), numel(k), bnd, sum(inb), ...
                         numel(ph), median(fin, 'omitnan'), bstr); %#ok<AGROW>
end
S = L;
end

function local_plot_reads(ax, T, H)
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
semilogy(ax, T.timestamp_s(rd) / 60, R(rd), '.', 'Color', [0.3 0.3 0.3], 'MarkerSize', 5);
hold(ax, 'on');
k = H.ptype == "hold" & abs(H.bias_V) > 0.05;
semilogy(ax, H.t1(k) / 60, H.Rb1(k), '.', 'Color', [0.85 0.4 0.1], 'MarkerSize', 4);
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'time [min]');
ylabel(ax, 'R [\Omega]');
legend(ax, {'reads (-10 mV)', 'R at bias, end of hold'}, 'Location', 'best', 'FontSize', 7);
title(ax, 'all reads');
end

% ------------------------------------------------------------------------
function [L, S] = local_train(H, tl)
% 7d: reads after the trainS (+Vs) and trainR (-Vr) holds per block / cycle.
L = {};
S = {};
iS = find(H.role == "trainS");
iR = find(H.role == "trainR");
if isempty(iS) || isempty(iR)
    L = {'TRAIN no train holds'};
    S = L;
    return;
end
iSR = [iS; iR];
nb = max(H.blk(iSR));
nc = max(H.cyc(iSR));
RS = NaN(nb, nc);
RR = RS;
VS = NaN(nb, 1);
VR = VS;
for k = iSR.'
    VS(H.blk(k)) = H.x1(k);
    VR(H.blk(k)) = H.x2(k);
end
for k = iS.'
    RS(H.blk(k), H.cyc(k)) = H.R_post(k);
end
for k = iR.'
    RR(H.blk(k), H.cyc(k)) = H.R_post(k);
end
c0 = min(6, nc);
st = c0:nc;
mR = NaN(nb, 1);
sR = mR;
mS = mR;
sS = mR;
for b = 1:nb
    r = RR(b, st);
    s = RS(b, st);
    mR(b) = mean(r, 'omitnan');
    sR(b) = std(r, 'omitnan');
    mS(b) = mean(s, 'omitnan');
    sS(b) = std(s, 'omitnan');
    [tb, tp] = local_trend(log(r(:)), st(:));
    rat = RR(b, st) ./ RS(b, st);
    L{end + 1} = sprintf(['TRAIN block %d (+%.2f / -%.2f V): cycles %d-%d after RESET %.2f +- %.2f Ohm (CV %.2f %%, ' ...
                          'lag-1 %.2f, trend %+.3f %%/cycle p %.2g), after SET %.2f +- %.2f Ohm (CV %.2f %%), ' ...
                          'RESET ratio median %.3f; cycles 1-%d after RESET %s Ohm'], b, VS(b), VR(b), c0, nc, ...
                         mR(b), sR(b), 100 * sR(b) / mR(b), local_lag1(r), 100 * tb, tp, mS(b), sS(b), ...
                         100 * sS(b) / mS(b), median(rat, 'omitnan'), c0 - 1, ...
                         mat2str(round(RR(b, 1:c0 - 1), 1))); %#ok<AGROW>
end
S{end + 1} = sprintf(['TRAIN stationary per block (+Vs/-Vr %s): after RESET %s Ohm (CV %% %s), after SET %s Ohm ' ...
                      '(CV %% %s)'], strjoin(arrayfun(@(a, c) sprintf('%.2f/%.2f', a, c), VS.', VR.', ...
                                                      'UniformOutput', false), ' '), ...
                     mat2str(round(mR.', 2)), mat2str(round(100 * sR.' ./ mR.', 2)), mat2str(round(mS.', 2)), ...
                     mat2str(round(100 * sS.' ./ mS.', 2)));
first = true(nb, 1);
for b = 2:nb
    first(b) = ~any(abs(VS(1:b - 1) - VS(b)) < 1e-6 & abs(VR(1:b - 1) - VR(b)) < 1e-6);
end
g = find(first & abs(VS - VS(1)) < 1e-6);
if numel(g) >= 2
    [vr, is] = sort(VR(g));
    g = g(is);
    dps = NaN(1, numel(g) - 1);
    for j = 1:numel(g) - 1
        dps(j) = local_cmp(RR(g(j), st), RR(g(j + 1), st));
    end
    mono = all(diff(mR(g)) > 0);
    if mono && all(dps >= 2)
        lab = 'programmable';
    elseif mono && any(dps >= 1)
        lab = 'partly programmable';
    else
        lab = 'not programmable';
    end
    S{end + 1} = sprintf(['TRAIN RESET side (+%.2f V): -Vr %s V -> after RESET %s Ohm, adjacent d'' %s, ' ...
                          'monotonic %d -> %s'], VS(1), mat2str(vr.'), mat2str(round(mR(g).', 2)), ...
                         mat2str(round(dps, 2)), mono, lab);
end
for b = find(first & abs(VR - VR(1)) < 1e-6 & abs(VS - VS(1)) >= 1e-6).'
    [dS, pS, rS] = local_cmp(RS(1, st), RS(b, st));
    [dR, pR, rR] = local_cmp(RR(1, st), RR(b, st));
    S{end + 1} = sprintf(['TRAIN SET side: +%.2f vs +%.2f V (-%.2f V): after SET %+.1f %% (d'' %.2f, p %.2g), ' ...
                          'after RESET %+.1f %% (d'' %.2f, p %.2g)'], VS(b), VS(1), VR(1), 100 * rS, dS, pS, ...
                         100 * rR, dR, pR); %#ok<AGROW>
end
for b = find(~first).'
    f = find(abs(VS - VS(b)) < 1e-6 & abs(VR - VR(b)) < 1e-6, 1);
    [dR, pR, rR] = local_cmp(RR(f, st), RR(b, st));
    [dS, pS, rS] = local_cmp(RS(f, st), RS(b, st));
    if abs(rR) <= 0.05 && abs(rS) <= 0.05
        lab = 'reproducible (within 5 %)';
    else
        lab = 'shifted';
    end
    S{end + 1} = sprintf(['TRAIN repeat: block %d vs block %d (+%.2f / -%.2f V): after RESET %+.1f %% (d'' %.2f, ' ...
                          'p %.2g), after SET %+.1f %% (d'' %.2f, p %.2g) -> %s'], b, f, VS(b), VR(b), 100 * rR, ...
                         dR, pR, 100 * rS, dS, pS, lab); %#ok<AGROW>
end
L = [L, S];
if ~isempty(tl)
    try
        local_plot_train(tl, H, iSR, RS, RR, VS, VR, mR, sR, mS, sS, st);
    catch ex
        L{end + 1} = ['train plot failed: ' ex.message];
    end
end
end

function local_plot_train(tl, H, iSR, RS, RR, VS, VR, mR, sR, mS, sS, st)
nb = size(RR, 1);
nc = size(RR, 2);
col = lines(max(nb, 1));
o = sort(iSR);
isR = H.role(o) == "trainR";
x = (1:numel(o)).';
ax = nexttile(tl);
semilogy(ax, x(~isR), H.R_post(o(~isR)), '.', 'Color', [0 0.45 0.74], 'MarkerSize', 7);
hold(ax, 'on');
semilogy(ax, x(isR), H.R_post(o(isR)), '.', 'Color', [0.85 0.33 0.1], 'MarkerSize', 7);
bl = H.blk(o);
for b = 2:nb
    j = find(bl == b, 1);
    if ~isempty(j); xline(ax, j - 0.5, ':k', 'HandleVisibility', 'off'); end
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'train hold #');
ylabel(ax, 'read after the hold [\Omega]');
legend(ax, {'after +Vs', 'after -Vr'}, 'Location', 'best', 'FontSize', 7);
title(ax, 'train sequence (dotted: block edges)');
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nb
    plot(ax, 1:nc, RR(b, :), '-o', 'Color', col(b, :), 'MarkerSize', 3, 'DisplayName', ...
         sprintf('%d: +%.2f/-%.2f', b, VS(b), VR(b)));
    plot(ax, 1:nc, RS(b, :), '--', 'Color', col(b, :), 'HandleVisibility', 'off');
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'cycle');
ylabel(ax, 'read [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'per cycle (o after RESET, -- after SET)');
ax = nexttile(tl);
errorbar(ax, (1:nb).' - 0.08, mR, sR, 'o', 'Color', [0.85 0.33 0.1], 'MarkerFaceColor', [0.85 0.33 0.1]);
hold(ax, 'on');
errorbar(ax, (1:nb).' + 0.08, mS, sS, 's', 'Color', [0 0.45 0.74], 'MarkerFaceColor', [0 0.45 0.74]);
hold(ax, 'off');
set(ax, 'XTick', 1:nb, 'XTickLabel', arrayfun(@(a, c) sprintf('%.2f/%.2f', a, c), VS.', VR.', ...
                                               'UniformOutput', false), 'XLim', [0.5, nb + 0.5]);
grid(ax, 'on');
xlabel(ax, 'block (+Vs / -Vr [V])');
ylabel(ax, 'stationary read [\Omega]');
legend(ax, {'after RESET', 'after SET'}, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('stationary mean +- SD (cycles %d-%d)', st(1), st(end)));
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nb
    r = RR(b, st);
    r = r(isfinite(r));
    s = RS(b, st);
    s = s(isfinite(s));
    if numel(r) >= 2
        histogram(ax, r, 'DisplayStyle', 'stairs', 'EdgeColor', col(b, :), 'LineWidth', 1.2, ...
                  'DisplayName', sprintf('%d', b));
    end
    if numel(s) >= 2
        histogram(ax, s, 'DisplayStyle', 'stairs', 'EdgeColor', col(b, :), 'LineStyle', '--', ...
                  'HandleVisibility', 'off');
    end
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'stationary read [\Omega]');
ylabel(ax, 'count');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'distributions (solid after RESET, -- after SET)');
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nb
    plot(ax, 1:nc, RR(b, :) ./ RS(b, :), '-o', 'Color', col(b, :), 'MarkerSize', 3, 'DisplayName', ...
         sprintf('%d', b));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'cycle');
ylabel(ax, 'RESET ratio (after -Vr / after +Vs)');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'RESET ratio per cycle');
end

% ------------------------------------------------------------------------
function [L, S] = local_levels(H, tr, tl)
% 7c: read after writing per level; the read holds after writing.
L = {};
S = {};
iA = find(H.role == "att");
iH = find(H.role == "rhold");
if isempty(iA)
    L = {'LEVELS no write holds'};
    S = L;
    return;
end
lev = unique(H.x1(iA));
lev = lev(isfinite(lev));
nL = numel(lev);
mu = NaN(nL, 1);
sd = mu;
for i = 1:nL
    k = iA(abs(H.x1(iA) - lev(i)) < 1e-6);
    w = H.R_post(k);
    mu(i) = mean(w, 'omitnan');
    sd(i) = std(w, 'omitnan');
    L{end + 1} = sprintf(['LEVELS |V| %.2f: n %d, read after writing %s Ohm (mean %.2f +- %.2f, CV %.2f %%), ' ...
                          'start (after SET-verify 2) %.2f +- %.2f Ohm, R at bias end %.2f Ohm'], lev(i), numel(k), ...
                         mat2str(round(w.', 2)), mu(i), sd(i), 100 * sd(i) / mu(i), mean(H.R_pre(k), 'omitnan'), ...
                         std(H.R_pre(k), 'omitnan'), mean(H.Rb1(k), 'omitnan')); %#ok<AGROW>
end
dpr = diff(mu) ./ sqrt((sd(1:end - 1).^2 + sd(2:end).^2) / 2);
S{end + 1} = sprintf(['LEVELS |V| %s -> read after writing %s Ohm (SD %s); adjacent d'' %s; d'' >= 3: %d of %d; ' ...
                      'monotonic %d'], mat2str(lev.'), mat2str(round(mu.', 1)), mat2str(round(sd.', 2)), ...
                     mat2str(round(dpr.', 1)), sum(dpr >= 3), numel(dpr), all(diff(mu) > 0));
Q = local_rh_all(tr, iH);
ret = H.R_post(iH) ./ H.R_pre(iH);
lvH = H.x1(iH);
for i = 1:nL
    m = abs(lvH - lev(i)) < 1e-6;
    if ~any(m); continue; end
    L{end + 1} = sprintf(['RHOLD |V| %.2f: n %d, drift %+.3f %% (SD %.3f) over %.0f s, detrended noise %.4f %%, ' ...
                          'lag-1 %.2f, max step %.3f %%, holds with steps %d, read after / before %.4f'], lev(i), ...
                         sum(m), mean(Q.drift(m), 'omitnan'), std(Q.drift(m), 'omitnan'), ...
                         median(Q.dur(m), 'omitnan'), median(Q.noise(m), 'omitnan'), ...
                         median(Q.lag1(m), 'omitnan'), max(Q.step(m)), sum(Q.nstep(m) > 0), ...
                         mean(ret(m), 'omitnan')); %#ok<AGROW>
end
if ~isempty(iH)
    S{end + 1} = sprintf(['RHOLD all (%d read holds): drift median %+.3f %% (range %+.3f..%+.3f), detrended noise ' ...
                          'median %.4f %%, lag-1 median %.2f, holds with steps %d, read after / before median %.4f'], ...
                         numel(iH), median(Q.drift, 'omitnan'), min(Q.drift), max(Q.drift), ...
                         median(Q.noise, 'omitnan'), median(Q.lag1, 'omitnan'), sum(Q.nstep > 0), ...
                         median(ret, 'omitnan'));
end
L = [L, S];
if ~isempty(tl)
    try
        local_plot_levels(tl, H, tr, iA, iH, lev, mu, sd, Q);
    catch ex
        L{end + 1} = ['levels plot failed: ' ex.message];
    end
end
end

function local_plot_levels(tl, H, tr, iA, iH, lev, mu, sd, Q)
nL = numel(lev);
col = lines(max(nL, 1));
ax = nexttile(tl);
hold(ax, 'on');
shown = false(nL, 1);
for j = 1:numel(iH)
    q = tr{iH(j)};
    i = find(abs(lev - H.x1(iH(j))) < 1e-6, 1);
    if isempty(i) || size(q, 1) < 3; continue; end
    hv = 'off';
    if ~shown(i)
        hv = 'on';
        shown(i) = true;
    end
    plot(ax, q(:, 1), q(:, 2) / median(q(1:3, 2)), '-', 'Color', col(i, :), 'DisplayName', ...
         sprintf('%.2f V', lev(i)), 'HandleVisibility', hv);
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in read hold [s]');
ylabel(ax, 'R(t) / R(0)');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'read holds (-10 mV) after writing');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:nL
    k = iA(abs(H.x1(iA) - lev(i)) < 1e-6);
    plot(ax, lev(i) + linspace(-0.006, 0.006, numel(k)), H.R_post(k), 'o', 'Color', col(i, :), ...
         'HandleVisibility', 'off');
end
errorbar(ax, lev, mu, sd, 'k-', 'LineWidth', 1.2, 'DisplayName', 'mean +- SD');
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'write |V| [V] (0: none)');
ylabel(ax, 'read after writing [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'levels');
ax = nexttile(tl);
lvH = H.x1(iH);
plot(ax, lvH, Q.drift, 'o', 'Color', [0.2 0.2 0.6]);
grid(ax, 'on');
xlabel(ax, 'level |V| [V]');
ylabel(ax, 'drift over the read hold [%]');
title(ax, 'retention (read hold)');
ax = nexttile(tl);
plot(ax, lvH - 0.005, Q.noise, 'o', lvH + 0.005, Q.step, 'x');
grid(ax, 'on');
set(ax, 'YScale', 'log');
xlabel(ax, 'level |V| [V]');
ylabel(ax, '[%]');
legend(ax, {'detrended noise (SD)', 'max step'}, 'Location', 'best', 'FontSize', 7);
title(ax, 'read noise / RTN check');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:nL
    k = iA(abs(H.x1(iA) - lev(i)) < 1e-6);
    plot(ax, H.cyc(k), H.R_post(k), 'o-', 'Color', col(i, :), 'DisplayName', sprintf('%.2f V', lev(i)));
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'cycle');
ylabel(ax, 'read after writing [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'levels over the run');
end

% ------------------------------------------------------------------------
function [L, S] = local_duration(H, tr, tl)
% 7b: RESET ratio R_post / R_pre per (|V|, d); R at bias kinetics.
L = {};
S = {};
iA = find(H.role == "att");
if isempty(iA)
    L = {'DUR no write holds'};
    S = L;
    return;
end
Vs = unique(H.x1(iA));
Vs = Vs(isfinite(Vs));
ds = unique(H.x2(iA));
ds = ds(isfinite(ds));
lr = log(H.ratio);
bk = H.Rb1 ./ H.Rb0;
for i = 1:numel(Vs)
    mi = NaN(1, numel(ds));
    for j = 1:numel(ds)
        k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6 & abs(H.x2(iA) - ds(j)) < 1e-6);
        mi(j) = mean(lr(k), 'omitnan');
        L{end + 1} = sprintf(['DUR |V| %.2f, %g s: n %d, ratios %s, mean ratio %.4f (log SD %.4f), start %.2f Ohm, ' ...
                              'R at bias end / start %.4f'], Vs(i), ds(j), numel(k), ...
                             mat2str(round(H.ratio(k).', 3)), exp(mi(j)), std(lr(k), 'omitnan'), ...
                             mean(H.R_pre(k), 'omitnan'), mean(bk(k), 'omitnan')); %#ok<AGROW>
    end
    k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6);
    [b2, p2, se2] = local_trend(lr(k), log2(H.x2(k)));
    fr = mi(1) / mi(end);
    if ~(p2 < 0.05) || fr >= 0.8
        lab = 'saturating (little time dependence)';
    elseif b2 > 0 && fr < 0.6
        lab = 'time-cumulative';
    else
        lab = 'partly time-dependent';
    end
    S{end + 1} = sprintf(['DUR |V| %.2f: d %s s -> mean ratio %s; log ratio per doubling of d %+.4f +- %.4f ' ...
                          '(p %.2g); %g s gives %.0f %% of the %g s log change -> %s'], Vs(i), mat2str(ds.'), ...
                         mat2str(round(exp(mi), 4)), b2, se2, p2, ds(1), 100 * fr, ds(end), lab); %#ok<AGROW>
end
L = [L, S];
if ~isempty(tl)
    try
        local_plot_duration(tl, H, tr, iA, Vs, ds);
    catch ex
        L{end + 1} = ['duration plot failed: ' ex.message];
    end
end
end

function local_plot_duration(tl, H, tr, iA, Vs, ds)
col = lines(max(numel(Vs), 1));
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(Vs)
    k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6);
    plot(ax, H.x2(k) .* (1 + 0.03 * (i - 1.5)), H.ratio(k), 'o', 'Color', col(i, :), 'HandleVisibility', 'off');
    m = arrayfun(@(d) exp(mean(log(H.ratio(k(abs(H.x2(k) - d) < 1e-6))), 'omitnan')), ds);
    plot(ax, ds, m, '-', 'Color', col(i, :), 'LineWidth', 1.3, 'DisplayName', sprintf('-%.2f V', Vs(i)));
end
hold(ax, 'off');
set(ax, 'XScale', 'log', 'XTick', ds(:).', 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'RESET hold d [s]');
ylabel(ax, 'R_{post} / R_{pre}');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'RESET ratio vs duration');
ax = nexttile(tl);
hold(ax, 'on');
shown = false(numel(Vs), 1);
for k = iA(abs(H.x2(iA) - ds(end)) < 1e-6).'
    i = find(abs(Vs - H.x1(k)) < 1e-6, 1);
    q = tr{k};
    if isempty(i) || size(q, 1) < 3; continue; end
    hv = 'off';
    if ~shown(i)
        hv = 'on';
        shown(i) = true;
    end
    plot(ax, q(:, 1), q(:, 2) / median(q(1:3, 2)), '-', 'Color', col(i, :), 'DisplayName', ...
         sprintf('-%.2f V', Vs(i)), 'HandleVisibility', hv);
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in hold [s]');
ylabel(ax, 'R at bias / start');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('R at bias in the %g s holds', ds(end)));
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(Vs)
    k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6);
    plot(ax, H.x2(k) .* (1 + 0.03 * (i - 1.5)), H.Rb1(k) ./ H.Rb0(k), 'o', 'Color', col(i, :), ...
         'DisplayName', sprintf('-%.2f V', Vs(i)));
end
hold(ax, 'off');
set(ax, 'XScale', 'log', 'XTick', ds(:).');
grid(ax, 'on');
xlabel(ax, 'RESET hold d [s]');
ylabel(ax, 'R at bias, end / start');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'R at bias change in the hold');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(Vs)
    k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6);
    plot(ax, H.cyc(k), H.R_pre(k), 's', 'Color', col(i, :), 'HandleVisibility', 'off');
    plot(ax, H.cyc(k), H.R_post(k), 'o', 'Color', col(i, :), 'MarkerFaceColor', col(i, :), 'DisplayName', ...
         sprintf('after -%.2f V', Vs(i)));
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'cycle');
ylabel(ax, 'read [\Omega] (squares: start)');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'start and result over the run');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(Vs)
    k = iA(abs(H.x1(iA) - Vs(i)) < 1e-6);
    scatter(ax, H.R_pre(k), H.R_post(k), 18 + 6 * log2(H.x2(k)), col(i, :), 'filled', 'DisplayName', ...
            sprintf('-%.2f V', Vs(i)));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'R_{pre} [\Omega]');
ylabel(ax, 'R_{post} [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'one-step map (marker size: d)');
end

% ------------------------------------------------------------------------
function [L, S] = local_stair(H, tr, tl)
% 7a: staircase holds per (loop, segment, V); read holds.
L = {};
S = {};
iS = find(H.role == "stair");
iH = find(H.role == "rhold");
if isempty(iS)
    L = {'STAIR no staircase holds'};
    S = L;
    return;
end
seg = {'RESET up', 'RESET back', 'SET up', 'SET back'};
key = [H.blk(iS), H.x2(iS), round(H.x1(iS), 3)];
uk = unique(key, 'rows', 'stable');
nK = size(uk, 1);
r0 = NaN(nK, 1);
fin = r0;
lr1 = r0;
lrr = r0;
ci = r0;
for j = 1:nK
    k = iS(all(abs(key - uk(j, :)) < 1e-9, 2));
    lr = log(H.ratio(k));
    r0(j) = H.R_pre(k(1));
    fin(j) = H.R_post(k(end));
    lr1(j) = lr(1);
    if numel(lr) >= 2; lrr(j) = mean(lr(2:end), 'omitnan'); end
    if abs(lr1(j)) > log(1.02); ci(j) = lrr(j) / lr1(j); end
    L{end + 1} = sprintf(['STAIR loop %d %s %+.2f V: start %.2f Ohm, step ratios %s, final %.2f Ohm, R at bias end ' ...
                          '%s Ohm, cumulative index %.2f'], uk(j, 1), seg{uk(j, 2)}, uk(j, 3), r0(j), ...
                         mat2str(round(exp(lr(:).'), 3)), fin(j), mat2str(round(H.Rb1(k).', 1)), ci(j)); %#ok<AGROW>
end
loops = unique(uk(:, 1)).';
for lp = loops
    for g = 1:4
        j = find(uk(:, 1) == lp & uk(:, 2) == g);
        if isempty(j); continue; end
        chg = 100 * (fin(j(end)) / r0(j(1)) - 1);
        S{end + 1} = sprintf(['STAIR loop %d %s: V %s -> final %s Ohm; first-step ratio %s; mean later step %s; ' ...
                              'cumulative index median %.2f; segment change %+.1f %%%s'], lp, seg{g}, ...
                             mat2str(uk(j, 3).'), mat2str(round(fin(j).', 1)), mat2str(round(exp(lr1(j)).', 3)), ...
                             mat2str(round(exp(lrr(j)).', 3)), median(ci(j), 'omitnan'), chg, ...
                             local_backlab(g, chg)); %#ok<AGROW>
    end
end
if numel(loops) >= 2
    ja = find(uk(:, 1) == loops(1));
    jb = find(uk(:, 1) == loops(2));
    [tf, loc] = ismember(uk(jb, 2:3), uk(ja, 2:3), 'rows');
    jb = jb(tf);
    ja = ja(loc(tf));
    q = fin(jb) ./ fin(ja);
    u = isfinite(q);
    if any(u)
        rr = NaN;
        if sum(u) >= 3
            c = corrcoef(log(fin(ja(u))), log(fin(jb(u))));
            rr = c(1, 2);
        end
        if all(abs(q(u) - 1) <= 0.05)
            lab = 'reproducible (all within 5 %)';
        elseif median(abs(q(u) - 1)) <= 0.05
            lab = 'mostly reproducible (median within 5 %)';
        else
            lab = 'shifted';
        end
        S{end + 1} = sprintf(['STAIR loop %d vs loop %d final R (%d levels): ratio median %.3f, range %.3f..%.3f, ' ...
                              'r %.3f -> %s'], loops(2), loops(1), sum(u), median(q(u)), min(q(u)), max(q(u)), rr, lab);
    end
end
if ~isempty(iH)
    Q = local_rh_all(tr, iH);
    for j = 1:numel(iH)
        g = H.x2(iH(j));
        if isfinite(g) && g >= 1 && g <= 4
            aft = seg{g};
        else
            aft = 'SET-verify';
        end
        L{end + 1} = sprintf(['STAIR read hold %d (loop %d, after %s): %.2f Ohm, drift %+.3f %% over %.0f s, ' ...
                              'detrended noise %.4f %%, lag-1 %.2f, max step %.3f %%, steps %d'], j, H.blk(iH(j)), ...
                             aft, Q.R0(j), Q.drift(j), Q.dur(j), Q.noise(j), Q.lag1(j), Q.step(j), ...
                             Q.nstep(j)); %#ok<AGROW>
    end
    S{end + 1} = sprintf('STAIR read holds (%d): R %s Ohm, drift %s %%, noise median %.4f %%, holds with steps %d', ...
                         numel(iH), mat2str(round(Q.R0.', 1)), mat2str(round(Q.drift.', 3)), ...
                         median(Q.noise, 'omitnan'), sum(Q.nstep > 0));
end
L = [L, S];
if ~isempty(tl)
    try
        local_plot_stair(tl, H, tr, iS, iH, uk, fin, lr1, lrr);
    catch ex
        L{end + 1} = ['stair plot failed: ' ex.message];
    end
end
end

function s = local_backlab(g, chg)
% Loose label of a back segment (2: RESET back, 4: SET back) by its change [%].
s = '';
if g == 2
    if chg < -3
        s = ' -> two-sided (R falls at lower |V|)';
    elseif chg <= 3
        s = ' -> one-sided (keeps the high-|V| state)';
    else
        s = ' -> still rising (cumulative)';
    end
elseif g == 4
    if chg > 3
        s = ' -> two-sided (R rises at lower +V)';
    elseif chg >= -3
        s = ' -> one-sided (keeps the high-V state)';
    else
        s = ' -> still falling (cumulative)';
    end
end
end

function local_plot_stair(tl, H, tr, iS, iH, uk, fin, lr1, lrr)
sc = [0.85 0.33 0.1; 0.93 0.69 0.13; 0 0.45 0.74; 0.30 0.75 0.93];
seg = {'RESET up', 'RESET back', 'SET up', 'SET back'};
ax = nexttile(tl);
hold(ax, 'on');
x = (1:numel(iS)).';
for g = 1:4
    m = H.x2(iS) == g;
    plot(ax, x(m), H.R_post(iS(m)), '.', 'Color', sc(g, :), 'MarkerSize', 8, 'DisplayName', seg{g});
end
for jj = find(diff(H.blk(iS)) ~= 0).'
    xline(ax, jj + 0.5, ':k', 'HandleVisibility', 'off');
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'staircase hold #');
ylabel(ax, 'read after the hold [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'staircase sequence (dotted: loop edge)');
ax = nexttile(tl);
hold(ax, 'on');
mk = {'o-', 's--', '^:'};
lps = unique(uk(:, 1)).';
for l = lps
    for g = 1:4
        jj = find(uk(:, 1) == l & uk(:, 2) == g);
        if isempty(jj); continue; end
        hv = 'off';
        if l == lps(1); hv = 'on'; end
        plot(ax, abs(uk(jj, 3)), fin(jj), mk{min(find(lps == l, 1), 3)}, 'Color', sc(g, :), 'DisplayName', ...
             seg{g}, 'HandleVisibility', hv);
    end
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, '|V| [V]');
ylabel(ax, 'read after the last rep [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'final R per level (o- loop 1, s-- loop 2)');
ax = nexttile(tl);
hold(ax, 'on');
for g = [1 3]
    jj = find(uk(:, 2) == g);
    plot(ax, abs(uk(jj, 3)), exp(lr1(jj)), 'o', 'Color', sc(g, :), 'DisplayName', [seg{g} ', rep 1']);
    plot(ax, abs(uk(jj, 3)), exp(lrr(jj)), 'x', 'Color', sc(g, :), 'DisplayName', [seg{g} ', reps 2-n']);
end
yline(ax, 1, 'k-', 'HandleVisibility', 'off');
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, '|V| [V]');
ylabel(ax, 'step ratio R_{post} / R_{pre}');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'first vs later steps at each level');
ax = nexttile(tl);
hold(ax, 'on');
for j = 1:numel(iH)
    q = tr{iH(j)};
    if size(q, 1) < 3; continue; end
    plot(ax, q(:, 1), q(:, 2) / median(q(1:3, 2)), '-', 'DisplayName', sprintf('%d: %.1f \\Omega', j, ...
         median(q(1:3, 2))));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in read hold [s]');
ylabel(ax, 'R(t) / R(0)');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'read holds (-10 mV)');
ax = nexttile(tl);
hold(ax, 'on');
for g = 1:4
    m = H.x2(iS) == g;
    plot(ax, H.x1(iS(m)), H.Rb1(iS(m)), '.', 'Color', sc(g, :), 'MarkerSize', 8, 'DisplayName', seg{g});
end
hold(ax, 'off');
set(ax, 'YScale', 'log');
grid(ax, 'on');
xlabel(ax, 'V [V]');
ylabel(ax, 'R at bias, end of hold [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'R at bias vs V');
end

% ------------------------------------------------------------------------
function Q = local_rh_all(tr, idx)
% Read-hold statistics: R0 / R1 (medians of the first / last 3 samples), drift
% [%], noise (SD of the residual of a quadratic in t, % of the mean), lag-1 of
% that residual, largest step between samples [%], number of steps above 6
% robust SD of the differences (floor 0.01 % of R), duration [s].
n = numel(idx);
z = NaN(n, 1);
Q = struct('R0', z, 'R1', z, 'drift', z, 'noise', z, 'lag1', z, 'step', z, 'nstep', z, 'dur', z);
for j = 1:n
    q = tr{idx(j)};
    if size(q, 1) < 8; continue; end
    t = q(:, 1);
    R = q(:, 2);
    Q.R0(j) = median(R(1:3));
    Q.R1(j) = median(R(end - 2:end));
    Q.drift(j) = 100 * (Q.R1(j) / Q.R0(j) - 1);
    Q.dur(j) = t(end) - t(1);
    tc = (t - mean(t)) / max(std(t), eps);
    X = [ones(numel(t), 1), tc, tc.^2];
    res = R - X * (X \ R);
    Q.noise(j) = 100 * std(res) / mean(R);
    Q.lag1(j) = local_lag1(res);
    dR = diff(R);
    Q.step(j) = 100 * max(abs(dR)) / median(R);
    sdd = 1.4826 * median(abs(dR - median(dR)));
    Q.nstep(j) = sum(abs(dR) > 6 * max(sdd, 1e-4 * median(R)));
end
end

function r = local_lag1(x)
% Lag-1 autocorrelation of the finite values in order (NaN below 5 values).
x = x(isfinite(x));
r = NaN;
if numel(x) < 5; return; end
c = corrcoef(x(1:end - 1), x(2:end));
r = c(1, 2);
end

function [b, p, se] = local_trend(y, x)
% OLS slope of y on x, its two-sided p and standard error.
y = y(:);
x = x(:);
u = isfinite(y) & isfinite(x);
y = y(u);
x = x(u);
b = NaN;
p = NaN;
se = NaN;
if numel(y) < 4 || max(x) - min(x) <= 0; return; end
X = [ones(numel(x), 1), x];
c = X \ y;
res = y - X * c;
df = numel(y) - 2;
C = (sum(res.^2) / df) * ((X.' * X) \ eye(2));
b = c(2);
se = sqrt(C(2, 2));
if se > 0; p = local_p(b / se, df); end
end

function [dp, p, rel] = local_cmp(x, y)
% d' of y against x (difference of means / pooled SD), Welch p, relative
% difference of the means (mean(y) / mean(x) - 1).
x = x(isfinite(x));
y = y(isfinite(y));
dp = NaN;
p = NaN;
rel = NaN;
if numel(x) < 2 || numel(y) < 2; return; end
nx = numel(x);
ny = numel(y);
vx = var(x);
vy = var(y);
dp = (mean(y) - mean(x)) / sqrt((vx + vy) / 2);
rel = mean(y) / mean(x) - 1;
se2 = vx / nx + vy / ny;
if se2 > 0
    t = (mean(y) - mean(x)) / sqrt(se2);
    df = se2^2 / ((vx / nx)^2 / (nx - 1) + (vy / ny)^2 / (ny - 1));
    p = local_p(t, df);
end
end

function p = local_p(t, df)
% Two-sided p of a t statistic (base MATLAB).
p = betainc(df / (df + t^2), df / 2, 0.5);
end

function s = local_runname(runDir)
[~, s] = fileparts(strip(char(runDir), 'right', filesep));
end
