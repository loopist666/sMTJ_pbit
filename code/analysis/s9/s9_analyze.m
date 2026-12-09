function A = s9_analyze(runDir, M, outDir)
%S9_ANALYZE  Offline analysis of one stage 9 run (2 x 2 RESET / SET design) of the R4C5 campaign.
%   A = S9_ANALYZE(runDir, M, outDir) reads runDir/measurement_data.csv and M,
%   the run description of pbit_r4c5_stage9.m (or its JSON copy decoded with
%   jsondecode): tag, types (one letter A..D per cycle), roles (check / rst /
%   rfb / rhold0 / set / rhold1), blk, cyc, x1 (bias), x2 (index of the hold
%   within its role and cycle) per plan phase, cfg (rst_stair.n, set_stair.n,
%   f_rd). One row per hold (as s8_analyze), then one row per cycle:
%     type, block, RESET kind (stair / fast), SET kind (stair / ramp);
%     R_start = the read before the first RESET hold; R_rstN = the read after
%     the last RESET hold before the fallback; R_rfb = after the fallback;
%     V_ron = |bias| of the first RESET hold whose read is >= 1.05 x R_start;
%     n_rup = abrupt rises of R at bias in the RESET holds (> 3 %);
%     R0 = the read after the read hold before the SET; dip1 = the read after
%     the first SET hold / R0; q_min = the lowest read / R0 over the SET holds
%     below +1.00 V; reb = the highest read after that low point and before
%     the switch (V_rd or the first abrupt drop) / the low point; V_rd, j_rd,
%     k_rd = bias, position in the SET sequence and hold number within its
%     level of the first SET hold whose read is <= f_rd x R0; the first abrupt
%     drop of R at bias in a SET hold (drop > 5 % within <= 2 samples and > 8
%     robust SD of the sample-to-sample log changes, the first 2 samples
%     skipped; as s7_setsw / s8_analyze): V_abr, j_abr, k_abr, t_sw, jump, the
%     reads before / after that hold, n_abr = SET holds with an abrupt drop;
%     R_end = the last SET read; drift of the final read hold; the final read.
%   Counts per type and per factor (RESET stair vs fast, SET stair vs ramp)
%   with a two-sided Fisher exact test; the warm-up cycle (block 0) is listed
%   but kept out of the counts. Exploration (loose labels only). Base MATLAB
%   only. With outDir: s9_holds.csv, s9_cycles.csv, s9_summary.txt and
%   <tag>_stage9.png are written there.
%   A fields: tag, R_cal (M.R_cal or NaN), lines, summary (cells of char), png, H, C (tables), setc
%   (per cycle [x, read / R0, bias], x = bias + 0.01 x (hold number in its
%   level - 1)), rstc (per cycle [x, read / R_start] with x from |bias|),
%   traces (per abrupt SET event [t, R at bias / first sample]), trtype
%   (type letter per trace), f_rd.
if nargin < 3; outDir = ''; end
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
[H, tr] = local_holds(T);
H = local_map(H, M);
f = double(M.cfg.f_rd);
[C, setc, rstc, traces, trtype] = local_cycles(H, tr, M, f);
rc = NaN;
if isfield(M, 'R_cal') && ~isempty(M.R_cal); rc = double(M.R_cal); end
A = struct('tag', char(M.tag), 'R_cal', rc, 'lines', {{}}, 'summary', {{}}, 'png', '', 'H', H, 'C', C, ...
           'setc', {setc}, 'rstc', {rstc}, 'traces', {traces}, 'trtype', {trtype}, 'f_rd', f);
[A.lines, A.summary] = local_lines(T, H, C, M);
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(H, fullfile(outDir, 's9_holds.csv'));
writetable(C, fullfile(outDir, 's9_cycles.csv'));
try
    A.png = local_plot(T, H, C, A, runDir, outDir);
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(outDir, 's9_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s8_analyze); tr{k} =
% [t_hold, R] of the valid samples of hold k (finite, R > 0, no compliance hit).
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
bk = local_num(M.blk);
cy = local_num(M.cyc);
v1 = local_num(M.x1);
v2 = local_num(M.x2);
nP = min([numel(ro), numel(bk), numel(cy), numel(v1), numel(v2)]);
for k = 1:n
    p = H.phase_index(k);
    if isfinite(p) && p >= 1 && p <= nP
        H.role(k) = string(ro{p});
        H.blk(k) = bk(p);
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

% ------------------------------------------------------------------------
function [C, setc, rstc, traces, trtype] = local_cycles(H, tr, M, f)
% One row per cycle with RESET or SET holds.
types = char(M.types);
nR = double(M.cfg.rst_stair.n);
nS = double(M.cfg.set_stair.n);
cycs = unique(H.cyc((H.role == "rst" | H.role == "set") & isfinite(H.cyc) & H.cyc > 0));
n = numel(cycs);
nm = {'cyc', 'blk', 'R_start', 'R_rst1', 'R_rstN', 'R_rfb', 'V_ron', 'n_rup', 'rh0_drift', 'R0', 'n_set', ...
      'V_last', 'dip1', 'q_min', 'reb', 'V_rd', 'j_rd', 'k_rd', 'V_abr', 'j_abr', 'k_abr', 't_sw', 'jump_pct', ...
      'abr_Rpre', 'abr_Rpost', 'n_abr', 'R_end', 'rh1_drift', 'R_fin', 'Imax_mA'};
C = array2table([cycs(:), NaN(n, numel(nm) - 1)], 'VariableNames', nm);
C.type = strings(n, 1);
C.rkind = strings(n, 1);
C.skind = strings(n, 1);
setc = cell(n, 1);
rstc = cell(n, 1);
traces = cell(0, 1);
trtype = strings(0, 1);
for i = 1:n
    c = cycs(i);
    if c <= numel(types); C.type(i) = string(types(c)); end
    stairR = any(char(C.type(i)) == 'AC');
    stairS = any(char(C.type(i)) == 'AB');
    C.rkind(i) = local_pick(stairR, "stair", "fast");
    C.skind(i) = local_pick(stairS, "stair", "ramp");
    C.blk(i) = H.blk(find(H.cyc == c, 1));
    k = local_sorted(H, "rst", c);
    if ~isempty(k)
        C.R_start(i) = H.R_pre(k(1));
        C.R_rst1(i) = H.R_post(k(1));
        C.R_rstN(i) = H.R_post(k(end));
        rr = H.R_post(k);
        j = find(rr >= 1.05 * C.R_start(i), 1);
        if ~isempty(j); C.V_ron(i) = abs(H.x1(k(j))); end
        nu = 0;
        for jj = k(:).'
            nu = nu + double(local_abrupt(tr{jj}, +1, 0.03));
        end
        C.n_rup(i) = nu;
        if stairR
            w = mod(H.x2(k) - 1, nR) + 1;
        else
            w = H.x2(k);
        end
        rstc{i} = [abs(H.x1(k)) + 0.01 * (w - 1), rr / C.R_start(i)];
        C.Imax_mA(i) = max(H.Imax_mA(k));
    end
    kf = local_sorted(H, "rfb", c);
    if ~isempty(kf)
        C.R_rfb(i) = H.R_post(kf(end));
        C.Imax_mA(i) = max([C.Imax_mA(i); H.Imax_mA(kf)], [], 'omitnan');
    end
    k0 = local_sorted(H, "rhold0", c);
    if ~isempty(k0)
        C.rh0_drift(i) = local_drift(tr{k0(1)});
        C.R0(i) = H.R_post(k0(1));
    end
    ks = local_sorted(H, "set", c);
    ks = ks(isfinite(H.R_post(ks)));
    if isempty(ks); continue; end
    if ~isfinite(C.R0(i)); C.R0(i) = H.R_pre(ks(1)); end
    V = H.x1(ks);
    if stairS
        w = mod(H.x2(ks) - 1, nS) + 1;
    else
        w = ones(numel(ks), 1);
    end
    Rp = H.R_post(ks);
    Rq = H.R_pre(ks);
    q = Rp / C.R0(i);
    C.n_set(i) = numel(ks);
    C.V_last(i) = V(end);
    C.dip1(i) = q(1);
    C.Imax_mA(i) = max([C.Imax_mA(i); H.Imax_mA(ks)], [], 'omitnan');
    jr = find(q <= f, 1);
    if ~isempty(jr)
        C.V_rd(i) = V(jr);
        C.j_rd(i) = jr;
        C.k_rd(i) = w(jr);
    end
    ev = false(numel(ks), 1);
    ts = NaN(numel(ks), 1);
    dl = NaN(numel(ks), 1);
    for j = 1:numel(ks)
        [ev(j), ts(j), dl(j)] = local_abrupt(tr{ks(j)}, -1, 0.05);
    end
    C.n_abr(i) = sum(ev);
    ja = find(ev, 1);
    if ~isempty(ja)
        C.V_abr(i) = V(ja);
        C.j_abr(i) = ja;
        C.k_abr(i) = w(ja);
        C.t_sw(i) = ts(ja);
        C.jump_pct(i) = 100 * (exp(dl(ja)) - 1);
        C.abr_Rpre(i) = Rq(ja);
        C.abr_Rpost(i) = Rp(ja);
        qq = tr{ks(ja)};
        traces{end + 1, 1} = [qq(:, 1), qq(:, 2) / qq(1, 2)]; %#ok<AGROW>
        trtype(end + 1, 1) = C.type(i); %#ok<AGROW>
    end
    e = find(V < 1.00 - 1e-9);
    if ~isempty(e)
        [qm, jm] = min(q(e));
        C.q_min(i) = qm;
        jm = e(jm);
        jEnd = min([numel(q), jr - 1, ja - 1]);
        if jEnd > jm
            C.reb(i) = max(q(jm + 1:jEnd)) / qm;
        end
    end
    C.R_end(i) = Rp(end);
    setc{i} = [V + 0.01 * (w - 1), q, V];
    k1 = local_sorted(H, "rhold1", c);
    if ~isempty(k1)
        C.rh1_drift(i) = local_drift(tr{k1(1)});
        C.R_fin(i) = H.R_post(k1(1));
    end
end
end

function s = local_pick(tf, a, b)
if tf; s = a; else; s = b; end
end

function k = local_sorted(H, role, c)
k = find(H.role == role & H.cyc == c);
[~, o] = sort(H.x2(k));
k = k(o);
end

function d = local_drift(q)
% Drift of a read hold [%]: median of the last 3 samples / first 3 - 1.
d = NaN;
if size(q, 1) < 6; return; end
d = 100 * (median(q(end - 2:end, 2)) / median(q(1:3, 2)) - 1);
end

function [ev, tsw, dlog] = local_abrupt(q, sgn, thr)
% Largest change of log R at bias in the direction sgn (-1: drop, +1: rise)
% within <= 2 samples (the first 2 samples skipped); an event if it is
% larger than thr (relative) and than 8 robust SD of the sample-to-sample
% changes. For drops with thr 0.05 this is the rule of s8_analyze. dlog is
% the change of log R.
ev = false;
tsw = NaN;
dlog = NaN;
if size(q, 1) < 6; return; end
t = q(:, 1);
z = -sgn * log(q(:, 2));                    % the change looked for is a fall of z
dz = diff(z);
s = 1.4826 * median(abs(dz - median(dz)));
d1 = [dz; NaN];
d2 = [z(3:end) - z(1:end - 2); NaN; NaN];
d1(1:2) = NaN;
d2(1:2) = NaN;
[m1, i1] = min(d1);
[m2, i2] = min(d2);
if m2 < m1
    m = m2;
    i = i2 + 1;
else
    m = m1;
    i = i1 + 1;
end
dlog = -sgn * m;
if sgn < 0
    lim = log(1 - thr);
else
    lim = -log(1 + thr);
end
ev = m < lim && m < -8 * s;
tsw = t(min(i, numel(t)));
end

% ------------------------------------------------------------------------
function [L, S] = local_lines(T, H, C, M)
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
Rr = R(rd);
I = abs(T.measured_current_A(ok));
I = I(isfinite(I));
L = {sprintf(['GEN %s: %d holds, %d reads, %d samples not ok, %d compliance hits, max |I| %.1f mA, ' ...
              'last sample at %.0f s'], char(M.tag), height(H), numel(Rr), sum(~ok), sum(T.compliance_hit > 0), ...
             1e3 * max([I; 0]), max([T.timestamp_s; 0]))};
if ~isempty(Rr)
    L{end + 1} = sprintf('GEN reads: first %.2f Ohm, last %.2f Ohm, range %.2f..%.2f Ohm', Rr(1), Rr(end), ...
                         min(Rr), max(Rr));
end
L{end + 1} = sprintf('ORDER planned %s, %d cycles with data (block 0 = warm-up)', char(M.types), height(C));
for i = 1:height(C)
    L{end + 1} = local_cycline(C(i, :)); %#ok<AGROW>
end
S = s9_stats(C, '');
[b1, p1] = local_trend(log(C.R0), C.cyc);
[b2, p2] = local_trend(log(C.R_end), C.cyc);
[b3, p3] = local_trend(log(C.R_rstN), C.cyc);
S{end + 1} = sprintf(['TREND per cycle (all cycles): R0 %+.2f %% (p %.2g), last SET read %+.2f %% (p %.2g), ' ...
                      'last RESET read %+.2f %% (p %.2g)'], 100 * b1, p1, 100 * b2, p2, 100 * b3, p3);
L = [L, S];
end

function s = local_cycline(c)
% One line per cycle (c: one row of C).
s = sprintf(['CYC %d (%s, block %d, RESET %s, SET %s): RESET reads %.1f -> %.1f -> %.1f Ohm, fallback %s Ohm, ' ...
             'onset |V| %s, RESET rises %d; R0 %.1f Ohm (drift %+.2f %%); SET dip %.3f, low %s, rebound x%s, ' ...
             'V_rd %s (hold %s), V_abr %s (hold %s, t_sw %s s, jump %s %%, read %s -> %s Ohm, events %d); ' ...
             'last SET read %.1f Ohm, final %.1f Ohm, max |I| %.1f mA'], c.cyc, c.type, c.blk, c.rkind, c.skind, ...
            c.R_start, c.R_rst1, c.R_rstN, local_g(c.R_rfb, 1), local_g(c.V_ron, 2), c.n_rup, c.R0, c.rh0_drift, ...
            c.dip1, local_g(c.q_min, 3), local_g(c.reb, 3), local_v(c.V_rd), local_g(c.k_rd, 0), local_v(c.V_abr), ...
            local_g(c.k_abr, 0), local_g(c.t_sw, 2), local_g(c.jump_pct, 0), local_g(c.abr_Rpre, 1), ...
            local_g(c.abr_Rpost, 1), c.n_abr, c.R_end, c.R_fin, c.Imax_mA);
end

% ------------------------------------------------------------------------
function png = local_plot(T, H, C, A, runDir, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
n = height(C);
tt = 'ABCD';
ax = nexttile(tl);
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
tR = T.timestamp_s(rd);
vR = R(rd);
semilogy(ax, tR / 60, vR, '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4, 'HandleVisibility', 'off');
hold(ax, 'on');
for i = 1:n
    k = H.cyc == C.cyc(i);
    if ~any(k); continue; end
    u = tR >= min(H.t0(k)) & tR <= max(H.t1(k)) + 3;
    semilogy(ax, tR(u) / 60, vR(u), '.', 'Color', local_col(C.type(i)), 'MarkerSize', 5, 'HandleVisibility', 'off');
end
for j = 1:4
    semilogy(ax, NaN, NaN, '.', 'Color', local_col(tt(j)), 'MarkerSize', 14, 'DisplayName', tt(j));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'time [min]');
ylabel(ax, 'read at -10 mV [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('all reads, colour = cycle type (order %s)', char(join(C.type, ''))));
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:n
    q = A.setc{i};
    if isempty(q); continue; end
    ls = '-';
    if C.blk(i) == 0; ls = ':'; end
    plot(ax, q(:, 1), q(:, 2), ls, 'Color', local_col(C.type(i)), 'HandleVisibility', 'off');
    if isfinite(C.j_abr(i))
        j = C.j_abr(i);
        plot(ax, q(j, 1), q(j, 2), 'kx', 'MarkerSize', 10, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
for j = 1:4
    plot(ax, NaN, NaN, '-', 'Color', local_col(tt(j)), 'LineWidth', 1.5, 'DisplayName', tt(j));
end
plot(ax, NaN, NaN, 'kx', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'abrupt drop');
yline(ax, A.f_rd, 'k--', 'HandleVisibility', 'off');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'SET bias [V] (+0.01 V per repeat within a staircase level)');
ylabel(ax, 'read after the hold / R0');
legend(ax, 'Location', 'southwest', 'FontSize', 7);
title(ax, 'SET segment (dotted = warm-up)');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:n
    q = A.rstc{i};
    if isempty(q); continue; end
    mk = '-';
    if C.rkind(i) == "fast"; mk = 'o-'; end
    plot(ax, q(:, 1), q(:, 2), mk, 'Color', local_col(C.type(i)), 'MarkerSize', 3);
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, '|RESET bias| [V] (+0.01 V per repeat)');
ylabel(ax, 'read after the hold / read before the RESET');
title(ax, 'RESET segment (lines: staircase, o: fast)');
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(A.traces)
    q = A.traces{i};
    plot(ax, q(:, 1), q(:, 2), '-', 'Color', local_col(A.trtype(i)));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in hold [s]');
ylabel(ax, 'R at bias / first sample');
title(ax, sprintf('first abrupt SET drop per cycle (%d cycles)', numel(A.traces)));
ax = nexttile(tl);
yyaxis(ax, 'left');
hold(ax, 'on');
for i = 1:n
    cc = local_col(C.type(i));
    if isfinite(C.V_rd(i))
        plot(ax, C.cyc(i), C.V_rd(i), 'o', 'Color', cc, 'MarkerSize', 7, 'LineWidth', 1.2);
    end
    if isfinite(C.V_abr(i))
        plot(ax, C.cyc(i), C.V_abr(i), 's', 'MarkerFaceColor', cc, 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    end
end
hold(ax, 'off');
ylabel(ax, 'V_{rd} (o), V_{abr} (filled square) [V]');
yyaxis(ax, 'right');
plot(ax, C.cyc, C.R0, '.-', C.cyc, C.R_rstN, '^:', C.cyc, C.R_end, 'v:');
ylabel(ax, 'read [\Omega]: R0 (.), last RESET (^), last SET (v)');
grid(ax, 'on');
xlabel(ax, 'cycle');
title(ax, 'per cycle (marker colour = type)');
ax = nexttile(tl);
u = C.blk > 0;
fr = NaN(1, 4);
kk = zeros(1, 4);
nn = zeros(1, 4);
for j = 1:4
    g = u & C.type == string(tt(j));
    nn(j) = sum(g);
    kk(j) = sum(g & isfinite(C.V_abr));
    if nn(j) > 0; fr(j) = kk(j) / nn(j); end
end
b = bar(ax, 1:4, fr, 'FaceColor', 'flat');
for j = 1:4
    b.CData(j, :) = local_col(tt(j));
    text(ax, j, max(fr(j), 0) + 0.05, sprintf('%d / %d', kk(j), nn(j)), 'HorizontalAlignment', 'center');
end
set(ax, 'XTick', 1:4, 'XTickLabel', {'A stair/stair', 'B fast/stair', 'C stair/ramp', 'D fast/ramp'});
ylim(ax, [0 1.15]);
grid(ax, 'on');
ylabel(ax, 'fraction of cycles with an abrupt SET');
title(ax, 'abrupt SET per type (RESET / SET; warm-up excluded)');
title(tl, sprintf('Stage 9 %s (2 x 2 RESET / SET): %s', A.tag, local_runname(runDir)), 'Interpreter', 'none');
png = fullfile(outDir, sprintf('%s_stage9.png', A.tag));
exportgraphics(fig, png, 'Resolution', 110);
end

function c = local_col(t)
switch char(t)
    case 'A'; c = [0.85 0.10 0.10];
    case 'B'; c = [0.95 0.55 0.10];
    case 'C'; c = [0.10 0.40 0.85];
    case 'D'; c = [0.35 0.35 0.35];
    otherwise; c = [0.60 0.60 0.60];
end
end

% ------------------------------------------------------------------------
function s = local_v(v)
if isfinite(v); s = sprintf('%+.2f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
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

function s = local_runname(runDir)
[~, s] = fileparts(strip(char(runDir), 'right', filesep));
end
