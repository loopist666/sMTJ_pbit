function A = s11_analyze(runDir, M, outDir)
%S11_ANALYZE  Offline analysis of one stage 11 run (single-pulse SET P curve) of the R4C5 campaign.
%   A = S11_ANALYZE(runDir, M, outDir) reads runDir/measurement_data.csv and M,
%   the run description of pbit_r4c5_stage11.m (or its JSON copy decoded with
%   jsondecode): tag, Vseq / vblk (test bias and block per cycle), roles
%   (check / std / rst / rhold0 / test / rhold1), blk, cyc, x1, x2 per plan
%   phase, cfg (thr, branch_ohm). One row per hold (as s9_analyze), then one
%   row per cycle:
%     V (test bias), blk; R_std = the read after the last standard SET hold,
%     Rb_std = R at bias at its end; R_rst1 / R_rstN = the reads after the
%     first / last RESET hold; R0 = the read after the read hold before the
%     test (d0 = drift of that hold [%]); r1 = the read after the test hold,
%     q = r1 / R0, sw = (q <= thr); Rt0 / Rt1 = R at bias at the start / end of
%     the test hold (median of 3 samples), rb = Rt1 / Rt0, kr = r1 / Rt1 (read
%     / bias ratio: ~2.3 to 2.8 in the high-resistance state, ~1.6 to 1.7 after
%     a SET); the abrupt drop of R at bias in the test hold (as s9_analyze:
%     > 5 % within <= 2 samples and > 8 robust SD, the first 2 samples
%     skipped): abr, t_sw, jump (R after / before); R_fin = the read after the
%     final read hold, qf = R_fin / R0, d1 = drift of that hold [%]; high =
%     (R_std > branch_ohm).
%   Per bias (PV): n, k switched, P with the Wilson 95 % interval, quartiles,
%   min and max of q, median qf and kr, abrupt drops. Logistic P(V) = 1 /
%   (1 + exp(-(V - V50) / w)) by maximum likelihood (w >= 2 mV) with a
%   bootstrap over cycles; label ok / steep (separated: no overlap of the
%   biases with and without a switch) / none / all / too_few. eta2 = share of
%   the variance of log q explained by the bias (near 1: deterministic graded
%   response); the best two-group split of q (Otsu: threshold, sizes, means,
%   share of variance; near 1: two levels). State covariate: V50 = a + b x,
%   x = log R_std - mean, with the likelihood-ratio p for b = 0 (reported as
%   the V50 shift per +10 % R_std). Exploration (loose labels only). Base
%   MATLAB only. With outDir: s11_holds.csv, s11_cycles.csv, s11_perV.csv,
%   s11_summary.txt and <tag>_stage11.png are written there.
%   A fields: tag, R_cal, lines, summary (cells of char), png, H, C, PV
%   (tables), F (fit struct), G (graded / two-level struct), traces (per cycle
%   [t, R at bias / first sample] of the test hold), thr.
if nargin < 3; outDir = ''; end
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
[H, tr] = local_holds(T);
H = local_map(H, M);
thr = double(M.cfg.thr);
bo = double(M.cfg.branch_ohm);
[C, traces] = local_cycles(H, tr, M, thr, bo);
PV = local_perV(C);
F = s11_fit(C.V, C.sw, C.R_std, 200, 101);
G = local_graded(C);
rc = NaN;
if isfield(M, 'R_cal') && ~isempty(M.R_cal); rc = double(M.R_cal); end
A = struct('tag', char(M.tag), 'R_cal', rc, 'lines', {{}}, 'summary', {{}}, 'png', '', 'H', H, 'C', C, ...
           'PV', PV, 'F', F, 'G', G, 'traces', {traces}, 'thr', thr);
[A.lines, A.summary] = local_lines(C, PV, F, G, A, bo);
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(H, fullfile(outDir, 's11_holds.csv'));
writetable(C, fullfile(outDir, 's11_cycles.csv'));
writetable(PV, fullfile(outDir, 's11_perV.csv'));
try
    A.png = local_plot(T, H, C, A, runDir, outDir);
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(outDir, 's11_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s9_analyze); tr{k} =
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
function [C, traces] = local_cycles(H, tr, M, thr, bo)
% One row per cycle (see the help text).
Vs = local_num(M.Vseq);
vb = local_num(M.vblk);
n = numel(Vs);
names = {'cyc', 'blk', 'V', 'R_std', 'Rb_std', 'R_rst1', 'R_rstN', 'R0', 'd0', 'r1', 'q', 'sw', 'Rt0', 'Rt1', ...
         'rb', 'kr', 'abr', 't_sw', 'jump', 'R_fin', 'qf', 'd1', 'high', 'Imax_mA', 'n_hits'};
C = array2table(NaN(n, numel(names)), 'VariableNames', names);
traces = cell(n, 1);
for i = 1:n
    C.cyc(i) = i;
    C.blk(i) = vb(min(i, numel(vb)));
    C.V(i) = Vs(i);
    k = local_sorted(H, "std", i);
    if ~isempty(k)
        C.R_std(i) = H.R_post(k(end));
        C.Rb_std(i) = H.Rb1(k(end));
    end
    k = local_sorted(H, "rst", i);
    if ~isempty(k)
        C.R_rst1(i) = H.R_post(k(1));
        C.R_rstN(i) = H.R_post(k(end));
    end
    k = local_sorted(H, "rhold0", i);
    if ~isempty(k)
        C.R0(i) = H.R_post(k(1));
        C.d0(i) = local_drift(tr{k(1)});
    end
    k = local_sorted(H, "test", i);
    if ~isempty(k)
        kt = k(1);
        C.r1(i) = H.R_post(kt);
        C.Rt0(i) = H.Rb0(kt);
        C.Rt1(i) = H.Rb1(kt);
        C.Imax_mA(i) = H.Imax_mA(kt);
        C.n_hits(i) = H.n_hits(kt);
        q = tr{kt};
        if size(q, 1) >= 2; traces{i} = [q(:, 1), q(:, 2) / q(1, 2)]; end
        [ev, tsw, dl] = local_abrupt(q, -1, 0.05);
        if size(q, 1) >= 6; C.abr(i) = double(ev); end
        if ev
            C.t_sw(i) = tsw;
            C.jump(i) = exp(dl);
        end
    end
    k = local_sorted(H, "rhold1", i);
    if ~isempty(k)
        C.R_fin(i) = H.R_post(k(1));
        C.d1(i) = local_drift(tr{k(1)});
    end
end
C.q = C.r1 ./ C.R0;
C.sw = double(C.q <= thr);
C.sw(~isfinite(C.q)) = NaN;
C.rb = C.Rt1 ./ C.Rt0;
C.kr = C.r1 ./ C.Rt1;
C.qf = C.R_fin ./ C.R0;
C.high = double(C.R_std > bo);
C.high(~isfinite(C.R_std)) = NaN;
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
% changes (the rule of s9_analyze). dlog is the change of log R.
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

function PV = local_perV(C)
% One row per test bias.
Vl = unique(C.V(isfinite(C.V)));
nV = numel(Vl);
z = NaN(nV, 1);
PV = table(Vl(:), z, z, z, z, z, z, z, z, z, z, z, z, z, 'VariableNames', ...
           {'V', 'n', 'k', 'P', 'P_lo', 'P_hi', 'q25', 'q50', 'q75', 'q_min', 'q_max', 'qf50', 'kr50', 'n_abr'});
for j = 1:nV
    g = C.V == Vl(j) & isfinite(C.sw);
    PV.n(j) = sum(g);
    PV.k(j) = sum(C.sw(g));
    if PV.n(j) > 0
        PV.P(j) = PV.k(j) / PV.n(j);
        [PV.P_lo(j), PV.P_hi(j)] = local_wilson(PV.k(j), PV.n(j));
        qq = local_pct(C.q(g), [25 50 75]);
        PV.q25(j) = qq(1);
        PV.q50(j) = qq(2);
        PV.q75(j) = qq(3);
        PV.q_min(j) = min(C.q(g));
        PV.q_max(j) = max(C.q(g));
        PV.qf50(j) = local_med(C.qf(g));
        PV.kr50(j) = local_med(C.kr(g));
        PV.n_abr(j) = sum(C.abr(g) == 1);
    end
end
end

function [lo, hi] = local_wilson(k, n)
% Wilson 95 % interval of k / n.
z = 1.96;
p = k / n;
d = 1 + z^2 / n;
c = (p + z^2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function G = local_graded(C)
% eta2 of log q by bias and the best two-group split of q (Otsu).
G = struct('eta2', NaN, 'otsu_thr', NaN, 'otsu_n', [NaN NaN], 'otsu_m', [NaN NaN], 'otsu_eta2', NaN);
u = isfinite(C.q) & C.q > 0 & isfinite(C.V);
y = log(C.q(u));
v = C.V(u);
if numel(y) < 4; return; end
sst = sum((y - mean(y)).^2);
if sst <= 0; return; end
ssw = 0;
for x = unique(v).'
    g = v == x;
    ssw = ssw + sum((y(g) - mean(y(g))).^2);
end
G.eta2 = 1 - ssw / sst;
q = sort(C.q(u));
n = numel(q);
st = sum((q - mean(q)).^2);
best = -Inf;
for j = 2:n - 2                             % at least 2 values in every group
    a = q(1:j);
    b = q(j + 1:end);
    sb = numel(a) * numel(b) / n * (mean(a) - mean(b))^2;
    if sb > best
        best = sb;
        G.otsu_thr = (q(j) + q(j + 1)) / 2;
        G.otsu_n = [numel(a), numel(b)];
        G.otsu_m = [mean(a), mean(b)];
    end
end
if st > 0 && isfinite(best); G.otsu_eta2 = best / st; end
end

% ------------------------------------------------------------------------
function [L, S] = local_lines(C, PV, F, G, A, bo)
% Report lines and the short summary.
L = {};
nT = sum(isfinite(C.q));
nh = sum(C.high == 1);
L{end + 1} = sprintf(['RUN %s: R_cal %s Ohm, %d cycles (%d with a test read), %d in the high branch (R_std > %.0f ' ...
                      'Ohm); medians R_std %s, R_rstN %s, R0 %s Ohm (drift of the R0 hold %s %%)'], A.tag, ...
                     local_g(A.R_cal, 2), height(C), nT, nh, bo, local_g(local_med(C.R_std), 1), ...
                     local_g(local_med(C.R_rstN), 1), local_g(local_med(C.R0), 1), local_g(local_med(C.d0), 1));
for i = 1:height(C)
    c = C(i, :);
    L{end + 1} = sprintf(['CYC %d blk %d V %+.2f: R_std %s, R_rstN %s, R0 %s (d0 %s %%); r1 %s, q %s, sw %s; ' ...
                          'Rt0 %s, Rt1 %s, kr %s; abrupt %s (t %s s, x%s); R_fin %s, qf %s (d1 %s %%); ' ...
                          'Imax %s mA, hits %s'], c.cyc, c.blk, c.V, local_g(c.R_std, 1), local_g(c.R_rstN, 1), ...
                         local_g(c.R0, 1), local_g(c.d0, 1), local_g(c.r1, 1), local_g(c.q, 3), local_g(c.sw, 0), ...
                         local_g(c.Rt0, 1), local_g(c.Rt1, 1), local_g(c.kr, 2), local_g(c.abr, 0), ...
                         local_g(c.t_sw, 2), local_g(c.jump, 3), local_g(c.R_fin, 1), local_g(c.qf, 3), ...
                         local_g(c.d1, 1), local_g(c.Imax_mA, 1), local_g(c.n_hits, 0)); %#ok<AGROW>
end
for j = 1:height(PV)
    p = PV(j, :);
    L{end + 1} = sprintf(['PERV %+.2f V: n %d, switched %d (P %s [%s %s]); q quartiles %s / %s / %s (min %s, ' ...
                          'max %s); median qf %s, kr %s; abrupt %d'], p.V, p.n, p.k, local_g(p.P, 2), ...
                         local_g(p.P_lo, 2), local_g(p.P_hi, 2), local_g(p.q25, 3), local_g(p.q50, 3), ...
                         local_g(p.q75, 3), local_g(p.q_min, 3), local_g(p.q_max, 3), local_g(p.qf50, 3), ...
                         local_g(p.kr50, 2), p.n_abr); %#ok<AGROW>
end
L{end + 1} = local_fitline('FIT', F);
L{end + 1} = sprintf(['GRADED eta2(log q | V) %s; two-group split of q at %s (n %s / %s, means %s / %s), share of ' ...
                      'variance %s'], local_g(G.eta2, 3), local_g(G.otsu_thr, 3), local_g(G.otsu_n(1), 0), ...
                     local_g(G.otsu_n(2), 0), local_g(G.otsu_m(1), 3), local_g(G.otsu_m(2), 3), ...
                     local_g(G.otsu_eta2, 3));
L{end + 1} = sprintf('STATE V50 shift per +10 %% R_std %s V (b %s V per e-fold, LR p %s, %d cycles)', ...
                     local_g(F.b * log(1.1), 4), local_g(F.b, 3), local_g(F.b_p, 3), F.n_state);
[b1, p1] = local_trend(log(C.R0), C.cyc);
[b2, p2] = local_trend(log(C.R_std), C.cyc);
[b3, p3] = local_trend(C.q, C.cyc);
L{end + 1} = sprintf(['TREND per cycle: R0 %s %% (p %s), R_std %s %% (p %s), q %s (p %s); retention: median ' ...
                      'qf / q %s over the switched cycles, %s over the others'], local_g(100 * b1, 2), ...
                     local_g(p1, 3), local_g(100 * b2, 2), local_g(p2, 3), local_g(b3, 4), local_g(p3, 3), ...
                     local_g(local_med(C.qf(C.sw == 1) ./ C.q(C.sw == 1)), 3), ...
                     local_g(local_med(C.qf(C.sw == 0) ./ C.q(C.sw == 0)), 3));
S = {L{1}, L{end - 3}, L{end - 2}, L{end - 1}, L{end}};
end

function s = local_fitline(pre, F)
% One line for a fit struct of s11_fit.
s = sprintf(['%s %s: n %d, switched %d; V50 %s V [%s %s], w %s V [%s %s]; separated between %s and %s V; ' ...
             'empirical P = 1/2 near %s V'], pre, F.label, F.n, F.k, local_g(F.V50, 3), local_g(F.V50_ci(1), 3), ...
            local_g(F.V50_ci(2), 3), local_g(F.w, 4), local_g(F.w_ci(1), 4), local_g(F.w_ci(2), 4), ...
            local_g(F.gap(1), 2), local_g(F.gap(2), 2), local_g(F.V_half, 3));
end

% ------------------------------------------------------------------------
function png = local_plot(T, H, C, A, runDir, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
Vl = unique(C.V(isfinite(C.V)));
cm = parula(max(numel(Vl), 2) + 1);
col = @(v) cm(find(abs(Vl - v) < 1e-9, 1), :);
ax = nexttile(tl);
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
tR = T.timestamp_s(rd);
vR = R(rd);
semilogy(ax, tR / 60, vR, '.', 'Color', [0.75 0.75 0.75], 'MarkerSize', 4, 'HandleVisibility', 'off');
hold(ax, 'on');
for i = 1:height(C)
    k = H.cyc == C.cyc(i);
    if ~any(k) || ~isfinite(C.V(i)); continue; end
    u = tR >= min(H.t0(k)) & tR <= max(H.t1(k)) + 3;
    semilogy(ax, tR(u) / 60, vR(u), '.', 'Color', col(C.V(i)), 'MarkerSize', 5, 'HandleVisibility', 'off');
end
for j = 1:numel(Vl)
    semilogy(ax, NaN, NaN, '.', 'Color', cm(j, :), 'MarkerSize', 14, 'DisplayName', sprintf('%+.2f V', Vl(j)));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'time [min]');
ylabel(ax, 'read at -10 mV [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 6, 'NumColumns', 2);
title(ax, 'all reads, colour = test bias of the cycle');
ax = nexttile(tl);
u = isfinite(C.q);
jit = 0.004 * (C.blk - mean(C.blk(u), 'omitnan'));
scatter(ax, C.V(u) + jit(u), C.q(u), 28, C.R_std(u), 'filled', 'MarkerEdgeColor', 'k');
cb = colorbar(ax);
cb.Label.String = 'R_{std} [\Omega]';
hold(ax, 'on');
plot(ax, A.PV.V, A.PV.q50, 'k-', 'LineWidth', 1.2);
yline(ax, A.thr, 'r--');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'test SET bias [V] (jitter by block)');
ylabel(ax, 'q = r1 / R0');
title(ax, 'response to one test hold (line: median; red: switch threshold)');
ax = nexttile(tl);
P = A.PV;
errorbar(ax, P.V, P.P, P.P - P.P_lo, P.P_hi - P.P, 'ko', 'MarkerFaceColor', 'k');
hold(ax, 'on');
F = A.F;
if isfinite(F.V50) && isfinite(F.w)
    vv = linspace(min(P.V) - 0.05, max(P.V) + 0.05, 200);
    plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), 'b-', 'LineWidth', 1.2);
end
hold(ax, 'off');
ylim(ax, [-0.05 1.05]);
grid(ax, 'on');
xlabel(ax, 'test SET bias [V]');
ylabel(ax, sprintf('P(r1 / R0 <= %.2f)', A.thr));
title(ax, sprintf('P curve: %s, V50 %s V, w %s V', F.label, local_g(F.V50, 3), local_g(F.w, 4)));
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:height(C)
    q = A.traces{i};
    if isempty(q) || ~isfinite(C.V(i)); continue; end
    plot(ax, q(:, 1), q(:, 2), '-', 'Color', col(C.V(i)));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in the test hold [s]');
ylabel(ax, 'R at bias / first sample');
title(ax, sprintf('R(t) in the test hold (%d abrupt drops)', sum(C.abr == 1)));
ax = nexttile(tl);
semilogy(ax, C.cyc, C.R_std, 'v-', C.cyc, C.R_rstN, '^:', C.cyc, C.R0, 'o-', C.cyc, C.r1, 's', ...
         C.cyc, C.R_fin, '.:');
grid(ax, 'on');
xlabel(ax, 'cycle');
ylabel(ax, 'read [\Omega]');
legend(ax, {'R_{std}', 'R_{rstN}', 'R0', 'r1', 'R_{fin}'}, 'Location', 'best', 'FontSize', 7);
title(ax, 'reads per cycle');
ax = nexttile(tl);
histogram(ax, C.q(u), 0.20:0.025:1.20, 'FaceColor', [0.4 0.5 0.8]);
hold(ax, 'on');
xline(ax, A.thr, 'r--', 'threshold');
if isfinite(A.G.otsu_thr); xline(ax, A.G.otsu_thr, 'k:', 'two-group split'); end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'q = r1 / R0');
ylabel(ax, 'cycles');
title(ax, sprintf('q over all biases: eta2(log q | V) %s, split share %s', local_g(A.G.eta2, 2), ...
                  local_g(A.G.otsu_eta2, 2)));
title(tl, sprintf('Stage 11 %s (single-pulse SET P curve): %s', A.tag, local_runname(runDir)), 'Interpreter', 'none');
png = fullfile(outDir, sprintf('%s_stage11.png', A.tag));
exportgraphics(fig, png, 'Resolution', 110);
end

% ------------------------------------------------------------------------
function q = local_pct(x, p)
% Percentiles (linear interpolation of the sorted values; base MATLAB).
x = sort(x(isfinite(x)));
q = NaN(1, numel(p));
if isempty(x); return; end
for j = 1:numel(p)
    pos = 1 + (numel(x) - 1) * p(j) / 100;
    i0 = floor(pos);
    i1 = min(i0 + 1, numel(x));
    q(j) = x(i0) + (pos - i0) * (x(i1) - x(i0));
end
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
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
