function A = s8_analyze(runDir, M, outDir)
%S8_ANALYZE  Offline analysis of one stage 8 run (SET ramp) of the R4C5 campaign.
%   A = S8_ANALYZE(runDir, M, outDir) reads runDir/measurement_data.csv and M,
%   the run description of pbit_r4c5_stage8.m (or its JSON copy decoded with
%   jsondecode): tag, roles (check / rst / rhold0 / ramp / rhold1), cyc, x1
%   (bias), x2 (index of the hold within its role and cycle) per plan phase,
%   cfg (ramp.V, f_rd). One row per hold as in s7_analyze, then one row per
%   cycle:
%     reads after the first / last RESET hold; drift of the read hold before
%     the ramp; R0 = the read before the ramp; the read after the first ramp
%     step / R0 (dip1); V_rd = bias of the first ramp step whose read is at or
%     below f_rd x R0; the first abrupt drop of R at bias inside a ramp step
%     (drop > 5 % within <= 2 samples and > 8 robust SD of the sample-to-sample
%     log changes, the first 2 samples skipped; as s7_setsw): V_abr, t_sw,
%     jump; the largest single-step read drop (V_big, ratio); the last ramp
%     read; drift of the final read hold and the read after it.
%   Distributions of V_rd and V_abr with S8_FIT (logistic, interval censored,
%   bootstrap); a cycle that switched by the read criterion without a
%   detected abrupt drop is censored for V_abr at the step before V_rd
%   (competing event; column V_last_abr; label 'mostly_gradual' instead of
%   'edge_high'); trends over cycles; correlations with R0. Exploration (loose
%   labels only). Base MATLAB only. With outDir: s8_holds.csv, s8_cycles.csv,
%   s8_summary.txt and <tag>_stage8.png are written there.
%   A fields: tag, lines, summary (cells of char), png, H, C (tables), Frd,
%   Fab (S8_FIT structs), Vlist, f_rd, curves (per cycle [V, read / R0]),
%   traces (per abrupt event [t, R at bias / first sample]).
if nargin < 3; outDir = ''; end
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
[H, tr] = local_holds(T);
H = local_map(H, M);
Vlist = local_num(M.cfg.ramp.V).';
f = double(M.cfg.f_rd);
[C, curves, traces] = local_cycles(H, tr, f);
C.V_last_abr = local_abr_cens(C, Vlist);
A = struct('tag', char(M.tag), 'lines', {{}}, 'summary', {{}}, 'png', '', 'H', H, 'C', C, 'Frd', [], ...
           'Fab', [], 'Vlist', Vlist, 'f_rd', f, 'curves', {curves}, 'traces', {traces});
A.Frd = s8_fit(C.V_rd, C.V_last, Vlist, 200, 81);
A.Fab = s8_fit(C.V_abr, C.V_last_abr, Vlist, 200, 82);
if strcmp(A.Fab.label, 'edge_high') && any(~isfinite(C.V_abr) & isfinite(C.V_rd))
    A.Fab.label = 'mostly_gradual';
end
[A.lines, A.summary] = local_lines(T, H, C, A, M);
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(H, fullfile(outDir, 's8_holds.csv'));
writetable(C, fullfile(outDir, 's8_cycles.csv'));
try
    A.png = local_plot(T, H, C, A, runDir, outDir);
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(outDir, 's8_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s7_analyze); tr{k} =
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
% Role / cycle / x1 / x2 of the plan phase of every hold.
n = height(H);
H.role = strings(n, 1);
H.cyc = NaN(n, 1);
H.x1 = NaN(n, 1);
H.x2 = NaN(n, 1);
ro = cellstr(M.roles);
cy = local_num(M.cyc);
v1 = local_num(M.x1);
v2 = local_num(M.x2);
nP = min([numel(ro), numel(cy), numel(v1), numel(v2)]);
for k = 1:n
    p = H.phase_index(k);
    if isfinite(p) && p >= 1 && p <= nP
        H.role(k) = string(ro{p});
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
function [C, curves, traces] = local_cycles(H, tr, f)
% One row per cycle with RESET or ramp holds.
cycs = unique(H.cyc((H.role == "rst" | H.role == "ramp") & isfinite(H.cyc) & H.cyc > 0));
n = numel(cycs);
nm = {'cyc', 'R_rst1', 'R_rstN', 'rh0_drift', 'R0', 'n_steps', 'V_last', 'dip1', 'V_rd', 'k_rd', 'V_abr', ...
      'k_abr', 't_sw', 'jump_pct', 'abr_Rpre', 'abr_Rpost', 'n_abr', 'V_big', 'big_ratio', 'R_end', ...
      'rh1_drift', 'R_fin', 'Imax_mA'};
C = array2table([cycs(:), NaN(n, numel(nm) - 1)], 'VariableNames', nm);
curves = cell(n, 1);
traces = cell(0, 1);
for i = 1:n
    c = cycs(i);
    k = local_sorted(H, "rst", c);
    if ~isempty(k)
        C.R_rst1(i) = H.R_post(k(1));
        C.R_rstN(i) = H.R_post(k(end));
    end
    k0 = local_sorted(H, "rhold0", c);
    if ~isempty(k0)
        C.rh0_drift(i) = local_drift(tr{k0(1)});
        C.R0(i) = H.R_post(k0(1));
    end
    kr = local_sorted(H, "ramp", c);
    kr = kr(isfinite(H.R_post(kr)));
    if isempty(kr); continue; end
    if ~isfinite(C.R0(i)); C.R0(i) = H.R_pre(kr(1)); end
    V = H.x1(kr);
    Rp = H.R_post(kr);
    Rq = H.R_pre(kr);
    C.n_steps(i) = numel(kr);
    C.V_last(i) = V(end);
    C.dip1(i) = Rp(1) / C.R0(i);
    C.Imax_mA(i) = max(H.Imax_mA(kr));
    j = find(Rp <= f * C.R0(i), 1);
    if ~isempty(j)
        C.V_rd(i) = V(j);
        C.k_rd(i) = j;
    end
    ev = false(numel(kr), 1);
    ts = NaN(numel(kr), 1);
    dl = NaN(numel(kr), 1);
    for j = 1:numel(kr)
        [ev(j), ts(j), dl(j)] = local_abrupt(tr{kr(j)});
    end
    C.n_abr(i) = sum(ev);
    j = find(ev, 1);
    if ~isempty(j)
        C.V_abr(i) = V(j);
        C.k_abr(i) = j;
        C.t_sw(i) = ts(j);
        C.jump_pct(i) = 100 * (exp(dl(j)) - 1);
        C.abr_Rpre(i) = Rq(j);
        C.abr_Rpost(i) = Rp(j);
        q = tr{kr(j)};
        traces{end + 1, 1} = [q(:, 1), q(:, 2) / q(1, 2)]; %#ok<AGROW>
    end
    lr = log(Rp ./ Rq);
    [mn, j] = min(lr);
    if isfinite(mn)
        C.V_big(i) = V(j);
        C.big_ratio(i) = exp(mn);
    end
    C.R_end(i) = Rp(end);
    curves{i} = [V, Rp / C.R0(i)];
    k1 = local_sorted(H, "rhold1", c);
    if ~isempty(k1)
        C.rh1_drift(i) = local_drift(tr{k1(1)});
        C.R_fin(i) = H.R_post(k1(1));
    end
end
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

function [ev, tsw, dlog] = local_abrupt(q)
% Largest drop of log R at bias within <= 2 samples (first 2 samples skipped);
% an event if the drop is > 5 % and > 8 robust SD of the sample-to-sample changes.
ev = false;
tsw = NaN;
dlog = NaN;
if size(q, 1) < 6; return; end
t = q(:, 1);
y = log(q(:, 2));
dy = diff(y);
s = 1.4826 * median(abs(dy - median(dy)));
d1 = [dy; NaN];
d2 = [y(3:end) - y(1:end - 2); NaN; NaN];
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
dlog = m;
ev = m < log(0.95) && m < -8 * s;
tsw = t(min(i, numel(t)));
end

function v = local_abr_cens(C, Vlist)
% Last ramp step at risk of an abrupt drop: V_last, except in cycles that
% switched by the read criterion without a detected abrupt drop (competing
% event), which are censored at the step before V_rd (NaN at the first step,
% so that S8_FIT drops the cycle).
v = C.V_last;
g = find(~isfinite(C.V_abr) & isfinite(C.V_rd));
for j = g(:).'
    k = find(abs(Vlist - C.V_rd(j)) < 1e-6, 1);
    if isempty(k) || k == 1
        v(j) = NaN;
    else
        v(j) = Vlist(k - 1);
    end
end
end

% ------------------------------------------------------------------------
function [L, S] = local_lines(T, H, C, A, M)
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
nC = height(C);
full = C.n_steps == numel(A.Vlist);
L{end + 1} = sprintf(['CYC %d cycles (%d with every ramp step); read after the last RESET hold median %.1f Ohm ' ...
                      '[%.1f %.1f]; read-hold drift before the ramp median %+.2f %%; R0 median %.1f Ohm [%.1f %.1f]; ' ...
                      'read after the first step / R0 median %.3f [%.3f %.3f]; last ramp read median %.1f Ohm ' ...
                      '[%.1f %.1f]; final read-hold drift median %+.2f %%; final read median %.1f Ohm'], nC, sum(full), ...
                     local_med(C.R_rstN), local_min(C.R_rstN), local_max(C.R_rstN), local_med(C.rh0_drift), ...
                     local_med(C.R0), local_min(C.R0), local_max(C.R0), local_med(C.dip1), local_min(C.dip1), ...
                     local_max(C.dip1), local_med(C.R_end), local_min(C.R_end), local_max(C.R_end), ...
                     local_med(C.rh1_drift), local_med(C.R_fin));
for i = 1:nC
    L{end + 1} = sprintf(['CYC %d: RESET reads %.1f -> %.1f Ohm, R0 %.1f Ohm (drift %+.2f %%), dip %.3f, V_rd %s, ' ...
                          'V_abr %s (t_sw %s s, jump %s %%, read %s -> %s Ohm, events %d), biggest read drop x%.3f at ' ...
                          '%s, last read %.1f Ohm, final %.1f Ohm'], C.cyc(i), C.R_rst1(i), C.R_rstN(i), C.R0(i), ...
                         C.rh0_drift(i), C.dip1(i), local_v(C.V_rd(i)), local_v(C.V_abr(i)), local_g(C.t_sw(i), 2), ...
                         local_g(C.jump_pct(i), 0), local_g(C.abr_Rpre(i), 1), local_g(C.abr_Rpost(i), 1), C.n_abr(i), ...
                         C.big_ratio(i), local_v(C.V_big(i)), C.R_end(i), C.R_fin(i)); %#ok<AGROW>
end
S = {};
S{end + 1} = local_fitline('SW read', sprintf('read <= %.2f x R0', A.f_rd), A.Frd, C.V_rd);
S{end + 1} = local_fitline('SW abrupt', 'abrupt drop at bias', A.Fab, C.V_abr);
hasA = isfinite(C.V_abr);
same = hasA & isfinite(C.V_rd) & abs(C.V_abr - C.V_rd) < 1e-9;
S{end + 1} = sprintf(['SW abrupt events: %d of %d cycles (%d events in all); t_sw median %s s [%s %s]; jump at bias ' ...
                      'median %s %%; read across the event step x%s; same step as V_rd in %d of %d; switched (read) ' ...
                      'without a detected abrupt drop in %d (censored for V_abr at the step before V_rd)'], sum(hasA), nC, ...
                     sum(C.n_abr, 'omitnan'), local_g(local_med(C.t_sw), 2), local_g(local_min(C.t_sw), 2), ...
                     local_g(local_max(C.t_sw), 2), local_g(local_med(C.jump_pct), 0), ...
                     local_g(local_med(C.abr_Rpost ./ C.abr_Rpre), 3), sum(same), sum(hasA), ...
                     sum(~hasA & isfinite(C.V_rd)));
S{end + 1} = sprintf('SW biggest single-step read drop: median x%.3f [%.3f %.3f]; at %s', local_med(C.big_ratio), ...
                     local_min(C.big_ratio), local_max(C.big_ratio), local_counts(C.V_big));
[b1, p1] = local_trend(C.V_rd, C.cyc);
[b2, p2] = local_trend(C.V_abr, C.cyc);
[b3, p3] = local_trend(log(C.R0), C.cyc);
[b4, p4] = local_trend(log(C.R_rstN), C.cyc);
[b5, p5] = local_trend(log(C.R_end), C.cyc);
S{end + 1} = sprintf(['TREND per cycle: V_rd %+.1f mV (p %.2g), V_abr %+.1f mV (p %.2g), R0 %+.2f %% (p %.2g), ' ...
                      'last RESET read %+.2f %% (p %.2g), last ramp read %+.2f %% (p %.2g)'], 1e3 * b1, p1, 1e3 * b2, ...
                     p2, 100 * b3, p3, 100 * b4, p4, 100 * b5, p5);
[r1, q1] = local_corr(C.V_rd, log(C.R0));
[r2, q2] = local_corr(C.V_rd, log(C.R_rstN));
[r3, q3] = local_corr(C.V_rd, C.dip1);
S{end + 1} = sprintf('CORR V_rd with log R0 r %.2f (p %.2g), with log last RESET read r %.2f (p %.2g), with dip r %.2f (p %.2g)', ...
                     r1, q1, r2, q2, r3, q3);
S{end + 1} = local_pbit(A.Frd);
L = [L, S];
end

function s = local_fitline(name, def, F, v)
s = sprintf(['%s (%s): %d of %d cycles switched, %d censored, %d at the first step; median %s [q25 %s, q75 %s], ' ...
             'w_iqr %s V; at %s; logistic V50 %s +- %s V (95 %% %s..%s), w %s +- %s V (%s..%s), label %s; ' ...
             'hazard fit V50 %s V, w %s V'], name, def, F.n_sw, F.n, F.n_cens, F.n_first, local_v(F.q50), ...
            local_v(F.q25), local_v(F.q75), local_g(F.w_iqr, 4), local_counts(v), local_g(F.V50, 4), ...
            local_g(F.V50_se, 4), local_g(F.V50_ci(1), 3), local_g(F.V50_ci(2), 3), local_g(F.w, 4), ...
            local_g(F.w_se, 4), local_g(F.w_ci(1), 3), local_g(F.w_ci(2), 3), F.label, local_g(F.hV50, 4), ...
            local_g(F.hw, 4));
end

function s = local_pbit(F)
% Loose reading of the read-based distribution as a p-bit curve.
switch F.label
    case 'ok'
        if F.w >= 0.02
            lab = 'broad (stochastic over >= 2 ramp steps)';
        elseif F.w >= 0.008
            lab = 'narrow (about one ramp step)';
        else
            lab = 'steep (below one ramp step)';
        end
        s = sprintf('PBIT read-based SET threshold: V50 %.3f V, w %.1f mV -> %s', F.V50, 1e3 * F.w, lab);
    case 'steep'
        s = sprintf('PBIT read-based SET threshold: every switch at %s -> deterministic at this resolution', ...
                    local_v(F.q50));
    otherwise
        s = sprintf('PBIT read-based SET threshold: label %s (median %s) -> no curve', F.label, local_v(F.q50));
end
end

% ------------------------------------------------------------------------
function png = local_plot(T, H, C, A, runDir, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nC = height(C);
cm = parula(max(nC, 2));
ax = nexttile(tl);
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
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:nC
    q = A.curves{i};
    if isempty(q); continue; end
    plot(ax, q(:, 1), q(:, 2), '-', 'Color', cm(i, :));
    if isfinite(C.V_rd(i))
        j = find(abs(q(:, 1) - C.V_rd(i)) < 1e-9, 1);
        plot(ax, q(j, 1), q(j, 2), 'o', 'Color', cm(i, :), 'MarkerSize', 4);
    end
end
yline(ax, A.f_rd, 'k--');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'ramp step bias [V]');
ylabel(ax, 'read after the step / R0');
title(ax, sprintf('read along the ramp (%d cycles, colour = cycle; o = V_{rd})', nC));
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(A.traces)
    q = A.traces{i};
    plot(ax, q(:, 1), q(:, 2), '-');
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in hold [s]');
ylabel(ax, 'R at bias / first sample');
title(ax, sprintf('first abrupt drop per cycle (%d cycles)', numel(A.traces)));
ax = nexttile(tl);
local_ecdf(ax, A.Frd, A.Vlist, [0 0.45 0.74], 'read');
hold(ax, 'on');
local_ecdf(ax, A.Fab, A.Vlist, [0.85 0.33 0.1], 'abrupt');
hold(ax, 'off');
grid(ax, 'on');
xlim(ax, [A.Vlist(1) - 0.02, A.Vlist(end) + 0.02]);
ylim(ax, [0 1]);
xlabel(ax, 'ramp step bias [V]');
ylabel(ax, 'fraction switched');
legend(ax, 'Location', 'northwest', 'FontSize', 7);
title(ax, sprintf('switching voltage: read V50 %s V, w %s V (%s)', local_g(A.Frd.V50, 3), local_g(A.Frd.w, 3), ...
                  A.Frd.label));
ax = nexttile(tl);
yyaxis(ax, 'left');
plot(ax, C.cyc, C.V_rd, 'o-', 'DisplayName', 'V_{rd}');
hold(ax, 'on');
plot(ax, C.cyc, C.V_abr, 's', 'DisplayName', 'V_{abr}');
hold(ax, 'off');
ylabel(ax, 'switching step bias [V]');
yyaxis(ax, 'right');
plot(ax, C.cyc, C.R0, '.-', 'DisplayName', 'R0');
hold(ax, 'on');
plot(ax, C.cyc, C.R_rstN, '^:', 'DisplayName', 'last RESET read');
plot(ax, C.cyc, C.R_end, 'v:', 'DisplayName', 'last ramp read');
hold(ax, 'off');
ylabel(ax, 'read [\Omega]');
grid(ax, 'on');
xlabel(ax, 'cycle');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, 'per cycle');
ax = nexttile(tl);
hz = A.Frd.haz;
u = hz.n_risk > 0;
plot(ax, hz.V(u), hz.h(u), 'o', 'DisplayName', 'read: switched / at risk');
hold(ax, 'on');
hb = A.Fab.haz;
ub = hb.n_risk > 0;
plot(ax, hb.V(ub), hb.h(ub), 's', 'DisplayName', 'abrupt: switched / at risk');
if isfinite(A.Frd.hV50)
    vv = linspace(A.Vlist(1), A.Vlist(end), 200);
    plot(ax, vv, 1 ./ (1 + exp(-(vv - A.Frd.hV50) / A.Frd.hw)), '-', 'DisplayName', 'read hazard fit');
end
for j = find(u).'
    text(ax, hz.V(j), min(hz.h(j) + 0.05, 1.02), sprintf('%d', hz.n_risk(j)), 'FontSize', 6, ...
         'HorizontalAlignment', 'center');
end
hold(ax, 'off');
grid(ax, 'on');
ylim(ax, [-0.02 1.08]);
xlabel(ax, 'ramp step bias [V]');
ylabel(ax, 'P(switch in this step | not yet)');
legend(ax, 'Location', 'northwest', 'FontSize', 7);
title(ax, 'per-step switching probability (numbers: at risk)');
title(tl, sprintf('Stage 8 %s (SET ramp): %s', A.tag, local_runname(runDir)), 'Interpreter', 'none');
png = fullfile(outDir, sprintf('%s_stage8.png', A.tag));
exportgraphics(fig, png, 'Resolution', 110);
end

function local_ecdf(ax, F, Vlist, col, name)
% Fraction switched at or below each step (censored cycles never count) and the fit.
if F.n == 0; return; end
hi = F.hi;
E = arrayfun(@(v) mean(isfinite(hi) & hi <= v + 1e-9), Vlist);
stairs(ax, [Vlist(1) - 0.02, Vlist], [0, E], '-', 'Color', col, 'LineWidth', 1.2, ...
       'DisplayName', sprintf('%s (%d of %d)', name, F.n_sw, F.n));
if isfinite(F.V50) && isfinite(F.w)
    hold(ax, 'on');
    vv = linspace(Vlist(1) - 0.02, Vlist(end) + 0.02, 200);
    plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), '--', 'Color', col, ...
         'DisplayName', sprintf('%s fit', name));
end
end

% ------------------------------------------------------------------------
function s = local_counts(v)
v = v(isfinite(v));
if isempty(v); s = 'none'; return; end
u = unique(round(v, 3));
s = strjoin(arrayfun(@(a) sprintf('%+.2f V x%d', a, sum(abs(v - a) < 1e-6)), u(:).', 'UniformOutput', false), ', ');
end

function s = local_v(v)
if isfinite(v); s = sprintf('%+.2f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function m = local_min(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = min(x); end
end

function m = local_max(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = max(x); end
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
if se > 0; p = local_p(b / se, df); end
end

function [r, p] = local_corr(x, y)
% Pearson r and its two-sided p (t with n - 2 df).
x = x(:);
y = y(:);
u = isfinite(x) & isfinite(y);
r = NaN;
p = NaN;
if sum(u) < 4 || std(x(u)) == 0 || std(y(u)) == 0; return; end
c = corrcoef(x(u), y(u));
r = c(1, 2);
df = sum(u) - 2;
t = r * sqrt(df / max(1 - r^2, eps));
p = local_p(t, df);
end

function p = local_p(t, df)
% Two-sided p of a t statistic (base MATLAB).
p = betainc(df / (df + t^2), df / 2, 0.5);
end

function s = local_runname(runDir)
[~, s] = fileparts(strip(char(runDir), 'right', filesep));
end
