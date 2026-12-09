function A = s10_analyze(runDir, M, outDir)
%S10_ANALYZE  Offline analysis of one stage 10 run (write test of the slow state) of the R4C5 campaign.
%   A = S10_ANALYZE(runDir, M, outDir) reads runDir/measurement_data.csv and M,
%   the run description of pbit_r4c5_stage10.m (or its JSON copy decoded with
%   jsondecode): tag, seq (one letter P / D / U per unit), ublk / upos / ulast
%   per unit (writes so far, probes since the last write, kind of the last
%   write), roles (check / rst / rhold0 / set / rhold1 / dwr / dws / uw), blk,
%   cyc (unit), x1 (bias), x2 (index of the hold within its role and unit) per
%   plan phase, cfg (f_rd, f_on, ramp.V). One row per hold (as s9_analyze), one
%   row per planned unit (has = 1 with hold data):
%     probe P: R_start = the read before the first RESET hold; R0 = the read
%       after the read hold (rh0_drift = its drift); dip1 = the first ramp read
%       / R0; V_on, V_rd, j_rd = bias (and position) of the first ramp hold
%       whose read is <= f_on / f_rd x R0; V_rdc = V_rd, or max(ramp.V) + 0.05
%       when the whole ramp ran without a read <= f_rd x R0 (censored); the
%       first abrupt drop of R at bias in a ramp hold (drop > 5 % within <= 2
%       samples and > 8 robust SD, as s9_analyze): V_abr, t_sw, jump_pct;
%       n_abr; R_end = the last ramp read; rh1_drift; R_fin = the final read;
%       n_set = ramp holds with a read;
%     down-write D: reads after the SET holds (n_set, r_first, r_med, r_last =
%       R_fin, r_min), n_abr = SET holds with an abrupt drop, t_sw = the median
%       switch time over them, Rb_end = R at bias at the end of the last SET;
%     up-write U: R_start, R_fin = the read after the staircase, Rb_first /
%       Rb_last = R at bias at the start of the first / end of the last hold,
%       n_set = staircase holds.
%   One row per write unit (effects): pre = the last probe before it; post1..3
%   = the probes after it before the next write; dV1 / dV3 = V_rdc(post1 /
%   post3) - V_rdc(pre); dR1 / dR3 = R_fin(post) / R_fin(pre) - 1; dR0_1 =
%   R0(post1) / R0(pre) - 1; relax = OLS slope of V_rdc over the positions of
%   the probes after the write; label (loose): down if dV1 <= -0.06 V or dR1
%   <= -15 %, up if dV1 >= +0.06 V or dR1 >= +15 %, mixed if both, none, n/a
%   without data. Exploration (loose labels only). Base MATLAB only. With
%   outDir: s10_holds.csv, s10_units.csv, s10_effects.csv, s10_summary.txt and
%   <tag>_stage10.png are written there.
%   A fields: tag, R_cal, seq, lines, summary, png, H, U, E (tables), curves
%   (per unit [bias, read / R0] of the ramp, empty for writes), dset (per unit
%   [repetition, read] after the D SET holds), dtr (per D SET hold [t, R at
%   bias]), dtru / dtrk / dtrev (unit, repetition, abrupt drop of every trace),
%   f_rd, f_on, Vcap.
if nargin < 3; outDir = ''; end
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
[H, tr] = local_holds(T);
H = local_map(H, M);
[U, X] = local_units(H, tr, M);
E = local_effects(U);
rc = NaN;
if isfield(M, 'R_cal') && ~isempty(M.R_cal); rc = double(M.R_cal); end
A = struct('tag', char(M.tag), 'R_cal', rc, 'seq', char(M.seq), 'lines', {{}}, 'summary', {{}}, 'png', '', ...
           'H', H, 'U', U, 'E', E, 'curves', {X.curves}, 'dset', {X.dset}, 'dtr', {X.dtr}, 'dtru', X.dtru, ...
           'dtrk', X.dtrk, 'dtrev', X.dtrev, 'f_rd', X.f, 'f_on', X.fo, 'Vcap', X.Vcap);
[A.lines, A.summary] = local_lines(T, H, U, E, M);
if isempty(outDir); return; end
if ~exist(outDir, 'dir'); mkdir(outDir); end
writetable(H, fullfile(outDir, 's10_holds.csv'));
writetable(U, fullfile(outDir, 's10_units.csv'));
writetable(E, fullfile(outDir, 's10_effects.csv'));
try
    A.png = local_plot(T, U, E, A, runDir, outDir);
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(outDir, 's10_summary.txt'), 'w');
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
% Role / block / unit / x1 / x2 of the plan phase of every hold.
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
function [U, X] = local_units(H, tr, M)
% One row per planned unit (see the help text); X: curves, dset, D SET traces.
seq = char(M.seq);
nU = numel(seq);
ub = local_num(M.ublk);
up = local_num(M.upos);
ul = char(M.ulast);
ul = ul(:);
rV = local_num(M.cfg.ramp.V);
X = struct('curves', {cell(nU, 1)}, 'dset', {cell(nU, 1)}, 'dtr', {cell(0, 1)}, 'dtru', zeros(0, 1), ...
           'dtrk', zeros(0, 1), 'dtrev', false(0, 1), 'f', double(M.cfg.f_rd), 'fo', double(M.cfg.f_on), ...
           'Vcap', round(max(rV) + 0.05, 3));
nm = {'unit', 'blk', 'pos', 'R_start', 'R0', 'rh0_drift', 'dip1', 'V_on', 'V_rd', 'j_rd', 'V_rdc', 'V_abr', ...
      't_sw', 'jump_pct', 'n_abr', 'R_end', 'rh1_drift', 'R_fin', 'n_set', 'r_first', 'r_med', 'r_last', ...
      'r_min', 'Rb_end', 'Rb_first', 'Rb_last', 'Imax_mA', 't0', 't1', 'has'};
U = array2table([(1:nU).', NaN(nU, numel(nm) - 1)], 'VariableNames', nm);
U.kind = string(cellstr(seq(:)));
U.last = repmat("-", nU, 1);
nl = min(nU, numel(ul));
U.last(1:nl) = string(cellstr(ul(1:nl)));
U.blk(1:min(nU, numel(ub))) = ub(1:min(nU, numel(ub)));
U.pos(1:min(nU, numel(up))) = up(1:min(nU, numel(up)));
U.has(:) = 0;
for u = 1:nU
    ku = find(H.cyc == u);
    if isempty(ku); continue; end
    U.has(u) = 1;
    U.t0(u) = min(H.t0(ku));
    U.t1(u) = max(H.t1(ku));
    U.Imax_mA(u) = max(H.Imax_mA(ku));
    switch seq(u)
        case 'P'
            [U, X] = local_probe(U, X, H, tr, u, rV);
        case 'D'
            [U, X] = local_down(U, X, H, tr, u);
        case 'U'
            U = local_up(U, H, u);
    end
end
end

function [U, X] = local_probe(U, X, H, tr, u, rV)
% Probe unit u: fast RESET, read hold (R0), ramp SET, read hold (R_fin).
kr = local_sorted(H, "rst", u);
if ~isempty(kr); U.R_start(u) = H.R_pre(kr(1)); end
k0 = local_sorted(H, "rhold0", u);
if ~isempty(k0)
    U.rh0_drift(u) = local_drift(tr{k0(1)});
    U.R0(u) = H.R_post(k0(1));
end
k1 = local_sorted(H, "rhold1", u);
if ~isempty(k1)
    U.rh1_drift(u) = local_drift(tr{k1(1)});
    U.R_fin(u) = H.R_post(k1(1));
end
ks = local_sorted(H, "set", u);
ks = ks(isfinite(H.R_post(ks)));
if isempty(ks); return; end
if ~isfinite(U.R0(u)); U.R0(u) = H.R_pre(ks(1)); end
V = H.x1(ks);
Rp = H.R_post(ks);
q = Rp / U.R0(u);
U.n_set(u) = numel(ks);
U.dip1(u) = q(1);
U.R_end(u) = Rp(end);
jr = find(q <= X.f, 1);
if ~isempty(jr)
    U.V_rd(u) = V(jr);
    U.j_rd(u) = jr;
    U.V_rdc(u) = V(jr);
elseif max(V) >= max(rV) - 1e-9
    U.V_rdc(u) = X.Vcap;                    % whole ramp without a read <= f_rd x R0 (censored)
end
jo = find(q <= X.fo, 1);
if ~isempty(jo); U.V_on(u) = V(jo); end
ev = false(numel(ks), 1);
ts = NaN(numel(ks), 1);
dl = NaN(numel(ks), 1);
for j = 1:numel(ks)
    [ev(j), ts(j), dl(j)] = local_abrupt(tr{ks(j)}, -1, 0.05);
end
U.n_abr(u) = sum(ev);
ja = find(ev, 1);
if ~isempty(ja)
    U.V_abr(u) = V(ja);
    U.t_sw(u) = ts(ja);
    U.jump_pct(u) = 100 * (exp(dl(ja)) - 1);
end
X.curves{u} = [V, q];
end

function [U, X] = local_down(U, X, H, tr, u)
% Down-write unit u: dw.n x [RESET holds, SET hold, check].
kr = local_sorted(H, "dwr", u);
if ~isempty(kr); U.R_start(u) = H.R_pre(kr(1)); end
kd = local_sorted(H, "dws", u);
if isempty(kd); return; end
rd = H.R_post(kd);
g = isfinite(rd);
U.n_set(u) = sum(g);
if any(g)
    r = rd(g);
    U.r_first(u) = r(1);
    U.r_med(u) = median(r);
    U.r_last(u) = r(end);
    U.r_min(u) = min(r);
    U.R_fin(u) = r(end);
end
U.Rb_end(u) = H.Rb1(kd(end));
ev = false(numel(kd), 1);
ts = NaN(numel(kd), 1);
for j = 1:numel(kd)
    [ev(j), ts(j)] = local_abrupt(tr{kd(j)}, -1, 0.05);
    q = tr{kd(j)};
    if ~isempty(q)
        X.dtr{end + 1, 1} = q;
        X.dtru(end + 1, 1) = u;
        X.dtrk(end + 1, 1) = H.x2(kd(j));
        X.dtrev(end + 1, 1) = ev(j);
    end
end
U.n_abr(u) = sum(ev);
if any(ev); U.t_sw(u) = median(ts(ev)); end
X.dset{u} = [H.x2(kd), rd];
end

function U = local_up(U, H, u)
% Up-write unit u: staircase RESET holds, then one check.
ku = local_sorted(H, "uw", u);
if isempty(ku); return; end
U.R_start(u) = H.R_pre(ku(1));
U.R_fin(u) = H.R_post(ku(end));
U.Rb_first(u) = H.Rb0(ku(1));
U.Rb_last(u) = H.Rb1(ku(end));
U.n_set(u) = numel(ku);
end

% ------------------------------------------------------------------------
function E = local_effects(U)
% One row per write unit (see the help text).
w = find(U.kind ~= "P");
n = numel(w);
nm = {'write', 'unit', 'pre', 'post1', 'post2', 'post3', 'V_pre', 'V_post1', 'V_post2', 'V_post3', 'dV1', ...
      'dV3', 'R_pre', 'R_post1', 'R_post2', 'R_post3', 'dR1', 'dR3', 'dR0_1', 'relax'};
E = array2table([(1:n).', w(:), NaN(n, numel(nm) - 2)], 'VariableNames', nm);
E.kind = U.kind(w);
E.label = repmat("n/a", n, 1);
isP = U.kind == "P" & U.has > 0;
V = U.V_rdc;
R = U.R_fin;
for i = 1:n
    u = w(i);
    p = find(isP & U.unit < u, 1, 'last');
    nx = find(U.kind ~= "P" & U.unit > u, 1);
    if isempty(nx); nx = height(U) + 1; end
    po = find(isP & U.unit > u & U.unit < nx);
    po = po(1:min(3, numel(po)));
    if ~isempty(p)
        E.pre(i) = p;
        E.V_pre(i) = V(p);
        E.R_pre(i) = R(p);
    end
    for j = 1:numel(po)
        E.(sprintf('post%d', j))(i) = po(j);
        E.(sprintf('V_post%d', j))(i) = V(po(j));
        E.(sprintf('R_post%d', j))(i) = R(po(j));
    end
    if ~isempty(po)
        E.dV1(i) = E.V_post1(i) - E.V_pre(i);
        E.dR1(i) = E.R_post1(i) / E.R_pre(i) - 1;
        if ~isempty(p); E.dR0_1(i) = U.R0(po(1)) / U.R0(p) - 1; end
        E.relax(i) = local_slope(U.pos(po), V(po));
    end
    if numel(po) >= 3
        E.dV3(i) = E.V_post3(i) - E.V_pre(i);
        E.dR3(i) = E.R_post3(i) / E.R_pre(i) - 1;
    end
    E.label(i) = local_label(E.dV1(i), E.dR1(i));
end
end

function s = local_label(dV, dR)
% Loose effect label of one write (see the help text).
if ~isfinite(dV) && ~isfinite(dR); s = "n/a"; return; end
dn = (isfinite(dV) && dV <= -0.06 + 1e-9) || (isfinite(dR) && dR <= -0.15);
upw = (isfinite(dV) && dV >= 0.06 - 1e-9) || (isfinite(dR) && dR >= 0.15);
if dn && upw
    s = "mixed";
elseif dn
    s = "down";
elseif upw
    s = "up";
else
    s = "none";
end
end

function b = local_slope(x, y)
% OLS slope of y on x (NaN with fewer than 2 finite points or no spread).
x = x(:);
y = y(:);
u = isfinite(x) & isfinite(y);
x = x(u);
y = y(u);
b = NaN;
if numel(x) < 2 || max(x) - min(x) <= 0; return; end
c = [ones(numel(x), 1), x] \ y;
b = c(2);
end

% ------------------------------------------------------------------------
function [L, S] = local_lines(T, H, U, E, M)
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
seq = char(M.seq);
L{end + 1} = sprintf('SEQ planned %s (%d probes, %d D, %d U), %d units with data', seq, sum(seq == 'P'), ...
                     sum(seq == 'D'), sum(seq == 'U'), sum(U.has > 0));
for u = 1:height(U)
    if U.has(u) == 0; continue; end
    switch char(U.kind(u))
        case 'P'; L{end + 1} = local_prbline(U(u, :)); %#ok<AGROW>
        case 'D'; L{end + 1} = local_dwline(U(u, :)); %#ok<AGROW>
        case 'U'; L{end + 1} = local_uwline(U(u, :)); %#ok<AGROW>
    end
end
for i = 1:height(E)
    L{end + 1} = local_effline(E(i, :)); %#ok<AGROW>
end
S = local_summary(U, E);
L = [L, S];
end

function s = local_prbline(c)
% One line per probe unit (c: one row of U).
s = sprintf(['PRB %d (block %d, pos %d, after %s): start %s, R0 %s Ohm (drift %s %%), dip %s, V_on %s, ' ...
             'V_rd %s (hold %s), V_rdc %s, V_abr %s (t_sw %s s, jump %s %%, events %s), last ramp read %s, ' ...
             'final %s Ohm (drift %s %%), max |I| %.1f mA'], c.unit, c.blk, c.pos, c.last, local_g(c.R_start, 1), ...
            local_g(c.R0, 1), local_sg(c.rh0_drift, 2), local_g(c.dip1, 3), local_v(c.V_on), local_v(c.V_rd), ...
            local_g(c.j_rd, 0), local_v(c.V_rdc), local_v(c.V_abr), local_g(c.t_sw, 2), local_g(c.jump_pct, 0), ...
            local_g(c.n_abr, 0), local_g(c.R_end, 1), local_g(c.R_fin, 1), local_sg(c.rh1_drift, 2), c.Imax_mA);
end

function s = local_dwline(c)
% One line per down-write unit.
s = sprintf(['DW %d (block %d): read before %s Ohm; reads after the SET holds first %s, median %s, last %s, ' ...
             'min %s Ohm (%s holds); abrupt drops %s (median t_sw %s s); R at bias at the end %s Ohm; ' ...
             'max |I| %.1f mA'], c.unit, c.blk, local_g(c.R_start, 1), local_g(c.r_first, 1), local_g(c.r_med, 1), ...
            local_g(c.r_last, 1), local_g(c.r_min, 1), local_g(c.n_set, 0), local_g(c.n_abr, 0), ...
            local_g(c.t_sw, 2), local_g(c.Rb_end, 1), c.Imax_mA);
end

function s = local_uwline(c)
% One line per up-write unit.
s = sprintf(['UW %d (block %d): read before %s Ohm, after %s Ohm (%s holds); R at bias first %s, last %s Ohm; ' ...
             'max |I| %.1f mA'], c.unit, c.blk, local_g(c.R_start, 1), local_g(c.R_fin, 1), local_g(c.n_set, 0), ...
            local_g(c.Rb_first, 1), local_g(c.Rb_last, 1), c.Imax_mA);
end

function s = local_effline(e)
% One line per write (e: one row of E).
s = sprintf(['EFF %d (%s, unit %d): pre probe %s V_rdc %s R_fin %s Ohm; post1 %s V_rdc %s R_fin %s Ohm; ' ...
             'post3 %s V_rdc %s R_fin %s Ohm; dV1 %s V, dV3 %s V, dR1 %s %%, dR3 %s %%, dR0 %s %%, ' ...
             'relax %s V/probe -> %s'], e.write, e.kind, e.unit, local_g(e.pre, 0), local_v(e.V_pre), ...
            local_g(e.R_pre, 1), local_g(e.post1, 0), local_v(e.V_post1), local_g(e.R_post1, 1), ...
            local_g(e.post3, 0), local_v(e.V_post3), local_g(e.R_post3, 1), local_sg(e.dV1, 2), ...
            local_sg(e.dV3, 2), local_sg(100 * e.dR1, 1), local_sg(100 * e.dR3, 1), local_sg(100 * e.dR0_1, 1), ...
            local_sg(e.relax, 3), e.label);
end

function S = local_summary(U, E)
% WRITE / SEP / RELAX / TREND lines (also A.summary).
S = {};
for kd = 'DU'
    g = E.kind == string(kd);
    lab = E.label(g);
    S{end + 1} = sprintf(['WRITE %s: %d writes, labels down %d / none %d / up %d / mixed %d / n/a %d; ' ...
                          'median dV1 %s V, dV3 %s V, dR1 %s %%, dR3 %s %%'], kd, sum(g), sum(lab == "down"), ...
                         sum(lab == "none"), sum(lab == "up"), sum(lab == "mixed"), sum(lab == "n/a"), ...
                         local_sg(local_med(E.dV1(g)), 2), local_sg(local_med(E.dV3(g)), 2), ...
                         local_sg(100 * local_med(E.dR1(g)), 1), local_sg(100 * local_med(E.dR3(g)), 1)); %#ok<AGROW>
end
gD = E.kind == "D";
gU = E.kind == "U";
vD = local_fin(E.V_post1(gD));
vU = local_fin(E.V_post1(gU));
rD = local_fin(E.R_post1(gD));
rU = local_fin(E.R_post1(gU));
S{end + 1} = sprintf(['SEP post1 V_rdc after D %s V, after U %s V: separation (median U - median D) %s V, ' ...
                      'gap (min U - max D) %s V; post1 final read after D %s, after U %s Ohm: separation %s, ' ...
                      'gap %s Ohm'], local_list(vD, 2), local_list(vU, 2), ...
                     local_sg(local_med(vU) - local_med(vD), 2), local_sg(local_gap(vD, vU), 2), ...
                     local_list(rD, 1), local_list(rU, 1), local_sg(local_med(rU) - local_med(rD), 1), ...
                     local_sg(local_gap(rD, rU), 1));
S{end + 1} = sprintf(['RELAX V_rdc slope over the probes after a write: after D median %s V/probe (%d writes), ' ...
                      'after U median %s V/probe (%d writes)'], local_sg(local_med(E.relax(gD)), 3), ...
                     sum(isfinite(E.relax(gD))), local_sg(local_med(E.relax(gU)), 3), sum(isfinite(E.relax(gU))));
P = U.kind == "P" & U.has > 0;
[b1, p1] = local_trend(log(U.R0(P)), U.unit(P));
[b2, p2] = local_trend(log(U.R_fin(P)), U.unit(P));
[b3, p3] = local_trend(U.V_rdc(P), U.unit(P));
S{end + 1} = sprintf(['TREND per unit over the probes: R0 %+.2f %% (p %.2g), final read %+.2f %% (p %.2g), ' ...
                      'V_rdc %+.4f V (p %.2g)'], 100 * b1, p1, 100 * b2, p2, b3, p3);
end

function v = local_fin(v)
v = v(isfinite(v));
v = v(:).';
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function g = local_gap(lo, hi)
% min(hi) - max(lo): > 0 when the two sets do not overlap (hi above lo).
if isempty(lo) || isempty(hi); g = NaN; else; g = min(hi) - max(lo); end
end

function s = local_list(v, d)
if isempty(v); s = '[]'; return; end
s = ['[' strjoin(arrayfun(@(x) sprintf(sprintf('%%.%df', d), x), v, 'UniformOutput', false), ' ') ']'];
end

% ------------------------------------------------------------------------
function png = local_plot(T, U, E, A, runDir, outDir)
fig = figure('Visible', 'off', 'Position', [40 40 1650 920], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
P = U.kind == "P" & U.has > 0;
D = U.kind == "D" & U.has > 0;
% 1: all reads vs time, write units shaded
ax = nexttile(tl);
ok = T.instrument_status == "ok";
R = T.resistance_Ohm;
rd = T.sample_kind == "read" & ok & isfinite(R) & R > 0;
tR = T.timestamp_s(rd) / 60;
vR = R(rd);
semilogy(ax, tR, vR, '.', 'Color', [0.35 0.35 0.35], 'MarkerSize', 4, 'HandleVisibility', 'off');
hold(ax, 'on');
if ~isempty(vR)
    yl = [0.9 * min(vR), 1.1 * max(vR)];
    ylim(ax, yl);
    for u = 1:height(U)
        if U.has(u) == 0 || U.kind(u) == "P"; continue; end
        patch(ax, [U.t0(u) U.t1(u) U.t1(u) U.t0(u)] / 60, [yl(1) yl(1) yl(2) yl(2)], local_col(U.kind(u)), ...
              'FaceAlpha', 0.20, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
end
plot(ax, NaN, NaN, 's', 'MarkerFaceColor', local_col("D"), 'MarkerEdgeColor', 'none', 'MarkerSize', 10, ...
     'DisplayName', 'D write');
plot(ax, NaN, NaN, 's', 'MarkerFaceColor', local_col("U"), 'MarkerEdgeColor', 'none', 'MarkerSize', 10, ...
     'DisplayName', 'U write');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'time [min]');
ylabel(ax, 'read at -10 mV [\Omega]');
legend(ax, 'Location', 'best', 'FontSize', 7);
title(ax, sprintf('all reads (sequence %s)', A.seq));
% 2: V_rd per probe vs unit
ax = nexttile(tl);
yyaxis(ax, 'left');
hold(ax, 'on');
for u = find(P).'
    cc = local_col(U.last(u));
    if isfinite(U.V_rd(u))
        plot(ax, u, U.V_rd(u), 'o', 'Color', cc, 'MarkerFaceColor', cc, 'MarkerSize', 7, 'LineStyle', 'none');
    elseif isfinite(U.V_rdc(u))
        plot(ax, u, U.V_rdc(u), '^', 'Color', cc, 'MarkerSize', 8, 'LineWidth', 1.2, 'LineStyle', 'none');
    end
    if isfinite(U.V_on(u))
        plot(ax, u, U.V_on(u), '.', 'Color', cc, 'MarkerSize', 12, 'LineStyle', 'none');
    end
end
for u = find(U.kind ~= "P").'
    xline(ax, u, '-', char(U.kind(u)), 'Color', local_col(U.kind(u)), 'LineWidth', 1.5);
end
hold(ax, 'off');
ylabel(ax, 'V_{rd} (filled o, \Delta censored), V_{on} (.) [V]');
yyaxis(ax, 'right');
hold(ax, 'on');
plot(ax, U.unit(P), U.R_fin(P), 's:', 'MarkerSize', 5);
plot(ax, U.unit(D), U.r_last(D), 'd', 'MarkerSize', 7, 'LineStyle', 'none');
hold(ax, 'off');
ylabel(ax, 'final read of the probe (s), last D SET read (d) [\Omega]');
grid(ax, 'on');
xlabel(ax, 'unit');
xlim(ax, [0.5, height(U) + 0.5]);
title(ax, 'per probe (colour = last write: grey none, blue D, red U)');
% 3: ramp curves
ax = nexttile(tl);
hold(ax, 'on');
sty = {'-', '--', ':', '-.'};
for u = find(P).'
    q = A.curves{u};
    if isempty(q); continue; end
    plot(ax, q(:, 1), q(:, 2), sty{min(max(U.pos(u), 1), 4)}, 'Color', local_col(U.last(u)), 'LineWidth', 1.1, ...
         'HandleVisibility', 'off');
end
for j = 1:3
    plot(ax, NaN, NaN, sty{j}, 'Color', 'k', 'DisplayName', sprintf('probe %d after the write', j));
end
yline(ax, A.f_rd, 'k--', 'HandleVisibility', 'off');
yline(ax, A.f_on, 'k:', 'HandleVisibility', 'off');
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'ramp bias [V]');
ylabel(ax, 'read after the hold / R0');
legend(ax, 'Location', 'southwest', 'FontSize', 7);
title(ax, 'ramp SET curves (colour = last write)');
% 4: reads after the D SET holds
ax = nexttile(tl);
hold(ax, 'on');
dl = find(D).';
cm = lines(max(numel(dl), 1));
for i = 1:numel(dl)
    q = A.dset{dl(i)};
    if isempty(q); continue; end
    plot(ax, q(:, 1), q(:, 2), 'o-', 'Color', cm(i, :), 'DisplayName', sprintf('D unit %d', dl(i)));
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 'SET repetition in the D write');
ylabel(ax, 'read after the SET hold [\Omega]');
if ~isempty(dl); legend(ax, 'Location', 'best', 'FontSize', 7); end
title(ax, 'D write: reads after the direct SETs');
% 5: R at bias in the D SET holds
ax = nexttile(tl);
hold(ax, 'on');
for i = 1:numel(A.dtr)
    q = A.dtr{i};
    j = find(dl == A.dtru(i), 1);
    if isempty(j); j = 1; end
    lw = 0.7;
    if A.dtrev(i); lw = 1.8; end
    plot(ax, q(:, 1), q(:, 2), '-', 'Color', cm(j, :), 'LineWidth', lw);
end
hold(ax, 'off');
grid(ax, 'on');
xlabel(ax, 't in hold [s]');
ylabel(ax, 'R at bias [\Omega]');
title(ax, sprintf('D SET holds: R at bias (%d holds, %d abrupt = thick)', numel(A.dtr), sum(A.dtrev)));
% 6: effect of every write
ax = nexttile(tl);
n = height(E);
yyaxis(ax, 'left');
if n > 0
    b = bar(ax, 1:n, E.dV1, 0.6, 'FaceColor', 'flat');
    for i = 1:n
        b.CData(i, :) = local_col(E.kind(i));
    end
end
yline(ax, [-0.06 0.06], 'k:');
ylabel(ax, 'dV_{rd} at the first probe after the write [V]');
yyaxis(ax, 'right');
if n > 0
    plot(ax, 1:n, 100 * E.dR1, 'kd', 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerSize', 7, 'LineStyle', 'none');
    set(ax, 'XTick', 1:n, 'XTickLabel', cellstr(E.kind + " " + E.label));
end
ylabel(ax, 'dR_{fin} at the first probe [%]');
xlim(ax, [0.4, max(n, 1) + 0.6]);
grid(ax, 'on');
xlabel(ax, 'write (kind, label)');
title(ax, 'effect of every write (bars dV_{rd}, diamonds dR_{fin})');
title(tl, sprintf('Stage 10 %s (write test): %s', A.tag, local_runname(runDir)), 'Interpreter', 'none');
png = fullfile(outDir, sprintf('%s_stage10.png', A.tag));
exportgraphics(fig, png, 'Resolution', 110);
end

function c = local_col(k)
switch char(k)
    case 'D'; c = [0.10 0.40 0.85];
    case 'U'; c = [0.85 0.15 0.10];
    otherwise; c = [0.45 0.45 0.45];
end
end

% ------------------------------------------------------------------------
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
% changes (as s9_analyze). dlog is the change of log R.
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

function s = local_v(v)
if isfinite(v); s = sprintf('%+.2f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end

function s = local_sg(v, d)
if isfinite(v); s = sprintf(sprintf('%%+.%df', d), v); else; s = 'NaN'; end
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
