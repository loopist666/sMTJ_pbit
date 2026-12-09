function S = pbit_noise_survey(runDir, outDir, opt)
%PBIT_NOISE_SURVEY  R(V), noise and reference reads of one p-bit noise-survey run.
%
%   S = PBIT_NOISE_SURVEY(runDir)               analysis only (no files)
%   S = PBIT_NOISE_SURVEY(runDir, outDir)       also writes noise_survey.png,
%                                               noise_survey_holds.csv,
%                                               noise_survey_reads.csv and
%                                               noise_survey_summary.txt
%   S = PBIT_NOISE_SURVEY(runDir, outDir, opt)
%
%   runDir is a RUN_PBIT_TEST run directory (measurement_data.csv). For every
%   constant-bias hold (bias samples grouped by hold_index, samples after
%   settle_s):
%       R_med, I_med; sigma_rel = std / mean of R after removing a linear
%       trend; drift = that trend in % per minute; lag1 = lag-1
%       autocorrelation of the detrended R; sigma_I = std of the detrended
%       current [A]; psd_slope = slope of log PSD against log f between f_lo
%       and f_hi (relative R, uniform resampling, n_seg Hann segments
%       averaged; 0 white, -1 1/f, -2 above a Lorentzian corner); psd_1Hz;
%       RTN by PBIT_LEVELS twice: default settings (p-bit grade, step >= 10 %)
%       and min_rel_step = small_step (small fluctuators); R_pre / R_post =
%       the reads just before / after the hold; excess = sigma_rel above
%       excess_factor x the median over holds, or lag1 above excess_lag1
%       (this also catches switching too rare for PBIT_LEVELS).
%   R(V): each hold's G = 1 / R_med is divided by the G of the read just
%   before it (a state change between holds cancels) and fitted as
%   c0 (1 + a V + b V^2) over the holds without RTN (p-bit grade or small:
%   the median of a switching hold mixes two states) and without compliance
%   hits (a clamped current is not the device's) whose reads before and
%   after agree within state_tol, when they cover at least 3 biases spanning
%   min_fit_span_V (no fit over a narrow window such as a map). b > 0: the
%   conductance rises with |V| (tunnel-like); b near 0: ohmic; b < 0: it
%   falls (heating of a metallic path).
%   Reads: the reads at cfg.read.voltage (sample_kind 'read') in order, each
%   with the bias of the hold just before it; prog.dR_pct = mean read after
%   positive holds minus mean read after negative holds, in % of the mean,
%   with prog.z = that difference over its standard error; the paired form
%   uses the change between two consecutive reads with exactly one hold
%   between them (prog.pair_pos_pct / pair_neg_pct = mean change in % across
%   positive / negative holds, pair_d_pct = their difference, pair_z = that
%   over its standard error), so a drift common to both polarities cancels;
%   jumps = changes between consecutive reads above jump_tol, with the hold
%   before each.
%   sigma_I nearly constant over holds on one current range points to an
%   instrument-limited floor; sigma_rel nearly constant points to resistance
%   (or source) fluctuations. Without a reference resistor the instrument
%   floor is not calibrated.
%
%   opt (defaults): settle_s 0.5, f_lo 0.1, f_hi 3, n_seg 3, small_step 0.005,
%   min_points 20, excess_factor 5, excess_lag1 0.5, state_tol 0.01,
%   jump_tol 0.01, min_fit_span_V 0.1, title ''.
%
%   S fields: holds (table), reads (table), fit (G0_S, a_perV, b_perV2, R0_Ohm,
%   n, used, g_norm, n_bias, span_V), prog (dR_pct, z, n_pos, n_neg,
%   pair_pos_pct, pair_neg_pct, pair_d_pct, pair_z, n_pair_pos, n_pair_neg),
%   jumps (table), lines (cell of summary lines), files.
%
%   See also RUN_PBIT_TEST, PBIT_LEVELS, PBIT_REPORT, PBIT_R4C5_PLANS.

if nargin < 2; outDir = ''; end
if nargin < 3; opt = struct(); end
o = local_opt(opt);
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
ok = T.instrument_status == "ok";
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
ids = unique(T.hold_index(b)).';
H = local_holds(T, b, ids, o);
Rd = local_reads(T, ok, H);
H = local_prepost(H, Rd, o);
S = struct('holds', H, 'reads', Rd, 'fit', local_fit(H, o), 'prog', local_prog(Rd, H), ...
           'jumps', local_jumps(Rd, o), 'lines', {{}}, 'files', {{}});
S.lines = local_lines(S, runDir, o);
if ~isempty(outDir)
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    writetable(H, fullfile(outDir, 'noise_survey_holds.csv'));
    writetable(Rd, fullfile(outDir, 'noise_survey_reads.csv'));
    f = fullfile(outDir, 'noise_survey_summary.txt');
    fid = fopen(f, 'w');
    fprintf(fid, '%s\n', S.lines{:});
    fclose(fid);
    S.files = {fullfile(outDir, 'noise_survey_holds.csv'), fullfile(outDir, 'noise_survey_reads.csv'), f};
    try
        S.files{end + 1} = local_plot(T, b, S, o, fullfile(outDir, 'noise_survey.png'));
    catch ex
        S.lines{end + 1} = ['plot failed: ' ex.message];
    end
end
end

% ------------------------------------------------------------------------
function o = local_opt(opt)
o = struct('settle_s', 0.5, 'f_lo', 0.1, 'f_hi', 3, 'n_seg', 3, 'small_step', 0.005, ...
           'min_points', 20, 'excess_factor', 5, 'excess_lag1', 0.5, 'state_tol', 0.01, ...
           'jump_tol', 0.01, 'min_fit_span_V', 0.1, 'title', '');
f = fieldnames(opt);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'pbit_noise_survey:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opt.(f{k});
end
end

function H = local_holds(T, b, ids, o)
n = numel(ids);
z = NaN(n, 1);
H = table(ids(:), z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, 'VariableNames', ...
    {'hold_index', 'bias_V', 't_start_s', 'n_points', 'R_med_Ohm', 'I_med_A', 'sigma_rel', ...
     'sigma_I_A', 'drift_pct_per_min', 'lag1', 'psd_slope', 'psd_1Hz_per_Hz', 'n_hits', ...
     'rtn', 'rtn_n_trans', 'rtn_step', 'rtn_small', 'small_n_trans', 'small_step', ...
     'R_low_Ohm', 'R_high_Ohm'});
for k = 1:n
    s = b & T.hold_index == ids(k);
    V = T.bias_V(find(s, 1));
    t = T.t_hold_s(s);
    R = T.resistance_Ohm(s);
    I = T.measured_current_A(s);
    H.bias_V(k) = V;
    H.t_start_s(k) = min(T.timestamp_s(s));
    H.n_hits(k) = sum(T.compliance_hit(s) > 0);
    u = t >= o.settle_s & isfinite(R) & R > 0 & isfinite(I);
    t = t(u); R = R(u); I = I(u);
    [t, iu] = unique(t);
    R = R(iu); I = I(iu);
    H.n_points(k) = numel(t);
    if numel(t) < o.min_points; continue; end
    H.R_med_Ohm(k) = median(R);
    H.I_med_A(k) = median(I);
    pr = polyfit(t - t(1), R, 1);
    dR = R - polyval(pr, t - t(1));
    H.sigma_rel(k) = std(dR) / mean(R);
    H.drift_pct_per_min(k) = 100 * pr(1) * 60 / mean(R);
    pi1 = polyfit(t - t(1), I, 1);
    H.sigma_I_A(k) = std(I - polyval(pi1, t - t(1)));
    a = dR(1:end - 1); c = dR(2:end);
    H.lag1(k) = sum(a .* c) / sqrt(sum(a .^ 2) * sum(c .^ 2));
    [H.psd_slope(k), H.psd_1Hz_per_Hz(k)] = local_psd(t, dR / mean(R), o);
    L1 = pbit_levels(R, t);
    H.rtn(k) = double(L1.switching);
    H.rtn_n_trans(k) = L1.n_trans;
    H.rtn_step(k) = L1.rel_step;
    H.R_low_Ohm(k) = L1.R_low_Ohm;
    H.R_high_Ohm(k) = L1.R_high_Ohm;
    L2 = pbit_levels(R, t, struct('min_rel_step', o.small_step));
    H.rtn_small(k) = double(L2.switching);
    H.small_n_trans(k) = L2.n_trans;
    H.small_step(k) = L2.rel_step;
end
end

function [slope, p1] = local_psd(t, x, o)
% Averaged one-sided periodogram of x(t) resampled on a uniform grid.
slope = NaN; p1 = NaN;
dt = median(diff(t));
if ~(dt > 0); return; end
tg = (t(1):dt:t(end)).';
xg = interp1(t, x, tg, 'linear');
m = floor(numel(xg) / o.n_seg);
if m < 16; return; end
w = 0.5 - 0.5 * cos(2 * pi * (0:m - 1).' / m);
fs = 1 / dt;
nf = floor(m / 2);
P = zeros(nf, 1);
for s = 1:o.n_seg
    seg = xg((s - 1) * m + (1:m));
    seg = seg - mean(seg);
    X = fft(w .* seg);
    P = P + 2 * abs(X(2:nf + 1)) .^ 2 / (fs * sum(w .^ 2));
end
P = P / o.n_seg;
f = (1:nf).' * fs / m;
sel = f >= o.f_lo & f <= min(o.f_hi, 0.9 * fs / 2) & P > 0;
if nnz(sel) >= 4
    q = polyfit(log10(f(sel)), log10(P(sel)), 1);
    slope = q(1);
end
near = abs(f - 1) <= 0.25 & P > 0;
if any(near); p1 = mean(P(near)); end
end

function Rd = local_reads(T, ok, H)
r = find(T.sample_kind == "read" & ok);
n = numel(r);
z = NaN(n, 1);
Rd = table((1:n).', z, z, z, z, z, 'VariableNames', ...
           {'read_index', 'timestamp_s', 'R_read_Ohm', 'compliance_hit', 'prev_hold_index', 'prev_bias_V'});
for k = 1:n
    Rd.timestamp_s(k) = T.timestamp_s(r(k));
    Rd.R_read_Ohm(k) = T.resistance_Ohm(r(k));
    Rd.compliance_hit(k) = T.compliance_hit(r(k));
    h = T.hold_index(r(k));
    Rd.prev_hold_index(k) = h;
    j = find(H.hold_index == h, 1);
    if ~isempty(j); Rd.prev_bias_V(k) = H.bias_V(j); end
end
end

function H = local_prepost(H, Rd, o)
% The reads just before / after every hold (reads sit between holds) and the
% excess-noise flag.
n = height(H);
H.R_pre_Ohm = NaN(n, 1);
H.R_post_Ohm = NaN(n, 1);
u = isfinite(Rd.R_read_Ohm) & Rd.compliance_hit == 0;
t = Rd.timestamp_s(u);
r = Rd.R_read_Ohm(u);
for k = 1:n
    j = find(t < H.t_start_s(k), 1, 'last');
    if ~isempty(j); H.R_pre_Ohm(k) = r(j); end
    j = find(t > H.t_start_s(k), 1, 'first');
    if ~isempty(j); H.R_post_Ohm(k) = r(j); end
end
base = median(H.sigma_rel, 'omitnan');
H.excess = double(H.sigma_rel > o.excess_factor * base | H.lag1 > o.excess_lag1);
end

function F = local_fit(H, o)
% G per read before the hold, fitted as c0 (1 + a V + b V^2); holds with RTN
% (p-bit grade or small: the median of a switching hold mixes two states),
% with compliance hits (V / I of a clamped current is not the device) or
% with a read change across the hold above state_tol left out (a missing
% read after the hold counts as no change). No fit unless the holds used
% cover at least 3 biases spanning min_fit_span_V: over a narrow window (a
% map) c0, a and b are not determined.
n = height(H);
F = struct('G0_S', NaN, 'a_perV', NaN, 'b_perV2', NaN, 'R0_Ohm', NaN, 'n', 0, ...
           'used', false(n, 1), 'g_norm', NaN(n, 1), 'n_bias', 0, 'span_V', 0);
g = H.R_pre_Ohm ./ H.R_med_Ohm;
stable = ~(abs(H.R_post_Ohm ./ H.R_pre_Ohm - 1) > o.state_tol);
u = isfinite(g) & isfinite(H.bias_V) & H.rtn == 0 & H.rtn_small == 0 & H.n_hits == 0 & stable;
F.used = u;
F.n = nnz(u);
F.n_bias = numel(unique(H.bias_V(u)));
if F.n > 0; F.span_V = max(H.bias_V(u)) - min(H.bias_V(u)); end
if F.n < 3 || F.n_bias < 3 || F.span_V < o.min_fit_span_V; return; end
V = H.bias_V(u);
c = [ones(F.n, 1), V, V .^ 2] \ g(u);
F.a_perV = c(2) / c(1);
F.b_perV2 = c(3) / c(1);
F.R0_Ohm = median(H.R_pre_Ohm(u)) / c(1);
F.G0_S = 1 / F.R0_Ohm;
F.g_norm = g / c(1);
end

function P = local_prog(Rd, H)
% Unpaired: mean read after + holds minus mean read after - holds. Paired:
% the change between two consecutive valid reads with exactly one hold
% between them, mean over + holds minus mean over - holds (a drift common to
% both polarities cancels). Each with z = difference / standard error.
P = struct('dR_pct', NaN, 'z', NaN, 'n_pos', 0, 'n_neg', 0, 'pair_pos_pct', NaN, ...
           'pair_neg_pct', NaN, 'pair_d_pct', NaN, 'pair_z', NaN, 'n_pair_pos', 0, 'n_pair_neg', 0);
u = isfinite(Rd.R_read_Ohm) & Rd.compliance_hit == 0;
pos = Rd.R_read_Ohm(u & Rd.prev_bias_V > 0);
neg = Rd.R_read_Ohm(u & Rd.prev_bias_V < 0);
P.n_pos = numel(pos);
P.n_neg = numel(neg);
if P.n_pos >= 2 && P.n_neg >= 2
    m = mean([pos; neg]);
    d = mean(pos) - mean(neg);
    P.dR_pct = 100 * d / m;
    P.z = d / sqrt(var(pos) / P.n_pos + var(neg) / P.n_neg);
end
k = find(u);
k = k(:);
if numel(k) < 2; return; end
h0 = Rd.prev_hold_index(k(1:end - 1));
h1 = Rd.prev_hold_index(k(2:end));
nh = arrayfun(@(a, c) nnz(H.hold_index > a & H.hold_index <= c), h0, h1);
dr = 100 * (Rd.R_read_Ohm(k(2:end)) ./ Rd.R_read_Ohm(k(1:end - 1)) - 1);
v = Rd.prev_bias_V(k(2:end));
dp = dr(nh == 1 & v > 0);
dn = dr(nh == 1 & v < 0);
P.n_pair_pos = numel(dp);
P.n_pair_neg = numel(dn);
if P.n_pair_pos >= 2 && P.n_pair_neg >= 2
    P.pair_pos_pct = mean(dp);
    P.pair_neg_pct = mean(dn);
    P.pair_d_pct = P.pair_pos_pct - P.pair_neg_pct;
    P.pair_z = P.pair_d_pct / sqrt(var(dp) / P.n_pair_pos + var(dn) / P.n_pair_neg);
end
end

function J = local_jumps(Rd, o)
% Changes between consecutive valid reads above jump_tol (relative).
u = find(isfinite(Rd.R_read_Ohm) & Rd.compliance_hit == 0);
u = u(:);
r0 = Rd.R_read_Ohm(u(1:end - 1));
r1 = Rd.R_read_Ohm(u(2:end));
d = r1 ./ r0 - 1;
k = find(abs(d) > o.jump_tol);
k = k(:);
J = table(Rd.read_index(u(k + 1)), r0(k), r1(k), d(k), Rd.prev_hold_index(u(k + 1)), ...
          Rd.prev_bias_V(u(k + 1)), 'VariableNames', {'read_index', 'R_before_Ohm', ...
          'R_after_Ohm', 'rel_change', 'prev_hold_index', 'prev_bias_V'});
end

function lines = local_lines(S, runDir, o)
H = S.holds;
lines = {sprintf('noise survey of %s', runDir), ...
         sprintf('%d holds, %d reads at the read voltage', height(H), height(S.reads))};
for k = 1:height(H)
    lines{end + 1} = sprintf(['hold %2d %+.3f V: n %4d, R_med %.5g Ohm, I %.4g mA, sigma_rel %.2e, ' ...
        'sigma_I %.3g uA, drift %+.3f %%/min, lag1 %.2f, PSD slope %.2f, RTN %d (%d trans, step %.1f %%), ' ...
        'small RTN %d (%d trans, step %.2f %%), hits %d, excess %d'], H.hold_index(k), H.bias_V(k), ...
        H.n_points(k), H.R_med_Ohm(k), 1e3 * H.I_med_A(k), H.sigma_rel(k), 1e6 * H.sigma_I_A(k), ...
        H.drift_pct_per_min(k), H.lag1(k), H.psd_slope(k), H.rtn(k), H.rtn_n_trans(k), ...
        100 * H.rtn_step(k), H.rtn_small(k), H.small_n_trans(k), 100 * H.small_step(k), ...
        H.n_hits(k), H.excess(k)); %#ok<AGROW>
end
F = S.fit;
if isfinite(F.b_perV2)
    vm = max(abs(H.bias_V(F.used)));
    dG = F.b_perV2 * vm ^ 2;
    if dG > 0.01
        kind = 'the conductance rises with |V| (tunnel-like)';
    elseif dG < -0.01
        kind = 'the conductance falls with |V| (heating / metallic path)';
    else
        kind = 'nearly ohmic (G changes < 1 % up to the largest |V|)';
    end
    lines{end + 1} = sprintf(['G(V) = G0 (1 + a V + b V^2) over %d of %d holds (G per read before ' ...
        'the hold; holds with RTN, compliance hits or a read change > %.3g %% left out): R0 %.5g Ohm, ' ...
        'a %+.3g /V, b %+.3g /V^2, b V^2 = %+.2f %% at %.2f V: %s'], F.n, height(H), ...
        100 * o.state_tol, F.R0_Ohm, F.a_perV, F.b_perV2, 100 * dG, vm, kind);
else
    lines{end + 1} = sprintf(['G(V) fit: none (%d usable holds at %d biases spanning %.3f V; it needs ' ...
        '>= 3 biases spanning >= %.2f V; holds with RTN, compliance hits or a read change > %.3g %% left out)'], ...
        F.n, F.n_bias, F.span_V, o.min_fit_span_V, 100 * o.state_tol);
end
r = S.reads.R_read_Ohm(isfinite(S.reads.R_read_Ohm));
if ~isempty(r)
    lines{end + 1} = sprintf('reads: first %.5g Ohm, last %.5g Ohm (%+.2f %%), range %.5g to %.5g Ohm', ...
        r(1), r(end), 100 * (r(end) / r(1) - 1), min(r), max(r));
end
J = S.jumps;
if height(J) == 0
    lines{end + 1} = sprintf('read changes > %.3g %%: none', 100 * o.jump_tol);
else
    s = arrayfun(@(j) sprintf('read %d %.5g -> %.5g Ohm (%+.2f %%) after hold %d (%+.3f V)', ...
        J.read_index(j), J.R_before_Ohm(j), J.R_after_Ohm(j), 100 * J.rel_change(j), ...
        J.prev_hold_index(j), J.prev_bias_V(j)), 1:height(J), 'UniformOutput', false);
    lines{end + 1} = sprintf('read changes > %.3g %%: %s', 100 * o.jump_tol, strjoin(s, '; '));
end
P = S.prog;
lines{end + 1} = sprintf(['programmability: read after + holds minus read after - holds = %+.3f %% ' ...
    '(z = %.2f; %d + / %d - reads); paired (change across one hold): + holds %+.3f %%, - holds %+.3f %%, ' ...
    'difference %+.3f %% (z = %.2f; %d + / %d - holds)'], P.dR_pct, P.z, P.n_pos, P.n_neg, ...
    P.pair_pos_pct, P.pair_neg_pct, P.pair_d_pct, P.pair_z, P.n_pair_pos, P.n_pair_neg);
u = isfinite(H.sigma_I_A) & H.sigma_I_A > 0;
if nnz(u) >= 2
    lines{end + 1} = sprintf(['sigma_I %.3g to %.3g uA (x%.1f), sigma_rel %.2e to %.2e (x%.1f) over ' ...
        '|I| %.3g to %.3g mA'], 1e6 * min(H.sigma_I_A(u)), 1e6 * max(H.sigma_I_A(u)), ...
        max(H.sigma_I_A(u)) / min(H.sigma_I_A(u)), min(H.sigma_rel(u)), max(H.sigma_rel(u)), ...
        max(H.sigma_rel(u)) / min(H.sigma_rel(u)), 1e3 * min(abs(H.I_med_A(u))), ...
        1e3 * max(abs(H.I_med_A(u))));
end
lines{end + 1} = sprintf('RTN (p-bit grade, step >= 10 %%) in holds: %s', local_list(H, H.rtn > 0));
lines{end + 1} = sprintf('small RTN in holds: %s', local_list(H, H.rtn_small > 0));
lines{end + 1} = sprintf('excess noise (sigma_rel > %g x the median hold, or lag1 > %g) in holds: %s', ...
    o.excess_factor, o.excess_lag1, local_list(H, H.excess > 0));
end

function s = local_list(H, sel)
if ~any(sel); s = 'none'; return; end
k = find(sel);
s = strjoin(arrayfun(@(j) sprintf('%d (%+.3f V)', H.hold_index(j), H.bias_V(j)), k(:).', ...
                     'UniformOutput', false), ', ');
end

function file = local_plot(T, b, S, o, file)
H = S.holds;
fig = figure('Visible', 'off', 'Position', [100 100 1200 860]);
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ttl = o.title;
if isempty(ttl); ttl = 'p-bit noise survey'; end
title(tl, ttl, 'Interpreter', 'none');
pos = H.bias_V > 0;
neg = H.bias_V < 0;

ax = nexttile(tl);
F = S.fit;
if isfinite(F.b_perV2)
    u = F.used;
    g = F.g_norm;
    plot(ax, H.bias_V(pos & u), g(pos & u), 'or', H.bias_V(neg & u), g(neg & u), 'sb');
    hold(ax, 'on');
    x = ~u & isfinite(g);
    if any(x); plot(ax, H.bias_V(x), g(x), 'x', 'Color', [0.5 0.5 0.5]); end
    vv = linspace(min(H.bias_V(u)), max(H.bias_V(u)), 100);
    plot(ax, vv, 1 + F.a_perV * vv + F.b_perV2 * vv .^ 2, '-k');
    ylabel(ax, 'G / G_0 (G per read before the hold)');
    title(ax, sprintf('G(V): R_0 %.4g \\Omega, a %+.2g /V, b %+.2g /V^2 (x: left out)', ...
                      F.R0_Ohm, F.a_perV, F.b_perV2));
else
    plot(ax, H.bias_V, H.R_med_Ohm, 'ok');
    ylabel(ax, 'R_{med} (\Omega)');
    title(ax, 'R(V) (no G(V) fit)');
end
xlabel(ax, 'bias (V)');
grid(ax, 'on');

ax = nexttile(tl);
yyaxis(ax, 'left');
semilogy(ax, abs(H.bias_V(pos)), H.sigma_rel(pos), 'or', abs(H.bias_V(neg)), H.sigma_rel(neg), 'sb');
ylabel(ax, '\sigma_{rel} of R (detrended)');
yyaxis(ax, 'right');
plot(ax, abs(H.bias_V), 1e6 * H.sigma_I_A, 'd', 'Color', [0.4 0.4 0.4]);
ylabel(ax, '\sigma_I (\muA)');
xlabel(ax, '|bias| (V)');
title(ax, 'noise per hold (\sigma_{rel}: o +V, s -V; \sigma_I: grey diamonds)');
grid(ax, 'on');

ax = nexttile(tl);
pick = local_pick(H);
cols = lines(max(numel(pick), 1));
leg = {};
for j = 1:numel(pick)
    k = pick(j);
    s = b & T.hold_index == H.hold_index(k) & T.t_hold_s >= o.settle_s;
    t = T.t_hold_s(s); R = T.resistance_Ohm(s);
    u = isfinite(R) & R > 0;
    [t, iu] = unique(t(u)); R = R(u); R = R(iu);
    if numel(t) < o.min_points; continue; end
    [f, P] = local_psd_curve(t, (R - polyval(polyfit(t, R, 1), t)) / mean(R), o);
    if isempty(f); continue; end
    loglog(ax, f, P, '-', 'Color', cols(j, :));
    hold(ax, 'on');
    leg{end + 1} = sprintf('%+.2f V (slope %.2f)', H.bias_V(k), H.psd_slope(k)); %#ok<AGROW>
end
if ~isempty(leg); legend(ax, leg, 'Location', 'southwest'); end
xlabel(ax, 'f (Hz)');
ylabel(ax, 'PSD of \deltaR/R (1/Hz)');
title(ax, 'noise spectra');
grid(ax, 'on');

ax = nexttile(tl);
Rd = S.reads;
p = Rd.prev_bias_V > 0; n = Rd.prev_bias_V < 0; z = ~(p | n);
plot(ax, Rd.read_index(p), Rd.R_read_Ohm(p), 'or', Rd.read_index(n), Rd.R_read_Ohm(n), 'sb', ...
     Rd.read_index(z), Rd.R_read_Ohm(z), 'ok', 'MarkerFaceColor', 'none');
xlabel(ax, 'read index');
ylabel(ax, 'R at the read voltage (\Omega)');
title(ax, sprintf('reads after + (o) / - (s) holds: %+.3f %% (z %.1f); paired %+.3f %% (z %.1f)', ...
                  S.prog.dR_pct, S.prog.z, S.prog.pair_d_pct, S.prog.pair_z));
grid(ax, 'on');
print(fig, file, '-dpng', '-r110');
clear cl
end

function k = local_pick(H)
% Holds whose spectra are drawn: the smallest and the largest |V| of each sign.
k = [];
for sg = [-1 1]
    j = find(sign(H.bias_V) == sg & isfinite(H.psd_slope));
    if isempty(j); continue; end
    [~, a] = min(abs(H.bias_V(j)));
    [~, c] = max(abs(H.bias_V(j)));
    k = [k, j(a), j(c)]; %#ok<AGROW>
end
k = unique(k, 'stable');
end

function [f, P] = local_psd_curve(t, x, o)
% The averaged periodogram of LOCAL_PSD, returned for plotting.
f = []; P = [];
dt = median(diff(t));
if ~(dt > 0); return; end
tg = (t(1):dt:t(end)).';
xg = interp1(t, x, tg, 'linear');
m = floor(numel(xg) / o.n_seg);
if m < 16; return; end
w = 0.5 - 0.5 * cos(2 * pi * (0:m - 1).' / m);
fs = 1 / dt;
nf = floor(m / 2);
P = zeros(nf, 1);
for s = 1:o.n_seg
    seg = xg((s - 1) * m + (1:m));
    X = fft(w .* (seg - mean(seg)));
    P = P + 2 * abs(X(2:nf + 1)) .^ 2 / (fs * sum(w .^ 2));
end
P = P / o.n_seg;
f = (1:nf).' * fs / m;
end
