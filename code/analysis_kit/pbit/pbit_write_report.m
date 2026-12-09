function W = pbit_write_report(runDir, outDir, opt)
%PBIT_WRITE_REPORT  Write cycles, multi-level SET and write p-bit of one hold / check run.
%
%   W = PBIT_WRITE_REPORT(runDir)               analysis only (no files)
%   W = PBIT_WRITE_REPORT(runDir, outDir)       also writes write_report.png,
%                                               write_holds.csv,
%                                               write_summary.txt (and
%                                               write_levels.csv for 'mlw',
%                                               write_pv.csv for 'pv')
%   W = PBIT_WRITE_REPORT(runDir, outDir, opt)
%
%   runDir is a RUN_PBIT_TEST run directory (measurement_data.csv) of a plan
%   of constant-bias holds with a check (contact + read at the read voltage)
%   after each, e.g. PBIT_R4C5_PLANS 'cyc', 'mlw' or 'pv'. Every hold gets
%   bias_V, duration_s, n_points, n_hits (compliance), R_start_Ohm /
%   R_end_Ohm (medians of the first / last n_edge unclamped bias samples
%   after settle_s), bias_ratio = R_end / R_start, R_pre_Ohm / R_post_Ohm
%   (the reads just before / after it), ratio = R_post / R_pre and a class
%   cls: +1 up (ratio > 1 + theta), -1 down (ratio < 1 / (1 + theta)), 0
%   none, NaN without both reads.
%   opt.kind:
%     'holds' (default) the hold table only.
%     'cyc'   HRS = R_post of the negative holds (RESET), LRS = R_post of the
%             positive holds (SET): n, mean, std, cv, median, min, max each;
%             window = median HRS / median LRS; separated = max LRS < min
%             HRS; dprime = difference of the mean log R over the pooled std;
%             yield_reset / yield_set = fraction of negative holds classed up
%             / of positive holds classed down; trend = OLS slope of log R
%             against the cycle index in % per cycle, with its two-sided p.
%     'mlw'   levels = R_post of the positive holds per bias (n, median,
%             mean, std, cv, min, max); Spearman rho of R_post against V
%             with its p (t approximation); OLS log R_post ~ 1 + V + trial
%             index + log R_pre (b, t, p per term: is the level set by the
%             amplitude or by the history?); adjacent levels: dprime and
%             whether their ranges overlap; reset = the reads after the
%             negative holds as in 'cyc'.
%     'pv'    attempts = the negative holds: per |V| n, k (classed up), P =
%             k / n with its 95 % Wilson interval, median ratio and P for
%             every theta of theta_grid (a sensitivity check); the logistic
%             curve P(|V|) = 1 / (1 + exp(-(|V| - V50) / w)) fitted by
%             binomial maximum likelihood (grid of V50 from 0.3 V below to
%             0.3 V above the data, then FMINSEARCH), with a profile-
%             likelihood 95 % interval of V50 (open, -Inf / Inf, where it
%             reaches the grid edge). fit.side: 'fit'; 'steep' (w at the 5 mV
%             floor); 'edge_low' / 'edge_high' (best V50 within 0.05 V of the
%             grid edge: not determined); 'all_low' (no switching: V50 above
%             the largest |V|); 'all_high' (all switched: below the
%             smallest); 'too_few'. Also the
%             median R_pre of the attempts that switched and of those that
%             did not. With opt.pv_ref (the W or W.pv of an earlier 'pv'
%             run) pv.compare tests one curve for both runs (the joint fit)
%             two ways: LR = 2 (logL_ref + logL - logL_joint), p = exp(-LR /
%             2) (one curve per run, 2 degrees of freedom); LR1 = 2
%             (logL_common - logL_joint), p1 = erfc(sqrt(LR1 / 2)) (one
%             common w, only V50 differs: 1 degree of freedom, more power
%             when the shape stays). shifted = p1 < 0.01 when both runs and
%             the joint fit have a crossing ('fit' or 'steep'); otherwise p
%             < 0.01 and the two V50 intervals do not overlap.
%             opt.pv_attempts: 'neg' (default) every negative hold is an
%             attempt; 'after_set' only the negative holds right after a
%             positive (SET) hold, for plans with a pre-RESET hold before
%             every SET (PBIT_R4C5_PLANS pre_V); the other negative holds
%             are summarized as pre-RESET holds (pv.pre: ratio and the
%             reads after them).
%   p-values use the t distribution through BETAINC (no toolbox needed).
%
%   opt (defaults): kind 'holds', theta 0.15, theta_grid [0.05 0.15 0.30],
%   settle_s 0.5, n_edge 5, pv_ref [], title '', pv_attempts 'neg'.
%
%   W fields: holds (table), reads (table), kind, cyc, mlw, pv (structs; only
%   the chosen kind is filled), lines (summary lines), files.
%
%   See also PBIT_R4C5_PLANS, PBIT_NOISE_SURVEY, RUN_PBIT_TEST, RUN_PBIT_PLAN.

if nargin < 2; outDir = ''; end
if nargin < 3; opt = struct(); end
o = local_opt(opt);
T = readtable(fullfile(runDir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
              'TextType', 'string');
ok = T.instrument_status == "ok";
H = local_holds(T, ok, o);
Rd = local_reads(T, ok);
H = local_prepost(H, Rd, o);
W = struct('holds', H, 'reads', Rd, 'kind', o.kind, 'cyc', struct(), 'mlw', struct(), ...
           'pv', struct(), 'lines', {{}}, 'files', {{}});
switch o.kind
    case 'cyc'
        W.cyc = local_cyc(H);
    case 'mlw'
        W.mlw = local_mlw(H);
    case 'pv'
        W.pv = local_pv(H, o);
end
W.lines = local_lines(W, runDir, o);
if ~isempty(outDir)
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    W.files = {fullfile(outDir, 'write_holds.csv'), fullfile(outDir, 'write_summary.txt')};
    writetable(H, W.files{1});
    fid = fopen(W.files{2}, 'w');
    fprintf(fid, '%s\n', W.lines{:});
    fclose(fid);
    if strcmp(o.kind, 'mlw')
        W.files{end + 1} = fullfile(outDir, 'write_levels.csv');
        writetable(W.mlw.levels, W.files{end});
    elseif strcmp(o.kind, 'pv')
        W.files{end + 1} = fullfile(outDir, 'write_pv.csv');
        writetable(W.pv.table, W.files{end});
    end
    try
        W.files{end + 1} = local_plot(W, o, fullfile(outDir, 'write_report.png'));
    catch ex
        W.lines{end + 1} = ['plot failed: ' ex.message];
    end
end
end

% ------------------------------------------------------------------------
function o = local_opt(opt)
o = struct('kind', 'holds', 'theta', 0.15, 'theta_grid', [0.05 0.15 0.30], 'settle_s', 0.5, ...
           'n_edge', 5, 'pv_ref', [], 'title', '', 'pv_attempts', 'neg');
f = fieldnames(opt);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'pbit_write_report:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opt.(f{k});
end
o.kind = validatestring(o.kind, {'holds', 'cyc', 'mlw', 'pv'});
o.pv_attempts = validatestring(o.pv_attempts, {'neg', 'after_set'});
assert(isnumeric(o.theta) && isscalar(o.theta) && o.theta > 0 && o.theta < 5, ...
       'pbit_write_report:BadTheta', 'theta must be a number in (0, 5).');
if ~isempty(o.pv_ref) && isfield(o.pv_ref, 'pv'); o.pv_ref = o.pv_ref.pv; end
assert(isempty(o.pv_ref) || (isstruct(o.pv_ref) && all(isfield(o.pv_ref, {'x', 'y', 'fit'}))), ...
       'pbit_write_report:BadRef', 'pv_ref must be the W or W.pv of a pv run.');
end

function H = local_holds(T, ok, o)
b = T.sample_kind == "bias" & ok & T.hold_index > 0;
ids = unique(T.hold_index(b));
n = numel(ids);
z = NaN(n, 1);
H = table(ids(:), z, z, z, z, z, z, z, z, 'VariableNames', {'hold_index', 'bias_V', ...
          't_start_s', 'duration_s', 'n_points', 'n_hits', 'R_start_Ohm', 'R_end_Ohm', ...
          'bias_ratio'});
for k = 1:n
    s = b & T.hold_index == ids(k);
    H.bias_V(k) = T.bias_V(find(s, 1));
    H.t_start_s(k) = min(T.timestamp_s(s));
    t = T.t_hold_s(s);
    R = T.resistance_Ohm(s);
    c = T.compliance_hit(s) > 0;
    H.duration_s(k) = max(t);
    H.n_hits(k) = nnz(c);
    u = t >= o.settle_s & isfinite(R) & R > 0 & ~c;
    t = t(u);
    R = R(u);
    H.n_points(k) = numel(R);
    if isempty(R); continue; end
    [~, i] = sort(t);
    R = R(i);
    m = min(o.n_edge, numel(R));
    H.R_start_Ohm(k) = median(R(1:m));
    H.R_end_Ohm(k) = median(R(end - m + 1:end));
end
H.bias_ratio = H.R_end_Ohm ./ H.R_start_Ohm;
end

function Rd = local_reads(T, ok)
r = find(T.sample_kind == "read" & ok);
Rd = table((1:numel(r)).', T.timestamp_s(r), T.resistance_Ohm(r), T.compliance_hit(r), ...
           T.hold_index(r), 'VariableNames', {'read_index', 'timestamp_s', 'R_read_Ohm', ...
           'compliance_hit', 'prev_hold_index'});
end

function H = local_prepost(H, Rd, o)
% The reads just before / after every hold (the reads sit between holds).
n = height(H);
H.R_pre_Ohm = NaN(n, 1);
H.R_post_Ohm = NaN(n, 1);
u = isfinite(Rd.R_read_Ohm) & Rd.R_read_Ohm > 0 & Rd.compliance_hit == 0;
t = Rd.timestamp_s(u);
r = Rd.R_read_Ohm(u);
for k = 1:n
    j = find(t < H.t_start_s(k), 1, 'last');
    if ~isempty(j); H.R_pre_Ohm(k) = r(j); end
    j = find(t > H.t_start_s(k), 1, 'first');
    if ~isempty(j); H.R_post_Ohm(k) = r(j); end
end
H.ratio = H.R_post_Ohm ./ H.R_pre_Ohm;
H.cls = local_class(H.ratio, o.theta);
end

function c = local_class(ratio, th)
c = zeros(size(ratio));
c(ratio > 1 + th) = 1;
c(ratio < 1 / (1 + th)) = -1;
c(~isfinite(ratio)) = NaN;
end

function s = local_state(r)
% n, mean, std, cv, median, min, max of the finite positive values of r.
r = r(isfinite(r) & r > 0);
s = struct('n', numel(r), 'mean', NaN, 'std', NaN, 'cv', NaN, 'median', NaN, 'min', NaN, 'max', NaN);
if isempty(r); return; end
s.mean = mean(r);
s.std = std(r);
s.cv = s.std / s.mean;
s.median = median(r);
s.min = min(r);
s.max = max(r);
end

function d = local_dprime(a, c)
% Difference of the means of a and c over their pooled standard deviation.
a = a(isfinite(a));
c = c(isfinite(c));
d = NaN;
if numel(a) < 2 || numel(c) < 2; return; end
sp = sqrt(((numel(a) - 1) * var(a) + (numel(c) - 1) * var(c)) / (numel(a) + numel(c) - 2));
if sp > 0; d = (mean(a) - mean(c)) / sp; end
end

function [b, t, p] = local_ols(X, y)
% Least squares with the t statistic and the two-sided p of every coefficient.
[n, k] = size(X);
b = NaN(k, 1);
t = NaN(k, 1);
p = NaN(k, 1);
if n <= k || rank(X) < k; return; end
b = X \ y;
e = y - X * b;
s2 = (e.' * e) / (n - k);
se = sqrt(s2 * diag((X.' * X) \ eye(k)));
t = b ./ se;
p = local_tp(t, n - k);
end

function p = local_tp(t, df)
% Two-sided p of Student's t with df degrees of freedom.
p = betainc(df ./ (df + t .^ 2), df / 2, 0.5);
end

function [pct, p] = local_trend(r)
% OLS slope of log R against the index, in % per step, and its two-sided p.
pct = NaN;
p = NaN;
y = log(r(:));
x = (1:numel(y)).';
u = isfinite(y);
if nnz(u) < 3; return; end
[b, ~, pp] = local_ols([ones(nnz(u), 1), x(u)], y(u));
pct = 100 * (exp(b(2)) - 1);
p = pp(2);
end

function [rho, p] = local_spearman(x, y)
rho = NaN;
p = NaN;
n = numel(x);
if n < 4; return; end
c = corrcoef(local_rank(x), local_rank(y));
if ~isfinite(c(1, 2)); return; end
rho = c(1, 2);
if abs(rho) < 1
    p = local_tp(rho * sqrt((n - 2) / (1 - rho ^ 2)), n - 2);
else
    p = 0;
end
end

function r = local_rank(x)
% Ranks with ties averaged.
x = x(:);
[s, i] = sort(x);
r = zeros(size(x));
n = numel(x);
k = 1;
while k <= n
    j = k;
    while j < n && s(j + 1) == s(k); j = j + 1; end
    r(i(k:j)) = (k + j) / 2;
    k = j + 1;
end
end

% ------------------------------------------------------------------------
function C = local_cyc(H)
neg = H.bias_V < 0;
pos = H.bias_V > 0;
C = struct('hrs', local_state(H.R_post_Ohm(neg)), 'lrs', local_state(H.R_post_Ohm(pos)), ...
           'window', NaN, 'separated', false, 'dprime', NaN, 'n_reset', nnz(neg), ...
           'n_set', nnz(pos), 'yield_reset', mean(H.cls(neg) == 1), ...
           'yield_set', mean(H.cls(pos) == -1), 'trend_hrs_pct', NaN, 'trend_hrs_p', NaN, ...
           'trend_lrs_pct', NaN, 'trend_lrs_p', NaN);
C.window = C.hrs.median / C.lrs.median;
C.separated = C.hrs.n > 0 && C.lrs.n > 0 && C.lrs.max < C.hrs.min;
C.dprime = local_dprime(log(H.R_post_Ohm(neg)), log(H.R_post_Ohm(pos)));
[C.trend_hrs_pct, C.trend_hrs_p] = local_trend(H.R_post_Ohm(neg));
[C.trend_lrs_pct, C.trend_lrs_p] = local_trend(H.R_post_Ohm(pos));
end

function M = local_mlw(H)
pos = find(H.bias_V > 0);
neg = H.bias_V < 0;
V = H.bias_V(pos);
R = H.R_post_Ohm(pos);
vu = unique(V);
z = NaN(numel(vu), 1);
L = table(vu, z, z, z, z, z, z, z, 'VariableNames', {'bias_V', 'n', 'median_Ohm', 'mean_Ohm', ...
          'std_Ohm', 'cv', 'min_Ohm', 'max_Ohm'});
for k = 1:numel(vu)
    s = local_state(R(V == vu(k)));
    L{k, 2:end} = [s.n, s.median, s.mean, s.std, s.cv, s.min, s.max];
end
u = isfinite(R) & R > 0;
[rho, rp] = local_spearman(V(u), R(u));
lpre = log(H.R_pre_Ohm(pos));
idx = (1:numel(pos)).';
w = u & isfinite(lpre);
b = NaN(4, 1);
t = b;
p = b;
if nnz(w) >= 6
    [b, t, p] = local_ols([ones(nnz(w), 1), V(w), idx(w), lpre(w)], log(R(w)));
end
na = max(numel(vu) - 1, 0);
A = table(vu(1:na), vu(2:na + 1), NaN(na, 1), false(na, 1), 'VariableNames', ...
          {'V_lo', 'V_hi', 'dprime', 'overlap'});
for k = 1:na
    a = R(u & V == vu(k));
    c = R(u & V == vu(k + 1));
    A.dprime(k) = local_dprime(log(a), log(c));
    A.overlap(k) = ~isempty(a) && ~isempty(c) && ~(max(a) < min(c) || max(c) < min(a));
end
M = struct('levels', L, 'rho', rho, 'rho_p', rp, 'ols_terms', {{'const', 'V', 'trial', 'log R_pre'}}, ...
           'ols_b', b, 'ols_t', t, 'ols_p', p, 'n_ols', nnz(w), 'adjacent', A, ...
           'reset', local_state(H.R_post_Ohm(neg)), 'set_down', mean(H.cls(pos) == -1), ...
           'reset_up', mean(H.cls(neg) == 1));
end

function P = local_pv(H, o)
neg = H.bias_V < 0;
att = neg;
if strcmp(o.pv_attempts, 'after_set')
    att = neg & [false; H.bias_V(1:end - 1) > 0];
end
a = find(att & isfinite(H.ratio));
pr = neg & ~att;                                  % pre-RESET holds ('after_set')
x = abs(H.bias_V(a));
y = double(H.cls(a) == 1);
r = H.ratio(a);
vu = unique(x);
z = NaN(numel(vu), 1);
Tb = table(vu, z, z, z, z, z, z, 'VariableNames', {'absV', 'n', 'k', 'P', 'P_lo', 'P_hi', ...
           'median_ratio'});
names = arrayfun(@(th) sprintf('P_theta_%03d', round(100 * th)), o.theta_grid, 'UniformOutput', false);
for j = 1:numel(names)
    Tb.(names{j}) = z;
end
for k = 1:numel(vu)
    s = x == vu(k);
    Tb.n(k) = nnz(s);
    Tb.k(k) = sum(y(s));
    Tb.P(k) = Tb.k(k) / Tb.n(k);
    [Tb.P_lo(k), Tb.P_hi(k)] = local_wilson(Tb.k(k), Tb.n(k));
    Tb.median_ratio(k) = median(r(s));
    for j = 1:numel(names)
        Tb.(names{j})(k) = mean(r(s) > 1 + o.theta_grid(j));
    end
end
P = struct('table', Tb, 'fit', local_logit(x, y), 'n', numel(x), 'x', x, 'y', y, ...
           'R_pre_switched', median(H.R_pre_Ohm(a(y == 1))), ...
           'R_pre_stayed', median(H.R_pre_Ohm(a(y == 0))), ...
           'set', local_state(H.R_post_Ohm(H.bias_V > 0)), 'compare', struct(), ...
           'n_pre', nnz(pr), 'pre_ratio_median', median(H.ratio(pr & isfinite(H.ratio))), ...
           'pre', local_state(H.R_post_Ohm(pr)));
if ~isempty(o.pv_ref); P.compare = local_compare(o.pv_ref, P); end
end

function [lo, hi] = local_wilson(k, n)
% 95 % Wilson score interval of k successes in n trials.
lo = NaN;
hi = NaN;
if n == 0; return; end
z = 1.959964;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function F = local_logit(x, y)
% Binomial maximum likelihood of P = 1 / (1 + exp(-(x - V50) / w)), w > 0.
F = struct('V50', NaN, 'w', NaN, 'V50_lo', NaN, 'V50_hi', NaN, 'logL', NaN, 'n', numel(x), ...
           'side', 'too_few');
x = x(:);
y = y(:);
if numel(x) < 4 || numel(unique(x)) < 2; return; end
if ~any(y)
    F = local_flat(F, 'all_low', max(x), Inf);
    return;
elseif all(y)
    F = local_flat(F, 'all_high', -Inf, min(x));
    return;
end
gv = linspace(min(x) - 0.3, max(x) + 0.3, 241);
gw = logspace(log10(0.005), log10(0.5), 61);
LL = zeros(numel(gv), numel(gw));
for i = 1:numel(gv)
    for j = 1:numel(gw)
        LL(i, j) = local_ll(x, y, gv(i), gw(j));
    end
end
[m, ij] = max(LL(:));
[i, j] = ind2sub(size(LL), ij);
F.V50 = gv(i);
F.w = gw(j);
F.logL = m;
q = fminsearch(@(q) -local_ll(x, y, q(1), exp(q(2))), [gv(i), log(gw(j))], ...
               optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-10));
Lq = local_ll(x, y, q(1), exp(q(2)));
if Lq > m && exp(q(2)) >= gw(1) && q(1) >= gv(1) && q(1) <= gv(end)
    F.V50 = q(1);
    F.w = exp(q(2));
    F.logL = Lq;
end
prof = max(LL, [], 2);
ci = find(prof >= F.logL - 1.92);
if isempty(ci); ci = i; end
F.V50_lo = gv(ci(1));
F.V50_hi = gv(ci(end));
if ci(1) == 1; F.V50_lo = -Inf; end              % the interval runs off the grid: open
if ci(end) == numel(gv); F.V50_hi = Inf; end
F.side = 'fit';
if F.w <= gw(1) * 1.0001; F.side = 'steep'; end
if F.V50 < gv(1) + 0.05                           % best V50 at the grid edge, about 0.3 V
    F.side = 'edge_low';                          % beyond the data: not determined
elseif F.V50 > gv(end) - 0.05
    F.side = 'edge_high';
end
end

function L = local_ll(x, y, v50, w)
p = 1 ./ (1 + exp(-(x - v50) ./ w));
p = min(max(p, 1e-12), 1 - 1e-12);
L = sum(y .* log(p) + (1 - y) .* log(1 - p));
end

function F = local_flat(F, side, lo, hi)
% No attempt switched (or every one did): the likelihood grows as V50 moves
% beyond the data, so V50 has only a bound and logL is that supremum (0).
F.side = side;
F.logL = 0;
F.V50_lo = lo;
F.V50_hi = hi;
end

function C = local_compare(A, B)
% Did the curve move? Likelihood ratios against one curve for both runs (J):
% one curve per run (LR, p; 2 df) and one common w with a V50 per run (LR1,
% p1; 1 df, the main test when every fit has a crossing).
J = local_logit([A.x(:); B.x(:)], [A.y(:); B.y(:)]);
C = struct('V50_ref', A.fit.V50, 'V50', B.fit.V50, 'dV50', B.fit.V50 - A.fit.V50, ...
           'ref_lo', A.fit.V50_lo, 'ref_hi', A.fit.V50_hi, 'lo', B.fit.V50_lo, 'hi', B.fit.V50_hi, ...
           'V50_joint', J.V50, 'LR', NaN, 'p', NaN, 'w_common', NaN, 'dV50_common', NaN, ...
           'LR1', NaN, 'p1', NaN, 'overlap', true, 'shifted', false, 'test', '2 df');
if all(isfinite([A.fit.logL, B.fit.logL, J.logL]))
    C.LR = max(0, 2 * (A.fit.logL + B.fit.logL - J.logL));
    C.p = exp(-C.LR / 2);
end
C.overlap = ~(A.fit.V50_hi < B.fit.V50_lo || B.fit.V50_hi < A.fit.V50_lo);
cross = @(F) any(strcmp(F.side, {'fit', 'steep'}));
if cross(A.fit) && cross(B.fit) && cross(J)
    [C.dV50_common, C.w_common, L1] = local_common_w(A, B, J);
    C.LR1 = max(0, 2 * (L1 - J.logL));
    C.p1 = erfc(sqrt(C.LR1 / 2));
    C.shifted = C.p1 < 0.01;
    C.test = '1 df';
else
    C.shifted = C.p < 0.01 && ~C.overlap;
end
end

function [d, w, L] = local_common_w(A, B, J)
% Maximum likelihood with one w for both runs, q = [V50_ref, V50, log w]; w
% stays at or above 5 mV (the grid floor of LOCAL_LOGIT). Two starts: the
% joint fit (so L >= J.logL) and the two separate fits.
wq = @(q) max(exp(q(3)), 0.005);
f = @(q) -(local_ll(A.x(:), A.y(:), q(1), wq(q)) + local_ll(B.x(:), B.y(:), q(2), wq(q)));
s = [J.V50, J.V50, log(J.w); A.fit.V50, B.fit.V50, log(sqrt(A.fit.w * B.fit.w))];
op = optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-10, 'MaxFunEvals', 4000, 'MaxIter', 4000);
d = NaN;
w = NaN;
L = -Inf;
for k = 1:size(s, 1)
    q = fminsearch(f, s(k, :), op);
    if -f(q) > L
        L = -f(q);
        d = q(2) - q(1);
        w = wq(q);
    end
end
end

% ------------------------------------------------------------------------
function L = local_lines(W, runDir, o)
H = W.holds;
L = {sprintf('write report (%s) of %s', o.kind, runDir), ...
     sprintf('%d holds, %d reads; class: up if R_post / R_pre > %.3f, down if < %.3f (theta %.2f)', ...
             height(H), height(W.reads), 1 + o.theta, 1 / (1 + o.theta), o.theta)};
for k = 1:height(H)
    L{end + 1} = sprintf(['hold %3d %+.3f V %5.1f s: n %4d, hits %3d, R at bias %.4g -> %.4g Ohm ' ...
        '(x%.3f), read %.4g -> %.4g Ohm (x%.3f, class %+d)'], H.hold_index(k), H.bias_V(k), ...
        H.duration_s(k), H.n_points(k), H.n_hits(k), H.R_start_Ohm(k), H.R_end_Ohm(k), ...
        H.bias_ratio(k), H.R_pre_Ohm(k), H.R_post_Ohm(k), H.ratio(k), H.cls(k)); %#ok<AGROW>
end
switch o.kind
    case 'cyc'
        C = W.cyc;
        L{end + 1} = sprintf('cyc: %d RESET holds, %d SET holds; yield RESET (up) %.2f, SET (down) %.2f', ...
                             C.n_reset, C.n_set, C.yield_reset, C.yield_set);
        L{end + 1} = local_stline('cyc HRS (read after RESET):', C.hrs);
        L{end + 1} = local_stline('cyc LRS (read after SET):', C.lrs);
        L{end + 1} = sprintf(['cyc: window (median HRS / median LRS) %.3f, separated %d, d'' %.2f (log R); ' ...
            'trend HRS %+.2f %%/cycle (p %.3g), LRS %+.2f %%/cycle (p %.3g)'], C.window, C.separated, ...
            C.dprime, C.trend_hrs_pct, C.trend_hrs_p, C.trend_lrs_pct, C.trend_lrs_p);
    case 'mlw'
        M = W.mlw;
        for k = 1:height(M.levels)
            q = M.levels(k, :);
            L{end + 1} = sprintf(['mlw level %+.3f V: n %d, median %.4g Ohm, mean %.4g, std %.3g, ' ...
                'cv %.3f, range %.4g to %.4g Ohm'], q.bias_V, q.n, q.median_Ohm, q.mean_Ohm, ...
                q.std_Ohm, q.cv, q.min_Ohm, q.max_Ohm); %#ok<AGROW>
        end
        for k = 1:height(M.adjacent)
            q = M.adjacent(k, :);
            L{end + 1} = sprintf(['mlw adjacent %+.3f / %+.3f V: d'' %.2f (log R; > 0: lower R at the ' ...
                'higher bias), ranges overlap %d'], q.V_lo, q.V_hi, q.dprime, q.overlap); %#ok<AGROW>
        end
        L{end + 1} = sprintf('mlw: Spearman rho (R_post against V) %.3f (p %.3g); SET down %.2f, RESET up %.2f', ...
                             M.rho, M.rho_p, M.set_down, M.reset_up);
        L{end + 1} = sprintf(['mlw OLS log R_post ~ 1 + V + trial + log R_pre (n %d): V %+.3g /V (p %.3g), ' ...
            'trial %+.3g /trial (p %.3g), log R_pre %+.3g (p %.3g)'], M.n_ols, M.ols_b(2), ...
            M.ols_p(2), M.ols_b(3), M.ols_p(3), M.ols_b(4), M.ols_p(4));
        L{end + 1} = local_stline('mlw RESET reads:', M.reset);
    case 'pv'
        P = W.pv;
        for k = 1:height(P.table)
            q = P.table(k, :);
            L{end + 1} = sprintf(['pv |V| %.3f V: %d / %d switched up, P %.2f (95 %% %.2f to %.2f), ' ...
                'median ratio %.3f'], q.absV, q.k, q.n, q.P, q.P_lo, q.P_hi, q.median_ratio); %#ok<AGROW>
        end
        L{end + 1} = local_sens(P.table, o.theta_grid);
        F = P.fit;
        L{end + 1} = sprintf('pv logistic fit (%s, %d attempts): V50 %.3f V (95 %% %.3f to %.3f), w %.3g V, logL %.2f', ...
                             F.side, F.n, F.V50, F.V50_lo, F.V50_hi, F.w, F.logL);
        L{end + 1} = sprintf('pv: median R_pre %.4g Ohm (switched) / %.4g Ohm (not); %s', ...
                             P.R_pre_switched, P.R_pre_stayed, local_stline('SET reads:', P.set));
        if P.n_pre > 0
            L{end + 1} = sprintf(['pv pre-RESET holds (negative holds not right after a SET hold): n %d, ' ...
                'median ratio %.3f; %s'], P.n_pre, P.pre_ratio_median, local_stline('reads after them:', P.pre));
        end
        if ~isempty(fieldnames(P.compare))
            C = P.compare;
            L{end + 1} = sprintf(['pv compare with the reference run: V50 %.3f -> %.3f V (shift %+.3f V; ' ...
                'intervals %.3f..%.3f / %.3f..%.3f, overlap %d), one curve per run: LR %.2f, p %.3g (2 df)'], ...
                C.V50_ref, C.V50, C.dV50, C.ref_lo, C.ref_hi, C.lo, C.hi, C.overlap, C.LR, C.p);
            L{end + 1} = sprintf(['pv compare, common w %.3g V: shift %+.3f V, LR1 %.2f, p1 %.3g (1 df); ' ...
                'shifted %d (test %s)'], C.w_common, C.dV50_common, C.LR1, C.p1, C.shifted, C.test);
        end
end
end

function t = local_stline(name, s)
t = sprintf('%s n %d, median %.4g Ohm, mean %.4g, std %.3g, cv %.3f, range %.4g to %.4g Ohm', ...
            name, s.n, s.median, s.mean, s.std, s.cv, s.min, s.max);
end

function t = local_sens(Tb, grid)
% P per |V| (ascending) for every theta of the grid, on one line.
parts = cell(1, numel(grid));
for j = 1:numel(grid)
    v = Tb.(sprintf('P_theta_%03d', round(100 * grid(j))));
    parts{j} = sprintf('theta %.2f: %s', grid(j), ...
        strjoin(arrayfun(@(a) sprintf('%.2f', a), v(:).', 'UniformOutput', false), ' '));
end
t = ['pv sensitivity (P per |V|, ascending) ' strjoin(parts, '; ')];
end

function file = local_plot(W, o, file)
H = W.holds;
fig = figure('Visible', 'off', 'Position', [100 100 1200 860]);
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ttl = o.title;
if isempty(ttl); ttl = ['write report: ' o.kind]; end
title(tl, ttl, 'Interpreter', 'none');

ax = nexttile(tl);
Rd = W.reads;
pb = NaN(height(Rd), 1);
for k = 1:height(Rd)
    j = find(H.hold_index == Rd.prev_hold_index(k), 1);
    if ~isempty(j); pb(k) = H.bias_V(j); end
end
p = pb > 0;
n = pb < 0;
z = ~(p | n);
semilogy(ax, Rd.read_index(p), Rd.R_read_Ohm(p), 'or', Rd.read_index(n), Rd.R_read_Ohm(n), 'sb', ...
         Rd.read_index(z), Rd.R_read_Ohm(z), 'ok');
xlabel(ax, 'read index');
ylabel(ax, 'R at the read voltage (\Omega)');
title(ax, 'reads after + holds (o, red) / - holds (s, blue)');
grid(ax, 'on');

ax = nexttile(tl);
switch o.kind
    case 'cyc'
        neg = H.bias_V < 0;
        pos = H.bias_V > 0;
        semilogy(ax, 1:nnz(neg), H.R_post_Ohm(neg), '-sb', 1:nnz(pos), H.R_post_Ohm(pos), '-or');
        xlabel(ax, 'cycle');
        ylabel(ax, 'read after the hold (\Omega)');
        title(ax, sprintf('HRS (s) / LRS (o): window %.2f, yield %.2f / %.2f', W.cyc.window, ...
                          W.cyc.yield_reset, W.cyc.yield_set));
    case 'mlw'
        pos = H.bias_V > 0;
        plot(ax, H.bias_V(pos), H.R_post_Ohm(pos), 'or');
        hold(ax, 'on');
        plot(ax, W.mlw.levels.bias_V, W.mlw.levels.median_Ohm, '-k');
        xlabel(ax, 'SET bias (V)');
        ylabel(ax, 'read after SET (\Omega)');
        title(ax, sprintf('SET levels (line: medians), Spearman \\rho %.2f (p %.2g)', W.mlw.rho, W.mlw.rho_p));
    case 'pv'
        Tb = W.pv.table;
        F = W.pv.fit;
        errorbar(ax, Tb.absV, Tb.P, Tb.P - Tb.P_lo, Tb.P_hi - Tb.P, 'ob');
        hold(ax, 'on');
        vv = linspace(min([Tb.absV; 0.6]) - 0.1, max([Tb.absV; 1.4]) + 0.1, 200);
        if any(strcmp(F.side, {'fit', 'steep'}))
            plot(ax, vv, 1 ./ (1 + exp(-(vv - F.V50) / F.w)), '-b');
        end
        if ~isempty(o.pv_ref) && any(strcmp(o.pv_ref.fit.side, {'fit', 'steep'}))
            Fr = o.pv_ref.fit;
            plot(ax, vv, 1 ./ (1 + exp(-(vv - Fr.V50) / Fr.w)), '--', 'Color', [0.5 0.5 0.5]);
        end
        ylim(ax, [-0.05 1.05]);
        xlabel(ax, '|RESET attempt bias| (V)');
        ylabel(ax, 'P(switched up)');
        title(ax, sprintf('write p-bit: V50 %.3f V, w %.3g V (%s; dashed: reference run)', F.V50, F.w, ...
                          strrep(F.side, '_', '\_')));
    otherwise
        plot(ax, H.bias_V, H.R_end_Ohm, 'ok');
        xlabel(ax, 'bias (V)');
        ylabel(ax, 'R at bias, end of the hold (\Omega)');
        title(ax, 'R at bias');
end
grid(ax, 'on');

ax = nexttile(tl);
semilogy(ax, H.bias_V, H.ratio, 'ok');
hold(ax, 'on');
xl = [min([H.bias_V; -0.1]) - 0.05, max([H.bias_V; 0.1]) + 0.05];
semilogy(ax, xl, [1 1] * (1 + o.theta), '--r', xl, [1 1] / (1 + o.theta), '--b');
xlabel(ax, 'hold bias (V)');
ylabel(ax, 'R_{post} / R_{pre} (reads)');
title(ax, 'read change across each hold (dashed: class limits)');
grid(ax, 'on');

ax = nexttile(tl);
semilogy(ax, H.hold_index, H.R_start_Ohm, 'o', H.hold_index, H.R_end_Ohm, 'x');
legend(ax, {'first samples', 'last samples'}, 'Location', 'best');
xlabel(ax, 'hold index');
ylabel(ax, 'R at bias (\Omega)');
title(ax, 'R at bias in each hold (medians of the first / last samples)');
grid(ax, 'on');
print(fig, file, '-dpng', '-r110');
clear cl
end
