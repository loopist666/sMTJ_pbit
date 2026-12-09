function S = s9_stats(C, pre)
%S9_STATS  Abrupt SET counts per cycle type and per factor of stage 9 (R4C5).
%   S = S9_STATS(C, pre) takes the cycle table of s9_analyze (or the pooled
%   table of s9_pool, which has a column run) and returns a 1 x n cell of
%   lines, each starting with pre (e.g. '' or 'POOL '):
%     TYPE X (RESET kind, SET kind): the cycles of the type outside the
%       warm-up (block > 0), the cycles with an abrupt SET (run, cycle, bias,
%       hold number within its level, t_sw), the SET holds with a drop, the
%       medians of R_start, R_rstN, R0, dip1, q_min, rebound, V_rd (with the
%       number of cycles that reached it) and R_end;
%     WARMUP: the warm-up cycles (block 0), kept out of all counts;
%     FACTOR: RESET staircase (A + C) vs fast (B + D), SET staircase (A + B)
%       vs ramp (C + D), A (the 7a protocol) vs B + C + D: k / n cycles with
%       an abrupt SET, the two-sided Fisher exact p (sum of the hypergeometric
%       probabilities <= that of the table), medians of R0 and V_rd;
%     SPLIT: medians in the cycles with and without an abrupt SET.
%   A cycle has an abrupt SET if V_abr is finite. Exploration: no pass / fail.
if nargin < 2; pre = ''; end
pre = char(pre);
if ~istable(C) || height(C) == 0
    S = {[pre 'TYPE none: no cycles with data']};
    return;
end
C.type = string(C.type);
hasRun = any(strcmp(C.Properties.VariableNames, 'run'));
ab = isfinite(C.V_abr);
u = C.blk > 0;
tt = 'ABCD';
S = cell(1, 0);
for j = 1:4
    g = u & C.type == string(tt(j));
    S{end + 1} = sprintf('%sTYPE %s (%s): %s', pre, tt(j), local_kind(tt(j)), ...
                         local_body(C, g, ab, hasRun)); %#ok<AGROW>
end
w = C.blk == 0;
if any(w)
    S{end + 1} = sprintf('%sWARMUP (block 0, type %s, not counted): %s', pre, ...
                         char(join(unique(C.type(w)), '')), local_body(C, w, ab, hasRun));
else
    S{end + 1} = sprintf('%sWARMUP: none', pre);
end
iA = C.type == "A";
iB = C.type == "B";
iC = C.type == "C";
iD = C.type == "D";
S{end + 1} = local_factor(pre, 'RESET', 'staircase (A+C)', u & (iA | iC), 'fast (B+D)', u & (iB | iD), C, ab);
S{end + 1} = local_factor(pre, 'SET', 'staircase (A+B)', u & (iA | iB), 'ramp (C+D)', u & (iC | iD), C, ab);
S{end + 1} = local_factor(pre, '7a protocol', 'A', u & iA, 'B+C+D', u & ~iA, C, ab);
g1 = u & ab;
g0 = u & ~ab;
S{end + 1} = sprintf(['%sSPLIT (block > 0) cycles with an abrupt SET %d vs without %d, medians: R_start %s, ' ...
                      'last RESET read %s, R0 %s Ohm, dip1 %s, rebound %s'], pre, ...
                     sum(g1), sum(g0), local_mg(C.R_start, g1, g0, 1), local_mg(C.R_rstN, g1, g0, 1), ...
                     local_mg(C.R0, g1, g0, 1), local_mg(C.dip1, g1, g0, 3), local_mg(C.reb, g1, g0, 3));
end

% ------------------------------------------------------------------------
function s = local_body(C, g, ab, hasRun)
% Counts and medians of the cycles g.
n = sum(g);
k = sum(g & ab);
s = sprintf('%d cycles, abrupt SET in %d', n, k);
if k > 0
    s = [s ' (' local_list(C, g & ab, hasRun) ')'];
end
if n == 0; return; end
v = C.V_rd(g);
s = [s sprintf(['; SET holds with a drop %d; medians: R_start %s, last RESET read %s, R0 %s Ohm, dip1 %s, ' ...
                'low %s, rebound x%s, V_rd %s (reached in %d of %d), last SET read %s Ohm'], ...
               sum(C.n_abr(g), 'omitnan'), local_g(local_med(C.R_start(g)), 1), ...
               local_g(local_med(C.R_rstN(g)), 1), local_g(local_med(C.R0(g)), 1), ...
               local_g(local_med(C.dip1(g)), 3), local_g(local_med(C.q_min(g)), 3), ...
               local_g(local_med(C.reb(g)), 3), local_v(local_med(v)), sum(isfinite(v)), n, ...
               local_g(local_med(C.R_end(g)), 1))];
end

function s = local_list(C, g, hasRun)
% "run cN +V V #k at t s" per cycle with an abrupt SET.
i = find(g);
p = cell(1, numel(i));
for m = 1:numel(i)
    r = i(m);
    q = '';
    if hasRun; q = [char(C.run(r)) ' ']; end
    p{m} = sprintf('%sc%d %+.2f V #%d at %.2f s', q, C.cyc(r), C.V_abr(r), C.k_abr(r), C.t_sw(r));
end
s = strjoin(p, ', ');
end

function s = local_factor(pre, name, la, ga, lb, gb, C, ab)
% k / n with an abrupt SET in the two groups, Fisher p, medians of R0 and V_rd.
k1 = sum(ga & ab);
n1 = sum(ga);
k2 = sum(gb & ab);
n2 = sum(gb);
s = sprintf(['%sFACTOR %s: %s %d / %d with an abrupt SET vs %s %d / %d, Fisher p %s; medians: R0 %s Ohm, ' ...
             'V_rd %s vs %s'], pre, name, la, k1, n1, lb, k2, n2, local_g(local_fisher(k1, n1, k2, n2), 3), ...
            local_mg(C.R0, ga, gb, 1), local_v(local_med(C.V_rd(ga))), local_v(local_med(C.V_rd(gb))));
end

function p = local_fisher(k1, n1, k2, n2)
% Two-sided Fisher exact p of the 2 x 2 table [k1, n1 - k1; k2, n2 - k2].
p = NaN;
if n1 < 1 || n2 < 1; return; end
N = n1 + n2;
K = k1 + k2;
x = max(0, n1 - (N - K)):min(K, n1);
pr = exp(local_lnc(K, x) + local_lnc(N - K, n1 - x) - local_lnc(N, n1));
p0 = exp(local_lnc(K, k1) + local_lnc(N - K, n1 - k1) - local_lnc(N, n1));
p = min(1, sum(pr(pr <= p0 * (1 + 1e-7))));
end

function v = local_lnc(n, k)
% log of the binomial coefficient (n over k).
v = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1);
end

function s = local_kind(t)
switch t
    case 'A'; s = 'RESET staircase, SET staircase';
    case 'B'; s = 'RESET fast, SET staircase';
    case 'C'; s = 'RESET staircase, SET ramp';
    otherwise; s = 'RESET fast, SET ramp';
end
end

% ------------------------------------------------------------------------
function s = local_mg(x, g1, g0, d)
% "median(x(g1)) vs median(x(g0))" with d decimals.
s = [local_g(local_med(x(g1)), d) ' vs ' local_g(local_med(x(g0)), d)];
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function s = local_v(v)
if isfinite(v); s = sprintf('%+.3f V', v); else; s = 'none'; end
end

function s = local_g(v, d)
if isfinite(v); s = sprintf(sprintf('%%.%df', d), v); else; s = 'NaN'; end
end
