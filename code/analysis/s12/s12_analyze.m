function A = s12_analyze(runDir, M, oDir)
%S12_ANALYZE  One gibbs run of stage 12 (time-multiplexed Ising network on R4C5, drop mode).
%   A = S12_ANALYZE(runDir, M, oDir) with runDir a RUN_PBIT_TEST run directory
%   (pbit_gibbs.csv, pbit_gibbs_block_*.json, measurement_data.csv), M the meta
%   struct of PBIT_R4C5_STAGE12 (tag; P = V50 / w / v_lo / v_hi used; ref = the
%   reference curve V50 / w; cfg with theta and r_pre_min) and oDir the output
%   folder (made; the network report of PBIT_GIBBS_REPORT goes to oDir/report).
%   Lines:
%     RUN    updates, valid (up), invalid by cause, clipped
%     FIT    logistic fit (S11_FIT) of all valid updates: label, V50, w with
%            95 % bootstrap intervals; the used and the reference curve
%     PV     per |V|: k/n, P [Wilson 95 %], P_used
%     RATIO  R_post / R_pre classes (fixed edges 0.60 0.75 0.90 1.10),
%            ambiguous fraction (0.65 to 0.85), medians of up / down updates
%     READS  R_pre (after the RESET), R_lrs (read after the pre-SET), R_post of
%            up / down updates: medians, first / last third
%     MEM    lag-1 correlation of the residuals y - P(|V|) over the valid
%            updates in time order (memory of the cell between updates; the
%            field is in |V|), permutation p; raw P(up | previous up / down)
%     GR     the summary lines of PBIT_GIBBS_REPORT
%     BLOCK  per block: updates, valid, up, clipped; tvd to P_B / P_cal / P_eff
%            with base95 and labels
%     NET    per 2-spin block: <m1 m2> +- 2 se, Boltzmann and calibrated
%            values, <m1>, <m2>, P(up | I < 0) and P(up | I > 0); 'as J' when
%            <m1 m2> has the sign of J12 and |<m1 m2>| > 2 se, 'wrong' when the
%            other sign is that clear, else 'weak'
%   A fields: tag, lines, summary, png, report_png, fit, pv, G, net (struct
%   array name / J12 / mm / se / mm_B / mm_cal / m / P_I / n_I / sign), U.
%   Base MATLAB only.
if ~exist(oDir, 'dir'); mkdir(oDir); end
A = struct('tag', M.tag, 'lines', {{}}, 'summary', {{}}, 'png', '', 'report_png', '', 'fit', struct(), ...
           'pv', table(), 'G', struct(), 'net', struct([]), 'U', table());
L = {};
f = fullfile(runDir, 'pbit_gibbs.csv');
if ~isfile(f)
    A.lines = {'RUN no pbit_gibbs.csv'};
    A.summary = {'RUN no gibbs data'};
    return;
end
io = detectImportOptions(f, 'VariableNamingRule', 'preserve');
io = setvartype(io, intersect({'block', 'state'}, io.VariableNames), 'string');
U = sortrows(readtable(f, io), 'timestamp_s');
A.U = U;
N = height(U);
P = M.P;
rmin = M.cfg.r_pre_min;
D = struct('N', N, 'valid', U.valid == 1, 'up', U.m_new == 1, 'Va', round(U.V_abs_V, 3), ...
           'Rpre', U.R_pre_Ohm, 'Rpost', U.R_post_Ohm, 'ratio', U.ratio, 'I', U.field_I, 'Rl', NaN(N, 1));
blk = cellstr(U.block);
[D.bn, ~, D.bi] = unique(blk, 'stable');
valid = D.valid;
up = D.up;
nNaN = nnz(~isfinite(D.ratio));
nLow = nnz(isfinite(D.ratio) & D.Rpre < rmin);
L{end + 1} = sprintf(['RUN %d updates in %d blocks (%s): %d valid (%d up), %d invalid (%d with R_pre < %g Ohm = ' ...
                      'RESET not taken, %d without both reads), %d clipped'], N, numel(D.bn), strjoin(D.bn.', ' '), ...
                     nnz(valid), nnz(valid & up), nnz(~valid), nLow, rmin, nNaN, nnz(U.clipped == 1));
% logistic fit of all valid updates
F = s11_fit(D.Va(valid), double(up(valid)), [], 200, 101);
A.fit = F;
t = sprintf('FIT all valid updates: %s, n %d, k %d, V50 %.4f V [%.4f %.4f], w %.4f V [%.4f %.4f]', F.label, F.n, ...
            F.k, F.V50, F.V50_ci, F.w, F.w_ci);
if strcmp(F.label, 'steep'); t = [t sprintf(', gap %.3f..%.3f V', F.gap)]; end
L{end + 1} = sprintf('%s; used V50 %.4f w %.4f; reference V50 %.4f w %.4f', t, P.V50, P.w, M.ref.V50, M.ref.w);
% P per |V|
vu = unique(D.Va(valid));
z = zeros(numel(vu), 1);
pv = table(vu, z, z, z, z, z, z, 'VariableNames', {'absV', 'n', 'k', 'P', 'P_lo', 'P_hi', 'P_used'});
for j = 1:numel(vu)
    s = valid & abs(D.Va - vu(j)) < 1e-9;
    pv.n(j) = nnz(s);
    pv.k(j) = nnz(s & up);
    pv.P(j) = pv.k(j) / pv.n(j);
    [pv.P_lo(j), pv.P_hi(j)] = local_wilson(pv.k(j), pv.n(j));
    pv.P_used(j) = 1 / (1 + exp(-(vu(j) - P.V50) / P.w));
end
A.pv = pv;
c = arrayfun(@(j) sprintf('%.3f %d/%d %.2f [%.2f %.2f] %.2f', pv.absV(j), pv.k(j), pv.n(j), pv.P(j), pv.P_lo(j), ...
             pv.P_hi(j), pv.P_used(j)), (1:height(pv)).', 'UniformOutput', false);
L{end + 1} = ['PV |V| k/n P [95 %] P_used: ' strjoin(c.', '; ')];
% R_post / R_pre classes
fr = isfinite(D.ratio);
cnt = histcounts(D.ratio(fr), [0 0.6 0.75 0.9 1.1 Inf]);
amb = nnz(fr & D.ratio >= 0.65 & D.ratio <= 0.85) / max(nnz(fr), 1);
L{end + 1} = sprintf(['RATIO R_post / R_pre: < 0.60 %d, 0.60-0.75 %d, 0.75-0.90 %d, 0.90-1.10 %d, > 1.10 %d; ' ...
                      'ambiguous (0.65 to 0.85) %.2f; median up %.3f, down %.3f'], cnt, amb, ...
                     local_med(D.ratio(valid & up)), local_med(D.ratio(valid & ~up)));
% reads; R_lrs = the read after the pre-SET hold (the hold before the RESET)
try
    W = pbit_write_report(runDir, '', struct('kind', 'holds'));
    H = W.holds;
    [tf, loc] = ismember(U.set_hold - 1, H.hold_index);
    ok = tf;
    ok(tf) = H.bias_V(loc(tf)) > 0;
    D.Rl(ok) = H.R_post_Ohm(loc(ok));
catch ex
    L{end + 1} = ['READS holds failed: ' ex.message];
end
t1 = local_thirds(D.Rpre);
t2 = local_thirds(D.Rl);
L{end + 1} = sprintf(['READS R_pre (after the RESET) median %.4g Ohm [IQR %.4g %.4g], first / last third %.4g / ' ...
                      '%.4g; R_lrs (after the pre-SET) %.4g Ohm, %.4g / %.4g; R_post up %.4g, down %.4g Ohm'], ...
                     local_med(D.Rpre), local_q(D.Rpre, [0.25 0.75]), t1, local_med(D.Rl), t2, ...
                     local_med(D.Rpost(valid & up)), local_med(D.Rpost(valid & ~up)));
% memory between updates
if strcmp(F.label, 'ok')
    cv = [F.V50, F.w];
    cn = 'fit';
else
    cv = [P.V50, P.w];
    cn = 'used';
end
res = double(up) - 1 ./ (1 + exp(-(D.Va - cv(1)) / cv(2)));
x = res(valid);
r1 = local_lag1(x);
pm = NaN;
if isfinite(r1)
    rs = RandStream('mt19937ar', 'Seed', 7);
    nb = 2000;
    c0 = 0;
    for k = 1:nb
        if abs(local_lag1(x(randperm(rs, numel(x))))) >= abs(r1); c0 = c0 + 1; end
    end
    pm = (c0 + 1) / (nb + 1);
end
xu = up(valid);
pu = [NaN NaN];
if numel(xu) >= 3
    prv = [false; xu(1:end - 1)];
    fst = [true; false(numel(xu) - 1, 1)];
    pu = [mean(xu(prv & ~fst)), mean(xu(~prv & ~fst))];
end
L{end + 1} = sprintf(['MEM residual lag-1 r %.3f (permutation p %.3f, %d valid updates, %s curve); ' ...
                      'P(up | previous up) %.2f, P(up | previous down) %.2f (raw, field not removed)'], r1, pm, ...
                     numel(x), cn, pu);
[A, L] = local_network(A, L, runDir, oDir, M, D, blk);
A.lines = L;
A.summary = local_summary(A, amb, r1, pm);
try
    A.png = local_plot(D, pv, F, P, M, A.net, fullfile(oDir, sprintf('%s_stage12.png', M.tag)));
catch ex
    A.lines{end + 1} = ['PLOT failed: ' ex.message];
end
end

% ------------------------------------------------------------------------
function [A, L] = local_network(A, L, runDir, oDir, M, D, blk)
% PBIT_GIBBS_REPORT lines, BLOCK and NET lines.
net = struct('name', {}, 'J12', {}, 'mm', {}, 'se', {}, 'mm_B', {}, 'mm_cal', {}, 'm', {}, 'P_I', {}, ...
             'n_I', {}, 'sign', {});
try
    G = pbit_gibbs_report(runDir, fullfile(oDir, 'report'), struct('burn_sweeps', 1, 'n_boot', 200, 'seed', 1, ...
                          'title', sprintf('R4C5 stage 12 %s', M.tag)));
catch ex
    L{end + 1} = ['GR failed: ' ex.message];
    A.net = net;
    return;
end
A.G = G;
rp = fullfile(oDir, 'report', 'gibbs_report.png');
if isfile(rp); A.report_png = rp; end
for j = 1:numel(G.lines)
    L{end + 1} = ['GR ' G.lines{j}]; %#ok<AGROW>
end
for b = 1:numel(G.blocks)
    B = G.blocks(b);
    L{end + 1} = sprintf(['BLOCK %s: %d spins, %d updates (%d valid, %d up, %d clipped), %d after the burn-in; tvd B ' ...
                          '%.3f (base95 %.3f, %s), cal %.3f (%.3f, %s), eff %.3f (%.3f, %s)'], B.name, B.n, B.N, ...
                         B.n_valid, B.n_up, B.n_clipped, B.N_post, B.tvd_B, B.b95_B, B.lab_B, B.tvd_cal, ...
                         B.b95_cal, B.lab_cal, B.tvd_eff, B.b95_eff, B.lab_eff); %#ok<AGROW>
    if B.n ~= 2; continue; end
    J12 = B.J(1, 2);
    mm = B.mm_mean(1);
    se = B.mm_se(1);
    if sign(mm) == sign(J12) && abs(mm) > 2 * se
        sg = 'as J';
    elseif sign(mm) == -sign(J12) && abs(mm) > 2 * se
        sg = 'wrong';
    else
        sg = 'weak';
    end
    s = strcmp(blk, B.name) & D.valid;
    nI = [nnz(s & D.I < 0), nnz(s & D.I > 0)];
    pI = [nnz(s & D.I < 0 & D.up), nnz(s & D.I > 0 & D.up)] ./ max(nI, 1);
    pI(nI == 0) = NaN;
    pid = 1 ./ (1 + exp([2, -2] * B.beta * abs(J12)));
    net(end + 1) = struct('name', B.name, 'J12', J12, 'mm', mm, 'se', se, 'mm_B', B.mm_B(1), ...
                          'mm_cal', B.mm_cal(1), 'm', B.m_mean, 'P_I', pI, 'n_I', nI, 'sign', sg); %#ok<AGROW>
    L{end + 1} = sprintf(['NET %s (J12 %+g, beta %g): <m1 m2> %+.2f +- %.2f (2 se), Boltzmann %+.2f, cal %+.2f; ' ...
                          '<m1> %+.2f, <m2> %+.2f; P(up | I < 0) %.2f (n %d), P(up | I > 0) %.2f (n %d), ideal ' ...
                          '%.2f / %.2f; %s'], B.name, J12, B.beta, mm, 2 * se, B.mm_B(1), B.mm_cal(1), B.m_mean, ...
                         pI(1), nI(1), pI(2), nI(2), pid, sg); %#ok<AGROW>
end
A.net = net;
end

function s = local_summary(A, amb, r1, pm)
% Short lines for the SUMMARY of the runner.
F = A.fit;
s = {sprintf('FIT %s V50 %.4f w %.4f (n %d, k %d)', F.label, F.V50, F.w, F.n, F.k), ...
     sprintf('RATIO ambiguous %.2f; MEM lag-1 %.3f (p %.3f)', amb, r1, pm)};
for k = 1:numel(A.net)
    q = A.net(k);
    s{end + 1} = sprintf('NET %s <m1m2> %+.2f +- %.2f vs Boltzmann %+.2f: %s', q.name, q.mm, 2 * q.se, ...
                         q.mm_B, q.sign); %#ok<AGROW>
end
end

function [lo, hi] = local_wilson(k, n)
% 95 % Wilson interval of k successes in n.
if n == 0; lo = NaN; hi = NaN; return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function m = local_med(x)
x = x(isfinite(x));
if isempty(x); m = NaN; else; m = median(x); end
end

function q = local_q(x, p)
% Quantiles by linear interpolation (base MATLAB).
x = sort(x(isfinite(x)));
n = numel(x);
if n == 0; q = NaN(size(p)); return; end
if n == 1; q = repmat(x, size(p)); return; end
q = interp1(linspace(0, 1, n), x, p);
end

function t = local_thirds(x)
% Medians of the first and the last third of the finite values in order.
x = x(isfinite(x));
n = numel(x);
if n < 3; t = [NaN NaN]; return; end
k = floor(n / 3);
t = [median(x(1:k)), median(x(end - k + 1:end))];
end

function r = local_lag1(x)
% Lag-1 autocorrelation (NaN with fewer than 3 values or no spread).
x = x(:);
x = x(isfinite(x));
r = NaN;
if numel(x) < 3; return; end
x = x - mean(x);
d = sum(x .^ 2);
if d <= 0; return; end
r = sum(x(1:end - 1) .* x(2:end)) / d;
end
