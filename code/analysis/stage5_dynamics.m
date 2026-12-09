% stage5_dynamics.m -- offline analysis of the R4C5 stage 5 runs (no instrument).
% One-step map of the read: log R_post = a(V) + b * (log R_pre - x0) + e,
% fitted separately for the negative (RESET) and the positive (SET) holds,
% pooled over the three main runs and the three calibration runs. b < 1: the
% read relaxes toward a bias-dependent fixed point R*(V); b = 1: a pure
% multiplicative step. Prints the per-bias intercepts, b (pooled; and with run
% offsets, i.e. from the within-run spread only), per-bias slopes, the residual
% SD, the residual lag-1 autocorrelation and trend per run, the equivalent
% logistic width of the threshold "ratio > 1.15" for the RESET attempts, and
% the multi-level separation (d' of adjacent attempt levels).
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
U = fullfile(K, 'users', 'zhengliang_lin');
cd(K);
setup_paths('zhengliang_lin');
raw = fullfile(U, 'data', 'raw');
sfx = '_device_018S_R4C5_pbit_pbit_test';
src = {'5a', '2026-12-09_030157', true; '5b', '2026-12-09_030846', true; '5a2', '2026-12-09_031802', true; ...
       'cal5a', '2026-12-09_030123', false; 'cal5b', '2026-12-09_030821', false; 'cal5a2', '2026-12-09_031737', false};
nS = size(src, 1);
run = []; ord = []; V = []; Rpre = []; Rpost = []; Re = [];
for k = 1:nS
    W = pbit_write_report(fullfile(raw, [src{k, 2} sfx]), '', struct('kind', 'holds'));
    H = W.holds;
    n = height(H);
    run = [run; repmat(k, n, 1)]; %#ok<AGROW>
    ord = [ord; H.hold_index]; %#ok<AGROW>
    V = [V; round(H.bias_V, 2)]; %#ok<AGROW>
    Rpre = [Rpre; H.R_pre_Ohm]; %#ok<AGROW>
    Rpost = [Rpost; H.R_post_Ohm]; %#ok<AGROW>
    Re = [Re; H.R_end_Ohm]; %#ok<AGROW>
    fprintf('DATA %s: %d holds (%d negative, %d positive), durations %s s\n', src{k, 1}, n, ...
            sum(H.bias_V < 0), sum(H.bias_V > 0), mat2str(unique(round(H.duration_s))));
end
ok = isfinite(Rpre) & isfinite(Rpost) & Rpre > 0 & Rpost > 0;
x0 = log(70);
fprintf('DATA pooled: %d holds with finite reads; x0 = log(70 Ohm)\n', sum(ok));

for pol = [-1 1]
    if pol < 0; nm = 'RESET'; else; nm = 'SET'; end
    sel = ok & sign(V) == pol;
    x = log(Rpre(sel)) - x0;
    y = log(Rpost(sel));
    v = V(sel);
    rr = run(sel);
    o = ord(sel);
    lev = unique(v);
    % M1: per-bias intercepts + common slope
    [c1, se1, ~, s1, df1] = local_ols([v == lev.', x], y);
    b1 = c1(end);
    fprintf('\n%s M1 (pooled): n %d, b %.3f +- %.3f (p vs 1: %.3g), residual SD %.4f (log units, df %d)\n', ...
            nm, numel(y), b1, se1(end), local_p((b1 - 1) / se1(end), df1), s1, df1);
    % M2: + run offsets (b from the within-run spread)
    ru = unique(rr);
    Xr = double(rr == ru(2:end).');
    [c2, se2, res2, s2, df2] = local_ols([v == lev.', Xr, x], y);
    b2 = c2(end);
    fprintf('%s M2 (run offsets): b %.3f +- %.3f (p vs 1: %.3g), residual SD %.4f (df %d); run offsets vs %s:', ...
            nm, b2, se2(end), local_p((b2 - 1) / se2(end), df2), s2, df2, src{ru(1), 1});
    for j = 2:numel(ru)
        fprintf(' %s %+.2f %% (+- %.2f)', src{ru(j), 1}, 100 * c2(numel(lev) + j - 1), 100 * se2(numel(lev) + j - 1));
    end
    fprintf('\n');
    for i = 1:numel(lev)
        m = v == lev(i);
        a = c1(i);
        Rfix = NaN;
        if b1 < 1; Rfix = exp(x0 + (a - x0) / (1 - b1)); end
        bi = NaN; sbi = NaN;
        if sum(m) >= 8 && max(x(m)) - min(x(m)) >= 0.08
            [ci, sei] = local_ols([ones(sum(m), 1), x(m)], y(m));
            bi = ci(2); sbi = sei(2);
        end
        fprintf('%s %+.2f V: n %3d, R_pre %.1f..%.1f Ohm, predicted read after (R_pre 70 Ohm) %.1f Ohm (ratio %.3f), fixed point (M1) %.1f Ohm, own slope %.2f +- %.2f\n', ...
                nm, lev(i), sum(m), min(Rpre(sel & V == lev(i))), max(Rpre(sel & V == lev(i))), exp(a), exp(a) / 70, Rfix, bi, sbi);
    end
    for k = find([src{:, 3}])
        m = rr == k;
        if sum(m) < 6; continue; end
        [~, is] = sort(o(m));
        e = res2(m);
        e = e(is);
        cc = corrcoef(e(1:end - 1), e(2:end));
        r1 = cc(1, 2);
        [ct, set_] = local_ols([ones(numel(e), 1), (1:numel(e)).' / 100], e);
        fprintf('%s residuals %s: n %d, SD %.4f, lag-1 r %.3f (z %.2f), trend %+.4f per 100 holds (p %.3g)\n', ...
                nm, src{k, 1}, numel(e), std(e), r1, r1 * sqrt(numel(e)), ct(2), local_p(ct(2) / set_(2), numel(e) - 2));
    end
    if pol < 0
        % threshold width of the attempts (ratio > 1.15), per main run, with M2
        for k = find([src{:, 3}])
            ma = rr == k;
            xs = median(x(ma));
            off = 0;
            j = find(ru == k);
            if j > 1; off = c2(numel(lev) + j - 1); end
            av = c2(1:numel(lev));
            levA = unique(v(ma));
            levA = levA(abs(levA) >= 0.85 & abs(levA) <= 1.27);
            mV = NaN(size(levA));
            for i = 1:numel(levA)
                mV(i) = av(lev == levA(i)) + off + b2 * xs - (xs + x0);   % mean log ratio
            end
            [aa, is] = sort(abs(levA));
            mV = mV(is);
            ic = find(mV(1:end - 1) < log(1.15) & mV(2:end) >= log(1.15), 1);
            if isempty(ic)
                fprintf('RESET threshold %s: no crossing of log(1.15)\n', src{k, 1});
                continue;
            end
            sl = (mV(ic + 1) - mV(ic)) / (aa(ic + 1) - aa(ic));
            Vc = aa(ic) + (log(1.15) - mV(ic)) / sl;
            wq = s2 / sl * sqrt(3) / pi;
            Pp = 0.5 * erfc((log(1.15) - mV) / (s2 * sqrt(2)));
            kk = arrayfun(@(q) sum(rr == k & abs(v + q) < 1e-9 & (y - (x + x0)) > log(1.15)), aa);
            nn = arrayfun(@(q) sum(rr == k & abs(v + q) < 1e-9), aa);
            fprintf(['RESET threshold %s (start median %.1f Ohm): crossing %.4f V, slope of the mean log ratio %.2f per V, ' ...
                     'residual SD %.4f -> sigma_V %.4f V, logistic w %.4f V; predicted P %s; observed %s\n'], ...
                    src{k, 1}, exp(xs + x0), Vc, sl, s2, s2 / sl, wq, mat2str(round(Pp.', 2)), ...
                    strjoin(arrayfun(@(a, b) sprintf('%d/%d', a, b), kk.', nn.', 'UniformOutput', false), ' '));
        end
        % model-free: pooled within-cell SD of the log ratio (cells: run x |V|, attempts only)
        lr = y - (x + x0);
        ss = 0; dfp = 0;
        for k = find([src{:, 3}])
            for q = unique(v(rr == k)).'
                m = rr == k & v == q;
                if sum(m) >= 2
                    ss = ss + sum((lr(m) - mean(lr(m))).^2);
                    dfp = dfp + sum(m) - 1;
                end
            end
        end
        fprintf('RESET pooled within-cell SD of log ratio (run x bias): %.4f (df %d)\n', sqrt(ss / dfp), dfp);
    end
end

% multi-level: read after each attempt, per main run and |V|
for k = find([src{:, 3}])
    m = ok & run == k & V < 0;
    q = unique(V(m));
    q = sort(abs(q(abs(q) >= 0.85 & abs(q) <= 1.27)));
    mu = NaN(size(q)); sd = mu; nq = mu;
    for i = 1:numel(q)
        mm = m & abs(V + q(i)) < 1e-9;
        nq(i) = sum(mm);
        mu(i) = mean(Rpost(mm));
        sd(i) = std(Rpost(mm));
    end
    dpr = diff(mu) ./ sqrt((sd(1:end - 1).^2 + sd(2:end).^2) / 2);
    fprintf('\nLEVELS %s: |V| %s\n  mean read after %s Ohm\n  SD %s Ohm\n  adjacent d'' %s; pairs with d'' >= 3: %d of %d\n', ...
            src{k, 1}, mat2str(q.'), mat2str(round(mu.', 1)), mat2str(round(sd.', 2)), mat2str(round(dpr.', 1)), ...
            sum(dpr >= 3), numel(dpr));
    sP = ok & run == k & V > 0;
    sN = ok & run == k & V < 0;
    fprintf('  read after / R at bias (end of hold): SET median %.3f, RESET median %.3f\n', ...
            median(Rpost(sP) ./ Re(sP)), median(Rpost(sN) ./ Re(sN)));
end

function [c, se, res, s, df] = local_ols(X, y)
% Ordinary least squares with columns that are all zero removed.
keep = any(X ~= 0, 1);
c = NaN(size(X, 2), 1);
se = c;
Xk = X(:, keep);
ck = Xk \ y;
res = y - Xk * ck;
df = numel(y) - size(Xk, 2);
s = sqrt(sum(res.^2) / df);
C = s^2 * inv(Xk.' * Xk); %#ok<MINV>
c(keep) = ck;
se(keep) = sqrt(diag(C));
end

function p = local_p(t, df)
% Two-sided p of a t statistic (base MATLAB).
p = betainc(df / (df + t^2), df / 2, 0.5);
end
