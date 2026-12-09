function L = pbit_levels(R, t, opt, ref)
%PBIT_LEVELS  Telegraph detector for p-bit resistance traces (two main levels;
%   steps through intermediate levels allowed).
%
%   L = PBIT_LEVELS(R, t) looks for random switching between two main
%   resistance levels in R(t) (R in Ohm, t in s, vectors of equal length;
%   non-finite or non-positive R counts as "out").
%   L = PBIT_LEVELS(R, t, opt) overrides settings (struct; an unknown field or
%   a bad value is an error).
%   L = PBIT_LEVELS(R, t, opt, ref) gives reference levels ref = [R_low R_high]
%   (Ohm) from earlier windows. The window's own levels are used only when they
%   agree with ref (each within ref_tol of the reference step, in log R);
%   otherwise ref is used.
%
%   Method (x = log10 R):
%     1. weight of a sample = time to the next sample (last one: median step),
%        clipped to [0, 10 median steps];
%     2. noise sigma = 1.4826 MAD(diff x) / sqrt(2) (robust to the jumps);
%     3. own levels, level_method 'kde' (default): a time-weighted Gaussian
%        kernel density of x (bandwidth max(kde_bw_sigma sigma, 0.5-99.5 %
%        range / 200), kde_grid points). Neighbouring modes are merged (the
%        lighter into the heavier, closest pair first) while they are closer
%        than max(min_sep_sigma sigma, log10(1 + min_rel_step)) or the density
%        between them stays above kde_valley times the smaller peak. Modes
%        holding at least min_weight of the time are kept. level_pick 'split'
%        (default) cuts the kept modes into a low and a high group where the
%        time-weighted between-group variance is largest and takes the
%        heaviest mode of each group; 'outer' takes the lowest and the highest
%        kept mode, 'heavy' the two heaviest. Each level = median of the
%        samples in its basin; other kept modes are intermediate levels.
%        level_method 'twomeans' is the old split (start at the 10 / 90 %
%        quantiles, cluster medians). The own levels count (own_ok) only if
%        they are min_sep_sigma sigma and min_rel_step (relative R) apart and
%        the lighter side (the lighter group for 'split') holds min_weight of
%        the time. min_rel_step 0.10 keeps sub-levels a few % apart (seen on
%        052s R2C2, main step >= 25 %) in one level; lower it for a device
%        with a smaller step;
%     4. state by hysteresis (D = H - L): high when x >= H - hyst_frac D, low
%        when x <= L + hyst_frac D, else the state is kept (time on an
%        intermediate level counts for the state it was reached from); beyond
%        L - out_frac D or H + out_frac D a sample is "out" (no state);
%     5. a transition runs from the last sample in the old band to the first
%        one in the new band. It is abrupt when the two are at most abrupt_gap
%        samples apart; stepwise when they are further apart but single-sample
%        jumps of at least step_sigma sigma (signed sum) make at least
%        step_frac of the way (a step through intermediate levels); otherwise
%        gradual (drift). Stepwise transitions count as abrupt below;
%     6. switching = n_trans >= n_trans_min, both directions seen, at most
%        max(1, max_gradual_frac n_trans) gradual, frac_out < max_out_frac.
%   p_hiR = time fraction in the high-R state (NaN when more than half the time
%   is out). Raw rates: n_up / t_low, n_down / t_high. Corrected rates undo the
%   flips missed between samples (two-state Markov chain sampled every dt):
%   lambda = 1 - p01 - p10, r = -ln(lambda) / dt, rate_LH = r p01 / (p01 + p10).
%   Complete dwells lie between consecutive abrupt or stepwise transitions (a
%   transition is dated at its first sample in the new band).
%
%   Settings (defaults): level_method 'kde', level_pick 'split', kde_bw_sigma
%   1.5, kde_grid 400, kde_valley 0.6, min_sep_sigma 8, min_rel_step 0.10,
%   min_weight 0.02, ref_tol 0.35, hyst_frac 0.25, out_frac 0.5, abrupt_gap 3,
%   step_sigma 5, step_frac 0.5, n_trans_min 4, max_gradual_frac 0.25,
%   max_out_frac 0.2.
%
%   Fields of L: n, K (0 too few samples, 1 one level, 2 two own levels),
%   sigma, R_low_Ohm, R_high_Ohm (levels used), own_low_Ohm, own_high_Ohm,
%   sep_sigma, rel_step, own_ok, levels_source ('own' | 'ref' | 'none'),
%   level_method, n_modes, mode_Ohm, mode_weight (kept modes, low to high, and
%   their time fractions; 'kde' only), frac_out, frac_between, p_hiR, n_up,
%   n_down, n_trans, n_gradual, n_stepwise, t_low_s, t_high_s, rate_LH_raw_hz,
%   rate_HL_raw_hz, rate_LH_hz, rate_HL_hz, dwell_low_s, dwell_high_s,
%   dwell_low_mean_s, dwell_high_mean_s, n_dwell_low, n_dwell_high, state (per
%   sample 0 / 1 / NaN), switching, note.
%
%   See also RUN_PBIT_TEST, PBIT_REPORT, PBIT_SELFTEST.

    if nargin < 3 || isempty(opt); opt = struct(); end
    if nargin < 4; ref = []; end
    o = local_options(opt);
    R = double(R(:));
    t = double(t(:));
    if numel(R) ~= numel(t)
        error('pbit_levels:SizeMismatch', 'R and t must have the same length.');
    end
    n = numel(R);
    L = local_empty(n);
    L.level_method = o.level_method;
    good = isfinite(R) & R > 0 & isfinite(t);
    x = NaN(n, 1);
    x(good) = log10(R(good));
    L.n = sum(good);
    if L.n < 10
        L.note = 'too few samples';
        return;
    end

    dt = diff(t);
    dtmed = median(dt(dt > 0));
    if isempty(dtmed) || ~isfinite(dtmed); dtmed = 1; end
    w = min(max([dt; dtmed], 0), 10 * dtmed);
    wtot = sum(w);

    xg = x(good);
    wg = w(good);
    dx = diff(xg);
    L.sigma = max(1.4826 * median(abs(dx - median(dx))) / sqrt(2), 1e-5);

    if strcmp(o.level_method, 'kde')
        minSep = max(o.min_sep_sigma * L.sigma, log10(1 + o.min_rel_step));
        [Lx, Hx, wf, M] = local_kde(xg, wg, L.sigma, minSep, o);
        L.n_modes = numel(M.x);
        L.mode_Ohm = 10 .^ M.x(:).';
        L.mode_weight = M.w(:).';
    else
        [Lx, Hx, wf] = local_twomeans(xg, wg);
    end
    if isfinite(Lx) && isfinite(Hx)
        L.own_low_Ohm = 10^Lx;
        L.own_high_Ohm = 10^Hx;
        L.sep_sigma = (Hx - Lx) / L.sigma;
        L.rel_step = 10^(Hx - Lx) - 1;
        L.own_ok = L.sep_sigma >= o.min_sep_sigma && L.rel_step >= o.min_rel_step ...
            && wf >= o.min_weight;
    end
    L.K = 1 + double(L.own_ok);

    haveRef = numel(ref) == 2 && all(isfinite(ref)) && all(ref > 0) && ref(2) > ref(1);
    src = 'none';
    if L.own_ok
        src = 'own';
        if haveRef
            rx = log10(ref(:)');
            tol = o.ref_tol * (rx(2) - rx(1));
            if abs(Lx - rx(1)) > tol || abs(Hx - rx(2)) > tol
                src = 'ref';
                L.note = 'own levels differ from ref';
            end
        end
    elseif haveRef
        src = 'ref';
    end
    L.levels_source = src;
    if strcmp(src, 'none')
        L.note = local_note(L.note, 'one level');
        return;
    end
    if strcmp(src, 'ref')
        Lx = log10(ref(1));
        Hx = log10(ref(2));
    end
    D = Hx - Lx;
    L.R_low_Ohm = 10^Lx;
    L.R_high_Ohm = 10^Hx;

    out = ~good | x < Lx - o.out_frac * D | x > Hx + o.out_frac * D;
    loIn = Lx + o.hyst_frac * D;
    hiIn = Hx - o.hyst_frac * D;
    L.frac_out = sum(w(out)) / wtot;
    L.frac_between = sum(w(~out & x > loIn & x < hiIn)) / wtot;

    jmin = o.step_sigma * L.sigma;
    st = NaN(n, 1);
    tr = zeros(0, 4);                % [index in new band, +1 up / -1 down, abrupt or stepwise, stepwise]
    cur = NaN;
    lastBand = NaN;
    for i = 1:n
        if out(i); continue; end
        if x(i) >= hiIn
            b = 1;
        elseif x(i) <= loIn
            b = 0;
        else
            b = NaN;
        end
        if ~isnan(b)
            if isnan(cur)
                cur = b;
            elseif b ~= cur
                ab = (i - lastBand) <= o.abrupt_gap;
                sw = ~ab && local_stepwise(x(lastBand:i), jmin, o.step_frac);
                tr(end + 1, :) = [i, 2 * b - 1, ab || sw, sw]; %#ok<AGROW>
                cur = b;
            end
            lastBand = i;
        end
        st(i) = cur;
    end
    L.state = st;

    L.t_low_s = sum(w(st == 0));
    L.t_high_s = sum(w(st == 1));
    if L.frac_out <= 0.5 && L.t_low_s + L.t_high_s > 0
        L.p_hiR = L.t_high_s / (L.t_low_s + L.t_high_s);
    end
    L.n_trans = size(tr, 1);
    L.n_up = nnz(tr(:, 2) > 0);
    L.n_down = nnz(tr(:, 2) < 0);
    L.n_gradual = nnz(tr(:, 3) == 0);
    L.n_stepwise = nnz(tr(:, 4) == 1);
    L.rate_LH_raw_hz = local_div(L.n_up, L.t_low_s);
    L.rate_HL_raw_hz = local_div(L.n_down, L.t_high_s);

    s1 = st(1:end - 1);
    s2 = st(2:end);
    pr = ~isnan(s1) & ~isnan(s2) & dt <= 2 * dtmed;
    n0 = sum(pr & s1 == 0);
    n1 = sum(pr & s1 == 1);
    if n0 > 0 && n1 > 0
        p01 = sum(pr & s1 == 0 & s2 == 1) / n0;
        p10 = sum(pr & s1 == 1 & s2 == 0) / n1;
        lam = 1 - p01 - p10;
        if p01 + p10 == 0
            L.rate_LH_hz = 0;
            L.rate_HL_hz = 0;
        elseif lam > 0
            rt = -log(lam) / dtmed;
            L.rate_LH_hz = rt * p01 / (p01 + p10);
            L.rate_HL_hz = rt * p10 / (p01 + p10);
        else
            L.note = local_note(L.note, 'switching faster than the sampling');
        end
    end

    if L.n_trans >= 2
        tt = t(tr(:, 1));
        ab = tr(:, 3) == 1;
        k = find(ab(1:end - 1) & ab(2:end));
        d = tt(k + 1) - tt(k);
        hiAfter = tr(k, 2) > 0;
        L.dwell_high_s = d(hiAfter);
        L.dwell_low_s = d(~hiAfter);
    end
    L.n_dwell_low = numel(L.dwell_low_s);
    L.n_dwell_high = numel(L.dwell_high_s);
    if L.n_dwell_low > 0; L.dwell_low_mean_s = mean(L.dwell_low_s); end
    if L.n_dwell_high > 0; L.dwell_high_mean_s = mean(L.dwell_high_s); end

    gradOk = L.n_gradual <= max(1, o.max_gradual_frac * L.n_trans);
    L.switching = L.n_trans >= o.n_trans_min && L.n_up >= 1 && L.n_down >= 1 ...
        && gradOk && L.frac_out < o.max_out_frac;
    if ~L.switching
        why = {};
        if L.n_trans < o.n_trans_min; why{end + 1} = sprintf('%d transitions', L.n_trans); end
        if L.n_trans >= 1 && (L.n_up < 1 || L.n_down < 1); why{end + 1} = 'one direction only'; end
        if ~gradOk; why{end + 1} = sprintf('%d gradual', L.n_gradual); end
        if ~(L.frac_out < o.max_out_frac); why{end + 1} = sprintf('out %.2f', L.frac_out); end
        L.note = local_note(L.note, strjoin(why, ', '));
    end
end

function [Lx, Hx, wf, M] = local_kde(xg, wg, sig, minSep, o)
% Two main levels from the modes of a time-weighted kernel density of x.
    Lx = NaN;
    Hx = NaN;
    wf = 0;
    M = struct('x', zeros(0, 1), 'w', zeros(0, 1));
    xs = sort(xg);
    a = local_q(xs, 0.005);
    b = local_q(xs, 0.995);
    h = max(o.kde_bw_sigma * sig, (b - a) / 200);
    lo = a - 3 * h;
    ng = o.kde_grid;
    dg = (b - a + 6 * h) / (ng - 1);
    g = lo + (0:ng - 1).' * dg;
    in = xg >= lo & xg <= g(end);
    pos = (xg(in) - lo) / dg + 1;
    i0 = min(max(floor(pos), 1), ng - 1);
    fr = pos - i0;
    c = accumarray(i0, wg(in) .* (1 - fr), [ng 1]) + accumarray(i0 + 1, wg(in) .* fr, [ng 1]);
    m = ceil(4 * h / dg);
    f = conv(c, exp(-0.5 * ((-m:m).' * dg / h) .^ 2), 'same');
    fp = [-Inf; f; -Inf];
    pk = find(fp(2:end - 1) > fp(1:end - 2) & fp(2:end - 1) >= fp(3:end));
    wtot = max(sum(wg), eps);
    while true
        [vb, mass] = local_basins(f, pk, g, xg, wg, wtot);
        if numel(pk) < 2; break; end
        sep = diff(g(pk));
        vr = f(vb) ./ max(min(f(pk(1:end - 1)), f(pk(2:end))), realmin);
        score = max(minSep ./ max(sep, eps), vr / o.kde_valley);
        [smax, j] = max(score);
        if smax <= 1; break; end
        if mass(j) >= mass(j + 1)
            pk(j + 1) = [];
        else
            pk(j) = [];
        end
    end
    edges = [-Inf; g(vb); Inf];
    lev = NaN(numel(pk), 1);
    for j = 1:numel(pk)
        q = xg > edges(j) & xg <= edges(j + 1);
        if any(q); lev(j) = median(xg(q)); end
    end
    keep = find(mass >= o.min_weight & isfinite(lev));
    M.x = lev(keep);
    M.w = mass(keep);
    if numel(keep) < 2; return; end
    xk = lev(keep);
    wk = mass(keep);
    switch o.level_pick
        case 'split'
            best = -Inf;
            kb = 1;
            for k = 1:numel(keep) - 1
                wa = sum(wk(1:k));
                wb = sum(wk(k + 1:end));
                v = wa * wb * (sum(wk(k + 1:end) .* xk(k + 1:end)) / wb - sum(wk(1:k) .* xk(1:k)) / wa)^2;
                if v > best
                    best = v;
                    kb = k;
                end
            end
            [~, ia] = max(wk(1:kb));
            [~, ib] = max(wk(kb + 1:end));
            j1 = keep(ia);
            j2 = keep(kb + ib);
            wf = min(sum(wk(1:kb)), sum(wk(kb + 1:end)));
        case 'outer'
            j1 = keep(1);
            j2 = keep(end);
            wf = min(mass(j1), mass(j2));
        otherwise
            [~, s] = sort(wk, 'descend');
            jj = sort(keep(s(1:2)));
            j1 = jj(1);
            j2 = jj(2);
            wf = min(mass(j1), mass(j2));
    end
    Lx = lev(j1);
    Hx = lev(j2);
end

function [vb, mass] = local_basins(f, pk, g, xg, wg, wtot)
% Valley (density minimum) between neighbouring peaks and the time fraction of each basin.
    np = numel(pk);
    vb = zeros(max(np - 1, 0), 1);
    for j = 1:np - 1
        [~, k] = min(f(pk(j):pk(j + 1)));
        vb(j) = pk(j) + k - 1;
    end
    edges = [-Inf; g(vb); Inf];
    mass = zeros(np, 1);
    for j = 1:np
        mass(j) = sum(wg(xg > edges(j) & xg <= edges(j + 1))) / wtot;
    end
end

function [Lx, Hx, wf] = local_twomeans(xg, wg)
% Old split: two-means started at the 10 / 90 % quantiles; levels = cluster medians.
    Lx = NaN;
    Hx = NaN;
    wf = 0;
    xs = sort(xg);
    c = [local_q(xs, 0.1), local_q(xs, 0.9)];
    lab = xg > mean(c);
    for it = 1:100
        if all(lab) || ~any(lab); break; end
        c = [mean(xg(~lab)), mean(xg(lab))];
        nl = xg > mean(c);
        if isequal(nl, lab); break; end
        lab = nl;
    end
    if any(lab) && ~all(lab)
        Lx = median(xg(~lab));
        Hx = median(xg(lab));
        wf = min(sum(wg(~lab)), sum(wg(lab))) / max(sum(wg), eps);
    end
end

function s = local_stepwise(xs, jmin, frac)
% True when single-sample jumps of at least jmin (signed sum) make at least frac
% of the way from xs(1) to xs(end).
    xs = xs(isfinite(xs));
    d = diff(xs);
    way = xs(end) - xs(1);
    s = sign(way) * sum(d(abs(d) >= jmin)) >= frac * abs(way);
end

function o = local_options(opt)
    o.level_method = 'kde';
    o.level_pick = 'split';
    o.kde_bw_sigma = 1.5;
    o.kde_grid = 400;
    o.kde_valley = 0.6;
    o.min_sep_sigma = 8;
    o.min_rel_step = 0.10;
    o.min_weight = 0.02;
    o.ref_tol = 0.35;
    o.hyst_frac = 0.25;
    o.out_frac = 0.5;
    o.abrupt_gap = 3;
    o.step_sigma = 5;
    o.step_frac = 0.5;
    o.n_trans_min = 4;
    o.max_gradual_frac = 0.25;
    o.max_out_frac = 0.2;
    if ~isstruct(opt)
        error('pbit_levels:BadOptions', 'opt must be a struct.');
    end
    f = fieldnames(opt);
    for k = 1:numel(f)
        if ~isfield(o, f{k})
            error('pbit_levels:UnknownOption', 'Unknown detector option "%s".', f{k});
        end
        o.(f{k}) = opt.(f{k});
    end
    o.level_method = local_choice(o.level_method, 'level_method', {'kde', 'twomeans'});
    o.level_pick = local_choice(o.level_pick, 'level_pick', {'split', 'outer', 'heavy'});
    % name, lower bound, upper bound, lower bound included, integer
    lim = {'kde_bw_sigma', 0, Inf, false, false; 'kde_grid', 50, 5000, true, true; ...
           'kde_valley', 0, 1, false, false; 'min_sep_sigma', 0, Inf, true, false; ...
           'min_rel_step', 0, Inf, true, false; 'min_weight', 0, 0.5, true, false; ...
           'ref_tol', 0, Inf, false, false; 'hyst_frac', 0, 0.5, false, false; ...
           'out_frac', 0, Inf, false, false; 'abrupt_gap', 1, Inf, true, true; ...
           'step_sigma', 0, Inf, false, false; 'step_frac', 0, 1, false, false; ...
           'n_trans_min', 1, Inf, true, true; 'max_gradual_frac', 0, 1, true, false; ...
           'max_out_frac', 0, 1, false, false};
    for k = 1:size(lim, 1)
        v = o.(lim{k, 1});
        ok = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v <= lim{k, 3};
        if ok && lim{k, 4}; ok = v >= lim{k, 2}; elseif ok; ok = v > lim{k, 2}; end
        if ok && lim{k, 5}; ok = v == round(v); end
        if ~ok
            error('pbit_levels:BadOption', 'Detector option %s = %s is out of range.', ...
                  lim{k, 1}, mat2str(v));
        end
        o.(lim{k, 1}) = double(v);
    end
end

function v = local_choice(v, name, allowed)
    if isstring(v) && isscalar(v); v = char(v); end
    if ~ischar(v) || ~any(strcmp(v, allowed))
        error('pbit_levels:BadOption', 'Detector option %s must be one of: %s.', name, ...
              strjoin(allowed, ', '));
    end
end

function L = local_empty(n)
    L.n = 0;
    L.K = 0;
    L.sigma = NaN;
    L.R_low_Ohm = NaN;
    L.R_high_Ohm = NaN;
    L.own_low_Ohm = NaN;
    L.own_high_Ohm = NaN;
    L.sep_sigma = NaN;
    L.rel_step = NaN;
    L.own_ok = false;
    L.levels_source = 'none';
    L.level_method = '';
    L.n_modes = 0;
    L.mode_Ohm = zeros(1, 0);
    L.mode_weight = zeros(1, 0);
    L.frac_out = NaN;
    L.frac_between = NaN;
    L.p_hiR = NaN;
    L.n_up = 0;
    L.n_down = 0;
    L.n_trans = 0;
    L.n_gradual = 0;
    L.n_stepwise = 0;
    L.t_low_s = 0;
    L.t_high_s = 0;
    L.rate_LH_raw_hz = NaN;
    L.rate_HL_raw_hz = NaN;
    L.rate_LH_hz = NaN;
    L.rate_HL_hz = NaN;
    L.dwell_low_s = zeros(0, 1);
    L.dwell_high_s = zeros(0, 1);
    L.dwell_low_mean_s = NaN;
    L.dwell_high_mean_s = NaN;
    L.n_dwell_low = 0;
    L.n_dwell_high = 0;
    L.state = NaN(n, 1);
    L.switching = false;
    L.note = '';
end

function q = local_q(xs, p)
    m = numel(xs);
    pos = 1 + p * (m - 1);
    i0 = floor(pos);
    if i0 >= m
        q = xs(m);
    else
        q = xs(i0) + (pos - i0) * (xs(i0 + 1) - xs(i0));
    end
end

function r = local_div(a, b)
    if b > 0
        r = a / b;
    else
        r = NaN;
    end
end

function s = local_note(a, b)
    if isempty(a)
        s = b;
    elseif isempty(b)
        s = a;
    else
        s = [a '; ' b];
    end
end
