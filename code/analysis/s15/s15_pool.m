function P = s15_pool(As, pDir)
%S15_POOL  Stage 15 (RESET-verify + write cycle) pool over run tags.
%
%   P = S15_POOL(As, pDir) takes the S15_ANALYZE results As (cell, in run
%   order) and returns P with fields lines (P15 ...), png, label, LV (pooled
%   levels per test bias), fit (pooled no-state s curve), pb (pooled p-bit
%   fit), sep (pooled level separation) and cdf (pooled RESET CDF with the
%   interval-censored logistic fit of |V_R|). Lines: P15 TAG (per tag), P15
%   RUNDIFF (no-state s curve per tag against one common curve, LR test; per
%   test bias one-way ANOVA of r1 and R_fin over the tags and the largest
%   difference of the tag means of R_fin in pooled within-tag SDs;
%   "reproducibility n/a" with one tag), P15 LEVEL (pooled, per test bias),
%   P15 SEP, P15 SFIT, P15 PBIT, P15 STATE (medians of R_pre, R_v, R0, |V_R|
%   and R0u per tag; one-way ANOVA of R0, |V_R| and R0u over the tags and a
%   chi-square test of R ok; n/a with one tag), P15 RLADDER (pooled, one per
%   ladder bias), P15 RCDF (pooled; LR test of one RESET threshold fit against
%   one per tag) and P15 LABEL. With pDir: stage15_pool.png, stage15_pool.txt
%   and s15_pool_levels.csv. MATLAB only.
if nargin < 2; pDir = ''; end
if isstruct(As); As = {As}; end
c = As{1}.cfg;
thr = double(c.thr);
rf = double(c.Rref);
Vl = double(c.test.V(:)).';
nV = numel(Vl);
nT = numel(As);
L = {};
U = table();
R = table();
St = table();
rssS = 0;
okS = true;
for i = 1:nT
    A = As{i};
    F = A.fit;
    Ri = A.R;
    Ui = A.U;
    Si = A.St;
    oc = local_str(Ri, 'outcome');
    nRun = nnz(oc ~= "not_run");
    nOk = nnz(oc == "ready" | oc == "inband");
    rs = local_col(Ri, 'n_steps') > 0 & oc == "ready";
    vR = local_col(Ri, 'V_R');
    L{end + 1} = sprintf(['P15 TAG %s: R_cal %s Ohm; R ok %d/%d, ready after steps %d, V_R median %s V, R0 median ' ...
                          '%s Ohm; %d writes (R ok %d); RESET CDF V50 %s V, fit V50_R %s V, w_R %s V; no-state V_h ' ...
                          '%s V, w %s V; p-bit V50 %s V, width %s V; separable levels r1 %d / R_fin %d / s %d; ' ...
                          'label %s'], A.tag, local_g(A.R_cal, 4), nOk, nRun, nnz(rs), local_g(local_med(vR(rs)), 3), ...
                         local_g(local_med(local_col(Ri, 'R0')), 4), height(Ui), nnz(local_col(Ui, 'R_ok') == 1), ...
                         A.cdf.v50txt, local_g(A.cdf.fit.V50, 4), local_g(A.cdf.fit.w, 3), local_g(F.a0, 4), ...
                         local_g(F.w0, 3), local_g(A.pb.V50, 4), local_g(A.pb.wp, 3), A.sep.r1_ns, A.sep.fin_ns, ...
                         A.sep.s_ns, A.label); %#ok<AGROW>
    if isfinite(F.sd0) && F.n >= 5
        rssS = rssS + F.sd0 ^ 2 * max(F.n - 2, 1);
    else
        okS = false;
    end
    if height(Ui) > 0
        Ui.ti = i * ones(height(Ui), 1);
        U = [U; Ui]; %#ok<AGROW>
    end
    if height(Ri) > 0
        Ri.ti = i * ones(height(Ri), 1);
        R = [R; Ri]; %#ok<AGROW>
    end
    if height(Si) > 0
        Si.ti = i * ones(height(Si), 1);
        St = [St; Si]; %#ok<AGROW>
    end
end
ti = local_col(U, 'ti');
Vt = local_col(U, 'V_t');
sU = local_col(U, 's');
r1 = local_col(U, 'r1');
rfin = local_col(U, 'R_fin');
R0u = local_col(U, 'R0u');
k = isfinite(sU) & isfinite(Vt);
n = nnz(k);
fit = struct('n', n, 'a0', NaN, 'w0', NaN, 'sd0', NaN, 'p_diff', NaN);
if n >= 5 && numel(unique(Vt(k))) >= 2
    [t0, rss0] = local_lsq(Vt(k), sU(k));
    fit.a0 = t0(1);
    fit.w0 = t0(2);
    fit.sd0 = sqrt(rss0 / max(n - 2, 1));
    if nT >= 2 && okS
        LR = max(n * log(rss0 / max(rssS, 1e-300)), 0);
        fit.p_diff = gammainc(LR / 2, (2 * (nT - 1)) / 2, 'upper');
    end
end
pA1 = NaN(1, nV);
pA2 = NaN(1, nV);
dS = NaN(1, nV);
for v = 1:nV
    kv = abs(Vt - Vl(v)) < 1e-9;
    pA1(v) = local_anova(r1(kv), ti(kv));
    pA2(v) = local_anova(rfin(kv), ti(kv));
    dS(v) = local_shift(rfin(kv), ti(kv));
end
a0s = cellfun(@(A) A.fit.a0, As);
if nT < 2
    L{end + 1} = sprintf(['P15 RUNDIFF reproducibility n/a (1 tag: %s, no-state V_h %s V); the comparison of the s ' ...
                          'curve, r1 and R_fin across tags needs >= 2 tags'], As{1}.tag, local_g(a0s(1), 4));
else
    L{end + 1} = sprintf(['P15 RUNDIFF no-state V_h per tag %s V (spread %s V); one common s curve vs one per tag: ' ...
                          'LR p %s; per test bias %s V ANOVA over the tags p(r1) %s, p(R_fin) %s; largest difference of ' ...
                          'the tag means of R_fin %s pooled within-tag SDs'], mat2str(round(a0s, 3)), ...
                         local_g(max(a0s) - min(a0s), 3), local_g(fit.p_diff, 2), mat2str(Vl), mat2str(round(pA1, 3)), ...
                         mat2str(round(pA2, 3)), mat2str(round(dS, 2)));
end
LV = local_levels(U, Vl);
for i = 1:nV
    L{end + 1} = sprintf(['P15 LEVEL %.3f V: n %d (R ok %d); R0u median %s; r1 %s +- %s, R_fin %s +- %s Ohm; R0u - r1 ' ...
                          'median %s Ohm; s %s +- %s (median %s); P(s > %g) %d/%d = %s (CI %s..%s)'], LV.V(i), LV.n(i), ...
                         LV.n_ok(i), local_g(LV.R0u_med(i), 4), local_g(LV.r1_m(i), 4), local_g(LV.r1_sd(i), 3), ...
                         local_g(LV.fin_m(i), 4), local_g(LV.fin_sd(i), 3), local_g(LV.drop_med(i), 3), ...
                         local_g(LV.s_m(i), 3), local_g(LV.s_sd(i), 2), local_g(LV.s_med(i), 3), thr, LV.k_sw(i), ...
                         LV.n_sw(i), local_g(LV.p_sw(i), 2), local_g(LV.p_lo(i), 2), local_g(LV.p_hi(i), 2)); %#ok<AGROW>
end
sp = local_seps(LV);
L{end + 1} = sprintf(['P15 SEP pooled adjacent d'' r1 %s, R_fin %s, s %s; separable levels r1 %d, R_fin %d, s %d of %d; ' ...
                      'mutual information r1 %s, R_fin %s, s %s bits (max %s)'], mat2str(round(sp.r1_dp, 2)), ...
                     mat2str(round(sp.fin_dp, 2)), mat2str(round(sp.s_dp, 2)), sp.r1_ns, sp.fin_ns, sp.s_ns, nV, ...
                     local_g(sp.r1_mi, 3), local_g(sp.fin_mi, 3), local_g(sp.s_mi, 3), local_g(sp.mi_max, 3));
L{end + 1} = sprintf('P15 SFIT pooled n %d: no-state V_h %s V, w %s V, residual SD %s; median s %s at %s V', n, ...
                     local_g(fit.a0, 4), local_g(fit.w0, 3), local_g(fit.sd0, 3), mat2str(round(LV.s_med.', 2)), ...
                     mat2str(Vl));
pb = local_pfit(U);
L{end + 1} = sprintf(['P15 PBIT pooled P(s > %g) %s at %s V; ML fit V50 %s V, width %s V (LR p %s); test biases with ' ...
                      '0.1 <= P <= 0.9: %d of %d'], thr, mat2str(round(LV.p_sw.', 2)), mat2str(Vl), ...
                     local_g(pb.V50, 4), local_g(pb.wp, 3), local_g(pb.p_lr, 2), pb.ns, nV);
oc = local_str(R, 'outcome');
tR = local_col(R, 'ti');
ran = oc ~= "not_run";
okR = ran & (oc == "ready" | oc == "inband");
rsA = local_col(R, 'n_steps') > 0 & oc == "ready";
VR = local_col(R, 'V_R');
vRa = abs(VR);
vRa(~rsA) = NaN;
R0 = local_col(R, 'R0');
Rpre = local_col(R, 'R_pre');
Rv = local_col(R, 'R_v');
pR0 = local_anova(R0(ran), tR(ran));
pVR = local_anova(vRa, tR);
pRu = local_anova(R0u, ti);
kOk = zeros(1, nT);
nRn = zeros(1, nT);
tx = cell(1, nT);
for i = 1:nT
    q = tR == i;
    kOk(i) = nnz(q & okR);
    nRn(i) = nnz(q & ran);
    tx{i} = sprintf('%s R ok %d/%d, R_pre %s, R_v %s, R0 %s Ohm, |V_R| %s V, R0u %s Ohm', As{i}.tag, kOk(i), nRn(i), ...
                    local_g(local_med(Rpre(q)), 4), local_g(local_med(Rv(q)), 4), local_g(local_med(R0(q & ran)), 4), ...
                    local_g(local_med(vRa(q)), 3), local_g(local_med(R0u(ti == i)), 4));
end
pOkT = local_chi2(kOk, nRn);
C = local_pcdf(As);
if nT < 2
    L{end + 1} = sprintf('P15 STATE medians (1 tag): %s; differences of R0 and V_R across tags n/a (1 tag)', tx{1});
else
    L{end + 1} = sprintf(['P15 STATE medians per tag (|V_R| of R-verifies ready after steps): %s; ANOVA over the tags ' ...
                          'p(R0) %s, p(|V_R|) %s, p(R0u) %s; chi-square p(R ok) %s; RESET threshold one fit vs one per ' ...
                          'tag LR p %s'], strjoin(tx, ' | '), local_g(pR0, 2), local_g(pVR, 2), local_g(pRu, 2), ...
                         local_g(pOkT, 2), local_g(C.p_tag, 2));
end
Vlad = zeros(1, 0);
for i = 1:nT
    Vlad = [Vlad, round(double(As{i}.cfg.R.V(:)).', 3)]; %#ok<AGROW>
end
if height(St) == 0
    L{end + 1} = 'P15 RLADDER no ladder steps in any tag (every R-verify in band or not run)';
else
    Vlad = [Vlad, round(St.V.', 3)];
end
Vlad = unique(Vlad);
[~, o] = sort(abs(Vlad));
Vlad = Vlad(o);
if height(St) > 0
    for i = 1:numel(Vlad)
        k = abs(St.V - Vlad(i)) < 1e-9;
        nr = nnz(rsA & abs(VR - Vlad(i)) < 1e-9);
        no = nnz(oc == "overshoot" & abs(VR - Vlad(i)) < 1e-9);
        L{end + 1} = sprintf(['P15 RLADDER %+.2f V (pooled): reached %d, ready %d, overshoot %d, early end %d; read ' ...
                              'median %s Ohm, R at bias median %s Ohm; Imax %s mA, hits %d (in %d steps)'], Vlad(i), ...
                             nnz(k), nr, no, nnz(k & St.early == 1), local_g(local_med(St.R_post(k)), 4), ...
                             local_g(local_med(St.Rb_med(k)), 4), local_g(local_max(St.Imax_mA(k)), 3), ...
                             sum(St.n_hits(k)), nnz(k & St.n_hits > 0)); %#ok<AGROW>
    end
end
pc = strjoin(arrayfun(@(v, p) sprintf('%.2f:%s', v, local_g(p, 2)), C.V, C.P, 'UniformOutput', false), ' ');
ptx = 'n/a (1 tag)';
if nT >= 2; ptx = local_g(C.p_tag, 2); end
L{end + 1} = sprintf(['P15 RCDF pooled P(|V_R| <= |V|) over %d R-verifies that stepped (%d RESET in the ladder, ' ...
                      'not_ready counted beyond the top): %s; V50 %s V; interval-censored logistic V50_R %s V, w_R %s V ' ...
                      '(n %d, edge %d); one fit vs one per tag: LR p %s'], C.n, C.k, pc, C.v50txt, ...
                     local_g(C.fit.V50, 4), local_g(C.fit.w, 3), C.fit.n, C.fit.edge, ptx);
nRunA = nnz(ran);
nOkA = nnz(okR);
pOk = NaN;
if nRunA > 0; pOk = nOkA / nRunA; end
mw = local_med(R0(ran) - rf);
parts = {};
if nRunA == 0
    parts{end + 1} = 'R-verify n/a';
elseif pOk >= 0.6 && mw >= 5
    parts{end + 1} = 'window reopened';
elseif pOk < 0.2
    parts{end + 1} = 'RESET-verify fails';
elseif pOk >= 0.6
    parts{end + 1} = 'RESET-verify works, window < 5 Ohm';
else
    parts{end + 1} = 'RESET-verify partial';
end
mxv = local_max(Rv);
if isfinite(mxv) && mxv > 100; parts{end + 1} = sprintf('over-RESET (R_v up to %s Ohm)', local_g(mxv, 4)); end
spn = local_span(VR(rsA), Vlad);
if spn >= 3; parts{end + 1} = sprintf('RESET p-bit spread (V_R over %d ladder levels)', spn); end
nsep = max(sp.r1_ns, sp.fin_ns);
rho = local_spear(Vt, sU);
med = LV.s_med(isfinite(LV.s_med));
nInv = nnz(diff(med) < 0);
mono = isfinite(rho) && rho >= 0.6 && nInv <= 1;
pbit = mono && any(sp.s_dp < 2);
if nsep >= 3
    parts{end + 1} = sprintf('multi-level write (%d separable levels)', nsep);
elseif nsep == 0
    parts{end + 1} = 'separable levels n/a';
else
    parts{end + 1} = sprintf('%d separable level(s)', nsep);
end
if pbit
    parts{end + 1} = 'p-bit (monotonic, overlapping)';
elseif mono
    parts{end + 1} = 'monotonic';
elseif numel(med) < 3
    parts{end + 1} = 'monotonic n/a';
else
    parts{end + 1} = 'not monotonic';
end
pfin = pA2(isfinite(pA2));
if nT < 2 || ~isfinite(fit.p_diff) || isempty(pfin)
    parts{end + 1} = 'reproducibility n/a';
elseif fit.p_diff >= 0.05 && min(pfin) >= 0.05 / nV
    parts{end + 1} = 'reproducible across tags';
else
    parts{end + 1} = 'tag-dependent';
end
if nT >= 2
    ps = [pR0, pOkT, C.p_tag];
    if ~any(isfinite(ps))
        parts{end + 1} = 'RESET state n/a';
    elseif all(ps(isfinite(ps)) >= 0.05)
        parts{end + 1} = 'RESET state same across tags';
    else
        parts{end + 1} = 'RESET state tag-dependent';
    end
end
lab = strjoin(parts, ' + ');
L{end + 1} = sprintf(['P15 LABEL %s (loose, pooled over %d tag(s): R ok %d/%d = %s%%, median R0 - Rref %s Ohm (Rref ' ...
                      '%g); window reopened if R ok >= 60%% and median R0 - Rref >= 5 Ohm; RESET-verify fails if R ok ' ...
                      '< 20%%; over-RESET if any R_v > 100 Ohm; RESET p-bit spread if the ready V_R span >= 3 ladder ' ...
                      'levels; p-bit if Spearman(V_t, s) >= 0.6 (here %s), <= 1 inversion of the median s (here %d) and ' ...
                      'some adjacent d''(s) < 2; reproducible if RUNDIFF LR p >= 0.05 and every ANOVA p(R_fin) >= 0.05 / ' ...
                      '%d; RESET state same if the STATE p(R0), p(R ok) and the RCDF LR p are >= 0.05)'], lab, nT, nOkA, ...
                     nRunA, local_g(100 * pOk, 3), local_g(mw, 3), rf, local_g(rho, 2), nInv, nV);
P = struct('lines', {L}, 'png', '', 'fit', fit, 'pb', pb, 'sep', sp, 'LV', LV, 'cdf', C, 'label', lab);
if isempty(pDir); return; end
if ~exist(pDir, 'dir'); mkdir(pDir); end
writetable(LV, fullfile(pDir, 's15_pool_levels.csv'));
try
    P.png = local_plot(As, U, LV, fit, pb, C, fullfile(pDir, 'stage15_pool.png'), lab);
catch ex
    P.lines{end + 1} = ['P15 png failed: ' ex.message];
end
fid = fopen(fullfile(pDir, 'stage15_pool.txt'), 'w');
fprintf(fid, '%s\n', P.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function v = local_col(T, nm)
% Numeric column nm of the table T as a double column (NaN when T has no such variable).
if istable(T) && any(strcmp(T.Properties.VariableNames, nm))
    v = double(T.(nm));
else
    v = NaN(height(T), 1);
end
end

function v = local_str(T, nm)
% String column nm of the table T (empty strings when T has no such variable).
if istable(T) && any(strcmp(T.Properties.VariableNames, nm))
    v = string(T.(nm));
else
    v = strings(height(T), 1);
end
end

function C = local_pcdf(As)
% Pooled RESET CDF: P(|V_R| <= |V|) per ladder bias (union of the tag ladders)
% over the R-verifies that stepped (not_ready counted beyond the top), V50 by
% linear interpolation where it crosses 0.5, the interval-censored logistic ML
% fit over all tags (each R-verify censored on the ladder of its own tag, as
% s15_analyze) and p_tag, the LR test of the pooled fit against one fit per
% tag (chi2, 2 (nT - 1) df; NaN with one tag or when a tag has no fit).
nT = numel(As);
Vall = zeros(1, 0);
a = zeros(0, 1);
b = zeros(0, 1);
vr = zeros(0, 1);
nll = 0;
okF = true;
for i = 1:nT
    Vi = abs(double(As{i}.cfg.R.V(:)).');
    Vall = [Vall, Vi]; %#ok<AGROW>
    Fi = As{i}.cdf.fit;
    if isfinite(Fi.nll); nll = nll + Fi.nll; else; okF = false; end
    Ri = As{i}.R;
    oc = local_str(Ri, 'outcome');
    q = find(local_col(Ri, 'n_steps') > 0 & ismember(oc, ["ready", "overshoot", "not_ready"]));
    if isempty(q); continue; end
    VR = abs(local_col(Ri, 'V_R'));
    VL = abs(local_col(Ri, 'V_last'));
    ai = -Inf(numel(q), 1);
    bi = Inf(numel(q), 1);
    vi = Inf(numel(q), 1);
    for m = 1:numel(q)
        r = q(m);
        [~, kk] = min(abs(Vi - VL(r)));
        if oc(r) == "not_ready"
            ai(m) = Vi(kk);
        else
            vi(m) = VR(r);
            bi(m) = Vi(kk);
            if kk > 1; ai(m) = Vi(kk - 1); end
        end
    end
    a = [a; ai]; %#ok<AGROW>
    b = [b; bi]; %#ok<AGROW>
    vr = [vr; vi]; %#ok<AGROW>
end
Vu = unique(round(Vall, 3));
C = struct('V', Vu, 'P', NaN(size(Vu)), 'n', numel(vr), 'k', nnz(isfinite(vr)), 'V50', NaN, 'v50txt', 'n/a', ...
           'fit', struct('n', 0, 'V50', NaN, 'w', NaN, 'nll', NaN, 'edge', false), 'p_tag', NaN);
if C.n == 0 || isempty(Vu); return; end
for i = 1:numel(Vu)
    C.P(i) = nnz(vr <= Vu(i) + 1e-9) / C.n;
end
i5 = find(C.P >= 0.5, 1);
if isempty(i5)
    C.v50txt = sprintf('> %.2f', Vu(end));
elseif i5 == 1
    C.V50 = Vu(1);
    C.v50txt = sprintf('<= %.2f', Vu(1));
else
    C.V50 = Vu(i5 - 1) + (0.5 - C.P(i5 - 1)) / (C.P(i5) - C.P(i5 - 1)) * (Vu(i5) - Vu(i5 - 1));
    C.v50txt = sprintf('%.3f', C.V50);
end
C.fit = local_rfit(a, b, Vu);
if nT >= 2 && okF && isfinite(C.fit.nll)
    LR = max(2 * (C.fit.nll - nll), 0);
    C.p_tag = gammainc(LR / 2, (2 * (nT - 1)) / 2, 'upper');
end
end

function F = local_rfit(a, b, Vl)
% Interval-censored logistic ML fit of a threshold v in (a, b]: P = F(b) -
% F(a), F(v) = 1 / (1 + exp(-(v - V50) / w)) (bounded: V50 0.3..2.5 V, w
% 0.003..0.5 V), as s15_analyze. edge: V50 outside the ladder +- 0.05 V, w
% >= 0.45 V or w at its lower bound (spread not resolved by the ladder).
F = struct('n', numel(a), 'V50', NaN, 'w', NaN, 'nll', NaN, 'edge', false);
if F.n < 3 || ~any(isfinite(b)) || ~any(isfinite(a)); return; end
f = @(t) local_inll(t, a, b);
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
best = Inf;
tb = [NaN NaN];
for v0 = [Vl(1), median(Vl), Vl(end)]
    for lw0 = log([0.01 0.05 0.2])
        [t, r] = fminsearch(f, [v0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
F.V50 = min(max(tb(1), 0.3), 2.5);
F.w = exp(min(max(tb(2), log(0.003)), log(0.5)));
F.nll = best;
F.edge = F.V50 < Vl(1) - 0.05 || F.V50 > Vl(end) + 0.05 || F.w >= 0.45 || F.w <= 0.0031;
end

function r = local_inll(t, a, b)
% Negative log-likelihood of the interval-censored bounded logistic (local_rfit).
vh = min(max(t(1), 0.3), 2.5);
w = exp(min(max(t(2), log(0.003)), log(0.5)));
Fa = 1 ./ (1 + exp(-(a - vh) / w));
Fb = 1 ./ (1 + exp(-(b - vh) / w));
r = -sum(log(max(Fb - Fa, 1e-12)));
end

function p = local_chi2(k, n)
% Chi-square test of equal proportions k ./ n over the groups with n > 0 (NaN
% with fewer than two such groups; 1 when the pooled proportion is 0 or 1).
q = n > 0;
k = k(q);
n = n(q);
p = NaN;
if numel(n) < 2; return; end
p0 = sum(k) / sum(n);
if p0 <= 0 || p0 >= 1
    p = 1;
    return;
end
e1 = n * p0;
e0 = n * (1 - p0);
x2 = sum((k - e1) .^ 2 ./ e1 + ((n - k) - e0) .^ 2 ./ e0);
p = gammainc(x2 / 2, (numel(n) - 1) / 2, 'upper');
end

function [th, rss] = local_lsq(V, y)
% Least squares of the no-state logistic s = 1 / (1 + exp(-(V_t - V_h) / w))
% with fminsearch from a few starts (the same starts as s15_analyze); th = [V_h w]
% (bounds in local_rss: w 0.005..0.5 V, V_h 0.5..2.0 V).
f = @(t) local_rss(t, V, y);
best = Inf;
tb = [NaN NaN];
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
for a0 = [min(V), median(V), max(V)]
    for lw0 = log([0.02 0.08])
        [t, r] = fminsearch(f, [a0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
rss = best;
th = [min(max(tb(1), 0.5), 2), exp(min(max(tb(2), log(0.005)), log(0.5)))];
end

function r = local_rss(t, V, y)
% Bounded: w 0.005..0.5 V, V_h 0.5..2.0 V.
lw = min(max(t(2), log(0.005)), log(0.5));
vh = min(max(t(1), 0.5), 2);
m = 1 ./ (1 + exp(-(V - vh) / exp(lw)));
r = sum((y - m) .^ 2);
end

function p = local_anova(y, g)
% One-way ANOVA of y over the groups g (finite values only): p of the F test
% (NaN with fewer than two groups or no within-group degrees of freedom; with
% zero within-group spread p = 1 when the group means agree, else 0).
k = isfinite(y) & isfinite(g);
y = y(k);
g = g(k);
p = NaN;
gl = unique(g);
ng = numel(gl);
n = numel(y);
if ng < 2 || n - ng < 1; return; end
m = mean(y);
ssb = 0;
ssw = 0;
for i = 1:ng
    yi = y(g == gl(i));
    ssb = ssb + numel(yi) * (mean(yi) - m) ^ 2;
    ssw = ssw + sum((yi - mean(yi)) .^ 2);
end
d1 = ng - 1;
d2 = n - ng;
if ssw <= 0
    p = double(ssb <= 0);
    return;
end
F = (ssb / d1) / (ssw / d2);
p = betainc(d2 / (d2 + d1 * F), d2 / 2, d1 / 2);
end

function d = local_shift(y, g)
% Largest absolute difference of the group means in pooled within-group SDs
% (NaN with fewer than two groups or no within-group degrees of freedom).
k = isfinite(y) & isfinite(g);
y = y(k);
g = g(k);
d = NaN;
gl = unique(g);
ng = numel(gl);
if ng < 2; return; end
mu = zeros(ng, 1);
ss = 0;
df = 0;
for i = 1:ng
    yi = y(g == gl(i));
    mu(i) = mean(yi);
    ss = ss + sum((yi - mu(i)) .^ 2);
    df = df + numel(yi) - 1;
end
if df < 1; return; end
d = (max(mu) - min(mu)) / max(sqrt(ss / df), 1e-9);
end

function LV = local_levels(U, Vl)
% One row per test bias (as s15_analyze): n, n_ok (R ok), median R0u, mean /
% SD of r1, R_fin, s, s30, median s, median drop R0u - r1, median R_fin - r1,
% median relaxation slope, p-bit count k_sw / n_sw with the Wilson 95 % interval.
nV = numel(Vl);
cols = {'V', 'n', 'n_ok', 'R0u_med', 'r1_m', 'r1_sd', 'fin_m', 'fin_sd', 'drop_med', 's_m', 's_sd', 's_med', ...
        's30_m', 's30_sd', 'dfin_med', 'sl_med', 'k_sw', 'n_sw', 'p_sw', 'p_lo', 'p_hi'};
X = struct();
for i = 1:numel(cols); X.(cols{i}) = NaN(nV, 1); end
for i = 1:nV
    X.V(i) = Vl(i);
    if height(U) == 0; X.n(i) = 0; X.k_sw(i) = 0; X.n_sw(i) = 0; continue; end
    k = abs(U.V_t - Vl(i)) < 1e-9;
    X.n(i) = nnz(k);
    X.n_ok(i) = nnz(k & U.R_ok == 1);
    X.R0u_med(i) = local_med(U.R0u(k));
    [X.r1_m(i), X.r1_sd(i)] = local_msd(U.r1(k));
    [X.fin_m(i), X.fin_sd(i)] = local_msd(U.R_fin(k));
    X.drop_med(i) = local_med(U.drop(k));
    [X.s_m(i), X.s_sd(i)] = local_msd(U.s(k));
    X.s_med(i) = local_med(U.s(k));
    [X.s30_m(i), X.s30_sd(i)] = local_msd(U.s30(k));
    X.dfin_med(i) = local_med(U.dfin(k));
    X.sl_med(i) = local_med(U.rslope(k));
    w = U.sw(k);
    w = w(isfinite(w));
    X.k_sw(i) = sum(w);
    X.n_sw(i) = numel(w);
    if ~isempty(w); X.p_sw(i) = mean(w); end
    [X.p_lo(i), X.p_hi(i)] = local_wilson(X.k_sw(i), X.n_sw(i));
end
LV = struct2table(X);
end

function [m, s] = local_msd(x)
% Mean and SD of the finite values (SD NaN with fewer than two).
x = x(isfinite(x));
m = NaN;
s = NaN;
if ~isempty(x); m = mean(x); end
if numel(x) >= 2; s = std(x); end
end

function S = local_seps(LV)
% Level separation in test-bias order for r1, R_fin and s: adjacent d', the
% number of separable levels (greedy, d' >= 2 to every kept level) and the
% Gaussian mutual information (bits), as s15_analyze.
S = struct();
nm = {'r1', 'fin', 's'};
for i = 1:3
    mu = LV.([nm{i} '_m']);
    sd = LV.([nm{i} '_sd']);
    [S.([nm{i} '_ns']), S.([nm{i} '_dp'])] = local_sep(mu, sd, LV.n);
    S.([nm{i} '_mi']) = local_mi(mu, sd);
end
S.mi_max = log2(max(nnz(LV.n >= 2), 1));
end

function [ns, dp] = local_sep(mu, sd, n)
nL = numel(mu);
dp = NaN(1, max(nL - 1, 0));
for i = 1:nL - 1
    dp(i) = local_dp(mu(i), sd(i), mu(i + 1), sd(i + 1));
end
k = find(isfinite(mu) & isfinite(sd) & n >= 2).';
ns = 0;
if isempty(k); return; end
ns = 1;
kept = false(1, nL);
kept(k(1)) = true;
for i = k(2:end)
    d = arrayfun(@(j) local_dp(mu(j), sd(j), mu(i), sd(i)), find(kept));
    if all(d >= 2)
        ns = ns + 1;
        kept(i) = true;
    end
end
end

function d = local_dp(m1, s1, m2, s2)
% d' of two levels (NaN when a mean or an SD is missing, i.e. fewer than two values).
d = NaN;
if ~all(isfinite([m1 s1 m2 s2])); return; end
d = abs(m2 - m1) / sqrt(max((s1 ^ 2 + s2 ^ 2) / 2, 1e-12));
end

function b = local_mi(mu, sd)
% Mutual information (bits) between an equiprobable input over the levels and
% a Gaussian read (SD floor 5 % of the median SD, >= 1e-3), as s15_analyze.
k = isfinite(mu) & isfinite(sd);
mu = mu(k);
sd = sd(k);
b = NaN;
if numel(mu) < 2; return; end
sd = max(sd, max(1e-3, 0.05 * median(sd)));
y = linspace(min(mu - 6 * sd), max(mu + 6 * sd), 4000);
dy = y(2) - y(1);
pk = zeros(numel(mu), numel(y));
for i = 1:numel(mu)
    pk(i, :) = exp(-0.5 * ((y - mu(i)) / sd(i)) .^ 2) / (sqrt(2 * pi) * sd(i));
end
py = mean(pk, 1);
q = py > 0;
hy = -sum(py(q) .* log2(py(q))) * dy;
hyx = mean(0.5 * log2(2 * pi * exp(1) * sd .^ 2));
b = max(hy - hyx, 0);
end

function P = local_pfit(U)
% Maximum-likelihood logistic P(sw = 1) = 1 / (1 + exp(-(V_t - V50) / wp))
% (bounded: V50 0.5..2.0 V, wp 0.003..0.5 V) with the LR test against a constant
% P and ns = number of test biases with 0.1 <= observed P <= 0.9 (as s15_analyze).
P = struct('n', 0, 'k', 0, 'V50', NaN, 'wp', NaN, 'dev', NaN, 'dev0', NaN, 'p_lr', NaN, 'ns', 0);
if height(U) == 0; return; end
q = isfinite(U.sw) & isfinite(U.V_t);
V = U.V_t(q);
y = U.sw(q);
P.n = numel(y);
P.k = sum(y);
vl = unique(V).';
for v = vl
    pv = mean(y(V == v));
    if pv >= 0.1 && pv <= 0.9; P.ns = P.ns + 1; end
end
if P.n < 5 || numel(vl) < 2; return; end
f = @(t) local_nll(t, V, y);
opt = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-7, 'TolFun', 1e-10);
best = Inf;
tb = [NaN NaN];
for a0 = [min(V), median(V), max(V)]
    for lw0 = log([0.01 0.05 0.2])
        [t, r] = fminsearch(f, [a0, lw0], opt);
        if r < best
            best = r;
            tb = t;
        end
    end
end
P.V50 = min(max(tb(1), 0.5), 2);
P.wp = exp(min(max(tb(2), log(0.003)), log(0.5)));
P.dev = 2 * best;
pm = min(max(mean(y), 1e-9), 1 - 1e-9);
P.dev0 = -2 * sum(y * log(pm) + (1 - y) * log(1 - pm));
P.p_lr = erfc(sqrt(max(P.dev0 - P.dev, 0) / 2));
end

function r = local_nll(t, V, y)
% Negative log-likelihood of the bounded logistic (local_pfit).
vh = min(max(t(1), 0.5), 2);
w = exp(min(max(t(2), log(0.003)), log(0.5)));
p = 1 ./ (1 + exp(-(V - vh) / w));
p = min(max(p, 1e-9), 1 - 1e-9);
r = -sum(y .* log(p) + (1 - y) .* log(1 - p));
end

function [lo, hi] = local_wilson(k, n)
% Wilson 95 % interval of k / n.
lo = NaN; hi = NaN;
if ~(n > 0); return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function r = local_spear(x, y)
% Spearman rank correlation of the finite pairs (NaN with fewer than 4).
k = isfinite(x) & isfinite(y);
r = NaN;
if nnz(k) < 4; return; end
a = local_rank(x(k));
b = local_rank(y(k));
if std(a) == 0 || std(b) == 0; return; end
cc = corrcoef(a, b);
r = cc(1, 2);
end

function r = local_rank(x)
% Ranks with ties averaged.
x = x(:);
[xs, i] = sort(x);
n = numel(x);
r0 = (1:n).';
j = 1;
while j <= n
    k = j;
    while k < n && xs(k + 1) == xs(j); k = k + 1; end
    r0(j:k) = (j + k) / 2;
    j = k + 1;
end
r = zeros(n, 1);
r(i) = r0;
end

function m = local_med(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = median(x); end
end

function m = local_max(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = max(x); end
end

function n = local_span(v, Vl)
% Ladder levels spanned by the biases v (index range + 1 on the ladder Vl; 0 when none).
v = v(isfinite(v));
n = 0;
if isempty(v) || isempty(Vl); return; end
ix = zeros(numel(v), 1);
for i = 1:numel(v)
    [~, ix(i)] = min(abs(Vl - v(i)));
end
n = max(ix) - min(ix) + 1;
end

function s = local_g(v, d)
if isempty(v) || ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function png = local_plot(As, U, LV, fit, pb, C, png, lab)
% 2 x 2 figure: (a) R_fin per test bias by tag (dot) with mean +- SD (square),
% (b) s against the test bias by tag with the per-tag no-state fits and the
% pooled fit (dashed), (c) P(s > thr) per test bias by tag and pooled (95 % CI)
% with the pooled ML fit, (d) RESET CDF P(|V_R| <= |V|) over the negative
% ladder by tag and pooled with the pooled interval-censored logistic fit.
c = As{1}.cfg;
thr = double(c.thr);
rf = double(c.Rref);
Vl = double(c.test.V(:)).';
nV = numel(Vl);
nT = numel(As);
tc = lines(max(nT, 1));
ox = 0.3 * ((1:nT) - (nT + 1) / 2) / max(nT, 1);
dv = 0.012 * ((1:nT) - (nT + 1) / 2);
vv = linspace(min(Vl) - 0.1, max(Vl) + 0.1, 200);
ti = local_col(U, 'ti');
Vt = local_col(U, 'V_t');
rfin = local_col(U, 'R_fin');
sU = local_col(U, 's');
tags = cellfun(@(A) A.tag, As, 'UniformOutput', false);
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, {sprintf('R4C5 stage 15 (RESET-verify) pool over %d tag(s): %s', nT, strjoin(tags, ', ')), lab}, ...
      'Interpreter', 'none', 'FontSize', 11);
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    xa = zeros(0, 1);
    ya = zeros(0, 1);
    xm = NaN(1, nV);
    ym = NaN(1, nV);
    ys = zeros(1, nV);
    for i = 1:nV
        y = rfin(ti == t & abs(Vt - Vl(i)) < 1e-9 & isfinite(rfin));
        xa = [xa; i + ox(t) + zeros(numel(y), 1)]; %#ok<AGROW>
        ya = [ya; y]; %#ok<AGROW>
        if ~isempty(y); xm(i) = i + ox(t) + 0.04; ym(i) = mean(y); end
        if numel(y) >= 2; ys(i) = std(y); end
    end
    if isempty(ya); continue; end
    hh(end + 1) = plot(ax, xa, ya, 'o', 'Color', tc(t, :), 'MarkerSize', 4); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
    q = isfinite(ym);
    errorbar(ax, xm(q), ym(q), ys(q), 's', 'Color', tc(t, :), 'MarkerFaceColor', tc(t, :), 'MarkerSize', 5, ...
             'LineWidth', 1.2, 'LineStyle', 'none');
end
m0 = local_med(local_col(U, 'R0u'));
if isfinite(m0); yline(ax, m0, ':', 'median R0u', 'Color', [0.45 0.45 0.45]); end
yline(ax, rf, ':', 'R_{ref}', 'Color', [0.8 0.2 0.2], 'LabelHorizontalAlignment', 'left');
if isempty(hh)
    text(ax, 0.5, 0.5, 'no write cycles', 'Units', 'normalized', 'HorizontalAlignment', 'center');
else
    legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none');
end
set(ax, 'XTick', 1:nV, 'XTickLabel', cellstr(compose('%.2f', Vl)));
xlim(ax, [0.5, nV + 0.5]);
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 'R_{fin} (\Omega)');
title(ax, sprintf('(a) R_{fin} after %g s per V_t by tag (mean \\pm SD)', c.rhold1_s));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    k = ti == t & isfinite(sU) & isfinite(Vt);
    if ~any(k); continue; end
    hh(end + 1) = plot(ax, Vt(k) + dv(t), sU(k), 'o', 'Color', tc(t, :), 'MarkerSize', 4); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
    F = As{t}.fit;
    if isfinite(F.a0); plot(ax, vv, 1 ./ (1 + exp(-(vv - F.a0) / F.w0)), '-', 'Color', tc(t, :), 'LineWidth', 1); end
end
if isfinite(fit.a0)
    hh(end + 1) = plot(ax, vv, 1 ./ (1 + exp(-(vv - fit.a0) / fit.w0)), 'k--', 'LineWidth', 1.5);
    hn{end + 1} = 'pooled fit';
end
yline(ax, thr, ':');
yl = ylim(ax);
ylim(ax, [min(yl(1), -0.2), max(yl(2), 1.2)]);
xlim(ax, [min(vv), max(vv)]);
if isempty(hh)
    text(ax, 0.5, 0.5, 'no s values (window R0u - R_{ref} too small)', 'Units', 'normalized', ...
         'HorizontalAlignment', 'center');
else
    legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none');
end
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, 's = (R0u - r1) / (R0u - R_{ref})');
title(ax, '(b) s per write; no-state fits (tag solid, pooled dashed)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    L1 = As{t}.LV;
    q = L1.n_sw > 0;
    if ~any(q); continue; end
    hh(end + 1) = plot(ax, L1.V(q) + dv(t), L1.p_sw(q), 'o-', 'Color', tc(t, :), 'MarkerSize', 5); %#ok<AGROW>
    hn{end + 1} = As{t}.tag; %#ok<AGROW>
end
q = LV.n_sw > 0;
if any(q)
    hh(end + 1) = errorbar(ax, LV.V(q), LV.p_sw(q), LV.p_sw(q) - LV.p_lo(q), LV.p_hi(q) - LV.p_sw(q), 'ks', ...
                           'MarkerFaceColor', 'k', 'MarkerSize', 6, 'LineStyle', 'none');
    hn{end + 1} = 'pooled (95% CI)';
end
if isfinite(pb.V50)
    hh(end + 1) = plot(ax, vv, 1 ./ (1 + exp(-(vv - pb.V50) / pb.wp)), 'k-', 'LineWidth', 1.2);
    hn{end + 1} = 'pooled ML fit';
end
ylim(ax, [-0.05 1.05]);
xlim(ax, [min(vv), max(vv)]);
if isempty(hh)
    text(ax, 0.5, 0.5, 'no p-bit samples', 'Units', 'normalized', 'HorizontalAlignment', 'center');
else
    legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none');
end
xlabel(ax, 'test bias V_t (V)');
ylabel(ax, sprintf('P(s > %g)', thr));
title(ax, sprintf('(c) P(s > %g) by tag and pooled', thr));
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
hh = gobjects(0);
hn = {};
for t = 1:nT
    Ct = As{t}.cdf;
    if Ct.n == 0; continue; end
    hh(end + 1) = plot(ax, Ct.V + dv(t), Ct.P, 'o-', 'Color', tc(t, :), 'MarkerSize', 5); %#ok<AGROW>
    hn{end + 1} = sprintf('%s (n %d)', As{t}.tag, Ct.n); %#ok<AGROW>
end
if C.n > 0
    hh(end + 1) = plot(ax, C.V, C.P, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    hn{end + 1} = sprintf('pooled (n %d)', C.n);
end
if isfinite(C.fit.V50)
    xv = linspace(min(C.V) - 0.05, max(C.V) + 0.05, 200);
    hh(end + 1) = plot(ax, xv, 1 ./ (1 + exp(-(xv - C.fit.V50) / C.fit.w)), 'k-', 'LineWidth', 1.2);
    hn{end + 1} = 'pooled interval-censored fit';
end
yline(ax, 0.5, ':');
ylim(ax, [-0.05 1.05]);
if ~isempty(C.V); xlim(ax, [min(C.V) - 0.05, max(C.V) + 0.05]); end
if isempty(hh)
    text(ax, 0.5, 0.5, 'no RESET ladder steps (every R-verify in band)', 'Units', 'normalized', ...
         'HorizontalAlignment', 'center');
else
    legend(ax, hh, hn, 'Location', 'best', 'Interpreter', 'none');
end
xlabel(ax, '|ladder bias| (V)');
ylabel(ax, 'P(|V_R| \leq |V|)');
title(ax, '(d) RESET CDF over the negative ladder');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
