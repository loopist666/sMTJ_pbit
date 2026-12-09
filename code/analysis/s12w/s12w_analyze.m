function A = s12w_analyze(Ms, oDir)
%S12W_ANALYZE  Stage 12 (multi-level write-verify) analysis of one run tag.
%
%   A = S12W_ANALYZE(Ms, oDir) reads measurement_data.csv of every sub run in
%   Ms (cell of the runner metadata M, in run order: run_dir, roles, wr, x1,
%   x2, bseq, todo, cfg, ph_out, tag, R_cal) and returns A with fields tag,
%   R_cal, lines, summary, png, W (one row per write), St (one row per ladder
%   step), Bs (one row per band), traces (ladder [V R] per write), ret (read
%   hold [t R] per write) and fin (long read hold [t R], may be empty).
%   Per write: R_std, R_rst, R0 (read before the ladder), the ladder steps
%   (bias, read after each), the prepare outcome (ready / overshoot /
%   not_ready / not_run), R_v (the last read of the ladder, R0 without
%   steps), R_fin (read after the read hold) and the drift inside the read
%   hold. Lines: RUN, BAND, LEVEL, SEP, LADDER, CMP11, TREND, RET, LABEL.
%   With oDir: s12w_writes.csv, s12w_steps.csv, s12w_bands.csv,
%   s12w_summary.txt and <tag>_stage12w.png. MATLAB only.
if nargin < 2; oDir = ''; end
if isstruct(Ms); Ms = {Ms}; end
M1 = Ms{1};
c = M1.cfg;
B = double(c.bands);
Vc = double(c.Vc(:)).';
W = table();
St = table();
traces = {};
ret = {};
fin = zeros(0, 2);
for j = 1:numel(Ms)
    M = Ms{j};
    T = readtable(fullfile(M.run_dir, 'measurement_data.csv'), 'VariableNamingRule', 'preserve', ...
                  'TextType', 'string');
    [H, tr] = local_holds(T);
    H = local_map(H, M);
    [Wj, Sj, trj, rtj, fj] = local_writes(H, tr, M, B, j);
    W = [W; Wj]; %#ok<AGROW>
    St = [St; Sj]; %#ok<AGROW>
    traces = [traces, trj]; %#ok<AGROW>
    ret = [ret, rtj]; %#ok<AGROW>
    if ~isempty(fj); fin = fj; end
end
rc = NaN;
if isfield(M1, 'R_cal') && ~isempty(M1.R_cal); rc = double(M1.R_cal); end
Bs = local_bands(W, B, Vc);
A = struct('tag', char(M1.tag), 'R_cal', rc, 'lines', {{}}, 'summary', {{}}, 'png', '', 'W', W, 'St', St, ...
           'Bs', Bs, 'traces', {traces}, 'ret', {ret}, 'fin', fin, 'bands', B, 'Vc', Vc);
[A.lines, A.summary, A.label] = local_lines(A, numel(Ms));
if isempty(oDir); return; end
if ~exist(oDir, 'dir'); mkdir(oDir); end
writetable(W, fullfile(oDir, 's12w_writes.csv'));
writetable(St, fullfile(oDir, 's12w_steps.csv'));
writetable(Bs, fullfile(oDir, 's12w_bands.csv'));
try
    A.png = local_plot(A, fullfile(oDir, sprintf('%s_stage12w.png', A.tag)));
catch ex
    A.lines{end + 1} = ['png failed: ' ex.message];
    A.png = '';
end
fid = fopen(fullfile(oDir, 's12w_summary.txt'), 'w');
fprintf(fid, '%s\n', A.lines{:});
fclose(fid);
end

% ------------------------------------------------------------------------
function [H, tr] = local_holds(T)
% One row per hold_index > 0 with bias samples (as s11_analyze); tr{k} =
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
    cc = T.compliance_hit(s) > 0;
    H.n_hits(k) = nnz(cc);
    H.Imax_mA(k) = 1e3 * max(abs(T.measured_current_A(s)));
    th = T.t_hold_s(s);
    r = R(s);
    u = isfinite(r) & r > 0 & ~cc & isfinite(th);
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
end

function H = local_map(H, M)
% Role / write / x1 of the plan phase of every hold.
n = height(H);
H.role = strings(n, 1);
H.wr = NaN(n, 1);
H.x1 = NaN(n, 1);
ro = cellstr(M.roles);
wr = local_num(M.wr);
v1 = local_num(M.x1);
nP = min([numel(ro), numel(wr), numel(v1)]);
for k = 1:n
    p = H.phase_index(k);
    if isfinite(p) && p >= 1 && p <= nP
        H.role(k) = string(ro{p});
        H.wr(k) = wr(p);
        H.x1(k) = v1(p);
    end
end
end

function v = local_num(x)
% Numeric row from a numeric array or a cell (jsondecode may give either).
if iscell(x)
    v = NaN(1, numel(x));
    for i = 1:numel(x)
        if isnumeric(x{i}) && isscalar(x{i}); v(i) = double(x{i}); end
    end
else
    v = double(x(:)).';
end
end

function oc = local_outcome(M, p)
% Outcome of plan phase p in the sub run (empty: the phase did not run).
oc = 'not_run';
if ~isfield(M, 'ph_out') || isempty(M.ph_out); return; end
po = M.ph_out;
for i = 1:numel(po)
    if double(po(i).index) == p
        oc = char(po(i).outcome);
        return;
    end
end
end

function [W, St, trs, rts, fin] = local_writes(H, tr, M, B, j)
% One row per write of the sub run that started, one row per ladder step;
% trs / rts: ladder and read hold traces; fin: the long read hold trace.
ro = cellstr(M.roles);
wrP = local_num(M.wr);
todo = local_num(M.todo);
bseq = local_num(M.bseq);
wblk = local_num(M.wblk);
nW = numel(todo);
z = NaN(nW, 1);
cols = {'w', 'band', 'blk', 'R_std', 'R_rst', 'R0', 'n_steps', 'V_first', 'V_last', 'R_v', 'R_fin', 'ret0', ...
        'ret1', 'in_v', 'in_fin', 'max_drop', 'onset_V', 'Imax_mA', 'n_hits'};
X = struct();
for i = 1:numel(cols); X.(cols{i}) = z; end
oc = strings(nW, 1);
used = false(nW, 1);
St = table();
trs = {};
rts = {};
fin = zeros(0, 2);
for i = 1:nW
    w = todo(i);
    b = bseq(w);
    hw = H.wr == w;
    if ~any(hw); continue; end
    used(i) = true;
    X.w(i) = w;
    X.band(i) = b;
    X.blk(i) = wblk(w);
    X.R_std(i) = local_last(H, hw & H.role == "std");
    X.R_rst(i) = local_last(H, hw & H.role == "rst");
    X.R0(i) = local_last(H, hw & H.role == "rhold0");
    kp = find(hw & H.role == "prep");
    [~, o] = sort(H.t0(kp));
    kp = kp(o);
    V = H.bias_V(kp);
    Rp = H.R_post(kp);
    p = find(strcmp(ro, 'prep') & wrP == w, 1);
    oc(i) = string(local_outcome(M, p));
    X.n_steps(i) = numel(kp);
    if ~isempty(kp)
        X.V_first(i) = V(1);
        X.V_last(i) = V(end);
        X.R_v(i) = Rp(end);
        dR = diff([X.R0(i); Rp]);
        X.max_drop(i) = -min(dR);
        k1 = find(Rp <= X.R0(i) - 1, 1);
        if ~isempty(k1); X.onset_V(i) = V(k1); end
        Rprev = [X.R0(i); Rp(1:end - 1)];
        n = numel(kp);
        St = [St; table(repmat(string(M.tag), n, 1), j * ones(n, 1), w * ones(n, 1), b * ones(n, 1), (1:n).', ...
                        V, Rprev, Rp, H.Rb1(kp), H.n_hits(kp), 'VariableNames', ...
                        {'tag', 'sub', 'w', 'band', 'k', 'V', 'R_prev', 'R_post', 'R_bias_end', 'n_hits'})]; %#ok<AGROW>
    elseif strcmp(oc(i), 'ready')
        X.R_v(i) = X.R0(i);
    end
    X.in_v(i) = X.R_v(i) >= B(b, 1) && X.R_v(i) <= B(b, 2);
    k1 = find(hw & H.role == "rhold1", 1, 'last');
    if ~isempty(k1)
        X.R_fin(i) = H.R_post(k1);
        t = tr{k1};
        if ~isempty(t)
            m = min(3, size(t, 1));
            X.ret0(i) = median(t(1:m, 2));
            X.ret1(i) = median(t(end - m + 1:end, 2));
            rts{end + 1} = struct('w', w, 'b', b, 'tR', t); %#ok<AGROW>
        end
    end
    X.in_fin(i) = X.R_fin(i) >= B(b, 1) && X.R_fin(i) <= B(b, 2);
    X.Imax_mA(i) = max([H.Imax_mA(hw); -Inf]);
    X.n_hits(i) = sum(H.n_hits(hw));
    trs{end + 1} = struct('w', w, 'b', b, 'R0', X.R0(i), 'VR', [V, Rp], 'oc', char(oc(i))); %#ok<AGROW>
end
kf = find(H.role == "final", 1, 'last');
if ~isempty(kf); fin = tr{kf}; end
W = struct2table(X);
W.outcome = oc;
W.tag = repmat(string(M.tag), nW, 1);
W.sub = j * ones(nW, 1);
W = W(used, :);
end

function r = local_last(H, sel)
% R_post of the last selected hold (NaN when none).
k = find(sel, 1, 'last');
r = NaN;
if ~isempty(k); r = H.R_post(k); end
end

function Bs = local_bands(W, B, Vc)
% One row per band (ready writes for the level statistics).
nB = size(B, 1);
z = NaN(nB, 1);
cols = {'band', 'lo', 'hi', 'Vc', 'n', 'n_ready', 'n_over', 'n_notready', 'p_ready', 'ci_lo', 'ci_hi', ...
        'steps_med', 'steps_min', 'steps_max', 'Vlast_med', 'Vlast_q25', 'Vlast_q75', 'dV_med', 'Rv_mean', ...
        'Rv_sd', 'Rfin_mean', 'Rfin_sd', 'Rfin_min', 'Rfin_max', 'drift_med', 'ret_med', 'n_in_fin'};
X = struct();
for i = 1:numel(cols); X.(cols{i}) = z; end
for b = 1:nB
    X.band(b) = b;
    X.lo(b) = B(b, 1);
    X.hi(b) = B(b, 2);
    X.Vc(b) = Vc(b);
    s = W.band == b & W.outcome ~= "not_run";
    r = s & W.outcome == "ready";
    X.n(b) = nnz(s);
    X.n_ready(b) = nnz(r);
    X.n_over(b) = nnz(s & W.outcome == "overshoot");
    X.n_notready(b) = nnz(s & W.outcome == "not_ready");
    if X.n(b) > 0
        X.p_ready(b) = X.n_ready(b) / X.n(b);
        [X.ci_lo(b), X.ci_hi(b)] = local_wilson(X.n_ready(b), X.n(b));
    end
    st = W.n_steps(s);
    if ~isempty(st)
        X.steps_med(b) = median(st);
        X.steps_min(b) = min(st);
        X.steps_max(b) = max(st);
    end
    v = W.V_last(r & isfinite(W.V_last));
    if ~isempty(v)
        X.Vlast_med(b) = median(v);
        X.Vlast_q25(b) = local_q(v, 0.25);
        X.Vlast_q75(b) = local_q(v, 0.75);
        X.dV_med(b) = median(v) - Vc(b);
    end
    x = W.R_v(r & isfinite(W.R_v));
    if ~isempty(x); X.Rv_mean(b) = mean(x); X.Rv_sd(b) = local_sd(x); end
    x = W.R_fin(r & isfinite(W.R_fin));
    if ~isempty(x)
        X.Rfin_mean(b) = mean(x);
        X.Rfin_sd(b) = local_sd(x);
        X.Rfin_min(b) = min(x);
        X.Rfin_max(b) = max(x);
    end
    d = W.R_fin(r) - W.R_v(r);
    d = d(isfinite(d));
    if ~isempty(d); X.drift_med(b) = median(d); end
    d = W.ret1(r) - W.ret0(r);
    d = d(isfinite(d));
    if ~isempty(d); X.ret_med(b) = median(d); end
    X.n_in_fin(b) = nnz(r & W.in_fin == 1);
end
Bs = struct2table(X);
end

function [L, S, lab] = local_lines(A, nSub)
% Text lines (A12W) and the summary.
W = A.W;
Bs = A.Bs;
St = A.St;
B = A.bands;
nB = size(B, 1);
L = {};
st = W.outcome ~= "not_run";
L{end + 1} = sprintf(['RUN %s: %d sub runs, %d writes started (%d ran the ladder): ready %d, overshoot %d, ' ...
                      'not_ready %d, not_run %d | R_cal %.4g Ohm | R_std median %s [%s..%s], R0 median %s [%s..%s] ' ...
                      'Ohm | Imax %.1f mA, compliance hits %d'], A.tag, nSub, height(W), nnz(st), ...
                     nnz(W.outcome == "ready"), nnz(W.outcome == "overshoot"), nnz(W.outcome == "not_ready"), ...
                     nnz(~st), A.R_cal, local_g(local_med(W.R_std), 4), local_g(local_min(W.R_std), 4), ...
                     local_g(local_max(W.R_std), 4), local_g(local_med(W.R0), 4), local_g(local_min(W.R0), 4), ...
                     local_g(local_max(W.R0), 4), local_max(W.Imax_mA), sum(W.n_hits, 'omitnan'));
for b = 1:nB
    L{end + 1} = sprintf(['BAND %d [%.2f, %.2f] Ohm: ready %d/%d (%.0f%%, CI %.0f..%.0f%%), overshoot %d, not_ready %d; ' ...
                          'steps median %s [%s..%s]; V_last median %s [%s..%s] V (Vc %.3f, dV %s); R_v %s +- %s; ' ...
                          'R_fin %s +- %s [%s..%s] Ohm; in band after the read hold %d/%d; R_fin - R_v median %s Ohm'], ...
                         b, B(b, 1), B(b, 2), Bs.n_ready(b), Bs.n(b), 100 * Bs.p_ready(b), 100 * Bs.ci_lo(b), ...
                         100 * Bs.ci_hi(b), Bs.n_over(b), Bs.n_notready(b), local_g(Bs.steps_med(b), 3), ...
                         local_g(Bs.steps_min(b), 3), local_g(Bs.steps_max(b), 3), local_g(Bs.Vlast_med(b), 4), ...
                         local_g(Bs.Vlast_q25(b), 4), local_g(Bs.Vlast_q75(b), 4), Bs.Vc(b), local_g(Bs.dV_med(b), 3), ...
                         local_g(Bs.Rv_mean(b), 4), local_g(Bs.Rv_sd(b), 2), local_g(Bs.Rfin_mean(b), 4), ...
                         local_g(Bs.Rfin_sd(b), 2), local_g(Bs.Rfin_min(b), 4), local_g(Bs.Rfin_max(b), 4), ...
                         Bs.n_in_fin(b), Bs.n_ready(b), local_g(Bs.drift_med(b), 2)); %#ok<AGROW>
end
L{end + 1} = sprintf(['LEVEL ends: R_std %s +- %s Ohm (n %d), R0 %s +- %s Ohm (n %d); written levels (R_fin of ready ' ...
                      'writes) %s Ohm'], local_g(local_mean(W.R_std), 4), local_g(local_sd(W.R_std), 2), ...
                     nnz(isfinite(W.R_std)), local_g(local_mean(W.R0), 4), local_g(local_sd(W.R0), 2), ...
                     nnz(isfinite(W.R0)), mat2str(round(Bs.Rfin_mean.', 2)));
dp = NaN(1, max(nB - 1, 0));
for b = 1:nB - 1
    [dp(b), txt] = local_sep(Bs, b, b + 1);
    L{end + 1} = sprintf('SEP bands %d/%d: %s', b, b + 1, txt); %#ok<AGROW>
end
L{end + 1} = local_ladder_line(St, B);
dv = Bs.dV_med;
L{end + 1} = sprintf(['CMP11 V_last - Vc per band (ready writes, median): %s V (negative: the ladder lands below the ' ...
                      'single-pulse bias of stage 11)'], mat2str(round(dv.', 3)));
r = W.outcome == "ready" & isfinite(W.V_last);
res = NaN(height(W), 1);
for b = 1:nB
    s = r & W.band == b;
    if any(s); res(s) = W.V_last(s) - median(W.V_last(s)); end
end
[b1, p1] = local_trend(res, W.w);
[b2, p2] = local_trend(W.R0, W.w);
[b3, p3] = local_trend(W.R_std, W.w);
L{end + 1} = sprintf(['TREND vs write index: V_last (minus band median) %s mV/write (p %s); R0 %s Ohm/write (p %s); ' ...
                      'R_std %s Ohm/write (p %s)'], local_g(1e3 * b1, 3), local_g(p1, 2), local_g(b2, 3), ...
                     local_g(p2, 2), local_g(b3, 3), local_g(p3, 2));
r = W.outcome == "ready";
d = W.ret1(r) - W.ret0(r);
d2 = W.R_fin(r) - W.R_v(r);
ftxt = 'no long read hold';
if size(A.fin, 1) >= 6
    f = A.fin;
    ftxt = sprintf('long read hold %.0f s: R %.4g -> %.4g Ohm (%+.2f%%)', f(end, 1), median(f(1:3, 2)), ...
                   median(f(end - 2:end, 2)), 100 * (median(f(end - 2:end, 2)) / median(f(1:3, 2)) - 1));
end
L{end + 1} = sprintf(['RET read hold after the write (ready writes): R end - start median %s [%s..%s] Ohm; R_fin - ' ...
                      'R_v median %s [%s..%s] Ohm; %s'], local_g(local_med(d), 2), local_g(local_q(d, 0.25), 2), ...
                     local_g(local_q(d, 0.75), 2), local_g(local_med(d2), 2), local_g(local_q(d2, 0.25), 2), ...
                     local_g(local_q(d2, 0.75), 2), ftxt);
good = find(Bs.p_ready >= 0.6 & Bs.n >= 3).';
sepOK = true;
for k = 1:numel(good) - 1
    if good(k + 1) == good(k) + 1 && ~(dp(good(k)) >= 2); sepOK = false; end
end
if numel(good) >= 3 && sepOK
    lab = 'multi-level writable';
elseif numel(good) >= 2
    lab = 'partly writable';
else
    lab = 'not writable';
end
hw = median(B(:, 2) - B(:, 1)) / 2;
if any(r) && median(abs(d2(isfinite(d2)))) > hw
    lab = [lab ' + drifts out of the band in the read hold'];
end
L{end + 1} = sprintf(['LABEL %s (loose: >= 3 bands ready >= 60%% with n >= 3 and neighbouring levels d'' >= 2; ' ...
                      'drift flag when median |R_fin - R_v| > half a band); bands ready >= 60%%: %s'], lab, mat2str(good));
S = {L{1}, L{end}};
for b = 1:nB
    S{end + 1} = sprintf('band %d: ready %d/%d, R_fin %s +- %s Ohm', b, Bs.n_ready(b), Bs.n(b), ...
                         local_g(Bs.Rfin_mean(b), 4), local_g(Bs.Rfin_sd(b), 2)); %#ok<AGROW>
end
end

function [dp, txt] = local_sep(Bs, a, b)
% Separation of the written levels of bands a and b (R_fin of ready writes).
m1 = Bs.Rfin_mean(a); m2 = Bs.Rfin_mean(b);
s1 = Bs.Rfin_sd(a); s2 = Bs.Rfin_sd(b);
dp = abs(m1 - m2) / sqrt((s1 ^ 2 + s2 ^ 2) / 2);
ov = Bs.Rfin_min(a) <= Bs.Rfin_max(b) && Bs.Rfin_min(b) <= Bs.Rfin_max(a);
if ~isfinite(dp)
    cls = 'n/a';
elseif dp >= 3 && ~ov
    cls = 'distinct';
elseif dp >= 2
    cls = 'separable';
else
    cls = 'overlap';
end
txt = sprintf('levels %s / %s Ohm, d'' %s, ranges overlap %d -> %s', local_g(m1, 4), local_g(m2, 4), ...
              local_g(dp, 3), ov, cls);
end

function s = local_ladder_line(St, B)
% Response of the ladder steps: change of the read per step.
if isempty(St) || height(St) == 0
    s = 'LADDER no ladder steps';
    return;
end
dR = St.R_post - St.R_prev;
bw = B(St.band, 2) - B(St.band, 1);
nB = size(B, 1);
pb = NaN(1, nB);
ob = NaN(1, nB);
for b = 1:nB
    k = St.band == b & isfinite(dR);
    if any(k); pb(b) = median(dR(k)); end
    k = St.band == b & St.k == 1 & isfinite(dR);
    if any(k); ob(b) = median(dR(k)); end
end
s = sprintf(['LADDER %d steps: dR per step median %s Ohm (per band %s), first step per band %s; steps with dR > ' ...
             '-0.2 Ohm %.0f%%; largest drop %s Ohm; drops larger than the band width %d; rises > +0.5 Ohm %d; ' ...
             'compliance hits %d'], height(St), local_g(local_med(dR), 2), mat2str(round(pb, 2)), ...
            mat2str(round(ob, 2)), 100 * mean(dR(isfinite(dR)) > -0.2), local_g(-local_min(dR), 3), ...
            nnz(dR < -bw), nnz(dR > 0.5), sum(St.n_hits, 'omitnan'));
end

function [lo, hi] = local_wilson(k, n)
% Wilson 95 % interval of k / n.
lo = NaN; hi = NaN;
if n <= 0; return; end
z = 1.96;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function q = local_q(x, p)
% Quantile by linear interpolation (NaN for no finite data).
x = sort(x(isfinite(x)));
q = NaN;
n = numel(x);
if n == 0; return; end
if n == 1; q = x; return; end
h = 1 + (n - 1) * p;
q = x(floor(h)) + (h - floor(h)) * (x(min(n, floor(h) + 1)) - x(floor(h)));
end

function m = local_med(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = median(x); end
end

function m = local_mean(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = mean(x); end
end

function s = local_sd(x)
x = x(isfinite(x));
s = NaN;
if numel(x) >= 2; s = std(x); end
end

function m = local_min(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = min(x); end
end

function m = local_max(x)
x = x(isfinite(x));
m = NaN;
if ~isempty(x); m = max(x); end
end

function s = local_g(v, d)
if ~isfinite(v); s = 'NaN'; return; end
s = char(sprintf(sprintf('%%.%dg', d), v));
end

function [b, p] = local_trend(y, x)
% Least-squares slope of y on x and a two-sided permutation p (2000, fixed seed).
y = y(:); x = x(:);
k = isfinite(y) & isfinite(x);
y = y(k); x = x(k);
b = NaN; p = NaN;
if numel(y) < 4 || var(x) == 0; return; end
xc = x - mean(x);
b = sum(xc .* (y - mean(y))) / sum(xc .^ 2);
rs = RandStream('mt19937ar', 'Seed', 12);
nP = 2000;
c = 0;
for i = 1:nP
    yp = y(randperm(rs, numel(y)));
    bp = sum(xc .* (yp - mean(yp))) / sum(xc .^ 2);
    if abs(bp) >= abs(b) - 1e-12; c = c + 1; end
end
p = (c + 1) / (nP + 1);
end

function png = local_plot(A, png)
% 2 x 2 figure: ladders, reads per write, level histograms, V_last per write.
W = A.W;
B = A.bands;
nB = size(B, 1);
col = lines(max(nB, 1));
fig = figure('Visible', 'off', 'Position', [40 40 1500 900], 'Color', 'w');
cl = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('R4C5 stage 12 multi-level write-verify, run %s: %s', A.tag, A.label), 'Interpreter', 'none');
ax = nexttile(tl);
hold(ax, 'on');
x0 = 0.5; x1 = 1.3;
if ~isempty(A.St) && height(A.St) > 0
    x0 = min(A.St.V) - 0.02; x1 = max(A.St.V) + 0.02;
end
for b = 1:nB
    patch(ax, [x0 x1 x1 x0], [B(b, 1) B(b, 1) B(b, 2) B(b, 2)], col(b, :), 'FaceAlpha', 0.12, 'EdgeColor', 'none');
end
for i = 1:numel(A.traces)
    t = A.traces{i};
    if isempty(t.VR); continue; end
    plot(ax, t.VR(:, 1), t.VR(:, 2), '.-', 'Color', col(t.b, :), 'MarkerSize', 10);
    if strcmp(t.oc, 'overshoot'); plot(ax, t.VR(end, 1), t.VR(end, 2), 'kx', 'MarkerSize', 8); end
end
xlim(ax, [x0 x1]);
xlabel(ax, 'ladder bias (V)');
ylabel(ax, 'read after the step (\Omega)');
title(ax, '(a) ladders (x: overshoot), bands shaded');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
xm = max([W.w; 1]) + 1;
for b = 1:nB
    patch(ax, [0 xm xm 0], [B(b, 1) B(b, 1) B(b, 2) B(b, 2)], col(b, :), 'FaceAlpha', 0.12, 'EdgeColor', 'none');
end
plot(ax, W.w, W.R0, 'x', 'Color', [0.5 0.5 0.5]);
plot(ax, W.w, W.R_std, '+', 'Color', [0.3 0.3 0.3]);
for b = 1:nB
    k = W.band == b;
    plot(ax, W.w(k), W.R_v(k), 'o', 'Color', col(b, :), 'MarkerFaceColor', col(b, :), 'MarkerSize', 5);
    plot(ax, W.w(k), W.R_fin(k), 's', 'Color', col(b, :), 'MarkerSize', 7);
end
xlim(ax, [0 xm]);
xlabel(ax, 'write index');
ylabel(ax, 'read (\Omega)');
title(ax, '(b) R_v (dot), R_{fin} after the read hold (square), R0 (x), R_{std} (+)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
r = W.outcome == "ready";
if any(isfinite(W.R_std)); histogram(ax, W.R_std, 'BinWidth', 0.5, 'FaceColor', [0.35 0.35 0.35], 'FaceAlpha', 0.5); end
if any(isfinite(W.R0)); histogram(ax, W.R0, 'BinWidth', 0.5, 'FaceColor', [0.7 0.7 0.7], 'FaceAlpha', 0.5); end
for b = 1:nB
    x = W.R_fin(r & W.band == b);
    x = x(isfinite(x));
    if ~isempty(x); histogram(ax, x, 'BinWidth', 0.25, 'FaceColor', col(b, :), 'FaceAlpha', 0.7); end
end
xlabel(ax, 'R (\Omega)');
ylabel(ax, 'count');
title(ax, '(c) levels: R_{fin} of ready writes per band; R_{std} (dark), R0 (light)');
grid(ax, 'on');
ax = nexttile(tl);
hold(ax, 'on');
for b = 1:nB
    yline(ax, A.Vc(b), '--', 'Color', col(b, :));
    k = W.band == b & W.outcome == "ready";
    plot(ax, W.w(k), W.V_last(k), 'o', 'Color', col(b, :), 'MarkerFaceColor', col(b, :));
    k = W.band == b & W.outcome == "overshoot";
    plot(ax, W.w(k), W.V_last(k), 'x', 'Color', col(b, :), 'MarkerSize', 9, 'LineWidth', 1.5);
    k = W.band == b & W.outcome == "not_ready";
    plot(ax, W.w(k), W.V_last(k), 'o', 'Color', col(b, :));
end
xlim(ax, [0 xm]);
xlabel(ax, 'write index');
ylabel(ax, 'V_{last} (V)');
title(ax, '(d) last ladder bias: ready (dot), overshoot (x), not ready (open); Vc dashed');
grid(ax, 'on');
exportgraphics(fig, png, 'Resolution', 110);
clear cl;
end
