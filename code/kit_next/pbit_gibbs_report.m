function G = pbit_gibbs_report(runDir, outDir, opt)
%PBIT_GIBBS_REPORT  Time-multiplexed Ising network (gibbs phases) of one RUN_PBIT_TEST run.
%
%   G = PBIT_GIBBS_REPORT(runDir)               analysis only (no files)
%   G = PBIT_GIBBS_REPORT(runDir, outDir)       also writes gibbs_summary.txt,
%                                               gibbs_states.csv, gibbs_pv.csv
%                                               and gibbs_report.png
%   G = PBIT_GIBBS_REPORT(runDir, outDir, opt)
%
%   runDir is a RUN_PBIT_TEST run directory with pbit_gibbs.csv (one row per
%   spin update) and pbit_gibbs_block_<k>_<name>.json (the problem of the
%   gibbs phase k). Per block, the states after the updates of the sweeps
%   after the first burn_sweeps give the measured law P_emp over the 2^n
%   codes (code = sum((m + 1) / 2 .* 2.^(0:n-1)), spin 1 the lowest bit;
%   state text u = +1, d = -1, spin 1 first). It is compared with three
%   models of the same chain:
%     P_B    Boltzmann (SMTJ_ISING_EXACT): ideal p-bits, P(m_i = +1) =
%            1 / (1 + exp(-2 beta I_i)), I_i = h_i + sum_j J_ij m_j.
%     P_cal  the calibrated cell: P(m_i = +1) = 1 / (1 + exp(-(|V| - V50_V)
%            / w_V)) at the |V| the run applies (clipped to [v_lo, v_hi],
%            rounded to 1 mV): what the pv fit predicts.
%     P_eff  the measured cell: P(m_i = +1) = (k + 0.5) / (n + 1) of the
%            block's valid updates at that |V| (P_cal where the block has
%            none), the invalid updates (spin kept) at their measured
%            fraction. Independent updates with these conditionals give
%            P_eff; P_emp far from P_eff points to memory between updates.
%   Sequential order: the model law is the mean over the update positions of
%   the laws of the periodic chain at stationarity; random order: the law of
%   the random-scan kernel (an approximation).
%   tvd = 0.5 sum |P_emp - P_model|; base95 = the 95th percentile of the tvd
%   of n_boot chains simulated from the model with the run's spin sequence,
%   start state and burn-in (the baseline of a run this short); p_boot = the
%   fraction of them at or above the measured tvd. label: 'match' tvd <=
%   base95, 'near' tvd <= max(2 base95, 0.10), else 'off'.
%   Moments: <m_i> and <m_i m_j> (i < j) of the same states with batch-means
%   standard errors (10 batches, fewer for short blocks), with the values of
%   P_B and P_cal.
%   Pairs: every two blocks of the same size: a G-test of the states at the
%   ends of the sweeps after the burn-in, df = codes seen - 1, p by GAMMAINC
%   (no toolbox); label 'clear' p < 0.01, 'hint' p < 0.05, else 'none' (the
%   thinned states are still correlated: the p-values are optimistic). Also
%   d<m_i m_j> with z from the batch-means errors.
%   P vs V: per block and for all blocks, per |V|: n (valid updates), k (up),
%   P = k / n with its 95 % Wilson interval, and P_cal.
%
%   opt (defaults): burn_sweeps 1, n_boot 200, seed 1, title ''.
%
%   G fields: run_dir, blocks (struct array), pairs (struct array), pv
%   (table), lines (summary lines), files.
%
%   See also RUN_PBIT_TEST, PBIT_R4C5_PLANS, SMTJ_ISING_EXACT, PBIT_WRITE_REPORT.

if nargin < 2; outDir = ''; end
if nargin < 3; opt = struct(); end
o = local_opt(opt);
f = fullfile(runDir, 'pbit_gibbs.csv');
assert(isfile(f), 'pbit_gibbs_report:NoData', 'No pbit_gibbs.csv in %s.', runDir);
io = detectImportOptions(f, 'VariableNamingRule', 'preserve');
io = setvartype(io, intersect({'block', 'state'}, io.VariableNames), 'string');
T = readtable(f, io);
S = local_specs(runDir);
G = struct('run_dir', runDir, 'blocks', struct([]), 'pairs', struct([]), 'pv', table(), ...
           'lines', {{}}, 'files', {{}});
rs = RandStream('mt19937ar', 'Seed', o.seed);
L = {};
Bc = {};
ks = unique(T.phase_index, 'stable');
for k = ks(:).'
    R = sortrows(T(T.phase_index == k, :), 'update_index');
    s = S([S.phase_index] == k);
    if isempty(s)
        L{end + 1} = sprintf('GIBBS phase %d: no block JSON, skipped', k); %#ok<AGROW>
        continue;
    end
    Bc{end + 1} = local_block(R, s(1), o, rs); %#ok<AGROW>
end
if ~isempty(Bc); G.blocks = [Bc{:}]; end
G.pairs = local_pairs(G.blocks);
G.pv = local_pv_all(G.blocks);
G.lines = [local_lines(G, o), L];
if ~isempty(outDir)
    if ~exist(outDir, 'dir'); mkdir(outDir); end
    G.files = {fullfile(outDir, 'gibbs_summary.txt'), fullfile(outDir, 'gibbs_states.csv'), ...
               fullfile(outDir, 'gibbs_pv.csv')};
    fid = fopen(G.files{1}, 'w');
    fprintf(fid, '%s\n', G.lines{:});
    fclose(fid);
    writetable(local_states_table(G.blocks), G.files{2});
    writetable(G.pv, G.files{3});
    if ~isempty(G.blocks)
        try
            G.files{end + 1} = local_plot(G, o, fullfile(outDir, 'gibbs_report.png'));
        catch ex
            G.lines{end + 1} = ['plot failed: ' ex.message];
        end
    end
end
end

% ------------------------------------------------------------------------
function o = local_opt(opt)
o = struct('burn_sweeps', 1, 'n_boot', 200, 'seed', 1, 'title', '');
f = fieldnames(opt);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'pbit_gibbs_report:UnknownOption', 'Unknown option "%s".', f{k});
    o.(f{k}) = opt.(f{k});
end
assert(isnumeric(o.burn_sweeps) && isscalar(o.burn_sweeps) && o.burn_sweeps >= 0 && ...
       o.burn_sweeps == round(o.burn_sweeps), 'pbit_gibbs_report:BadBurn', ...
       'burn_sweeps must be an integer >= 0.');
assert(isnumeric(o.n_boot) && isscalar(o.n_boot) && o.n_boot >= 20 && o.n_boot == round(o.n_boot), ...
       'pbit_gibbs_report:BadBoot', 'n_boot must be an integer >= 20.');
end

function S = local_specs(runDir)
% The block JSONs, n x n J and 1 x n h whatever JSONDECODE made of them.
d = dir(fullfile(runDir, 'pbit_gibbs_block_*.json'));
assert(~isempty(d), 'pbit_gibbs_report:NoSpec', 'No pbit_gibbs_block_*.json in %s.', runDir);
C = cell(1, numel(d));
for k = 1:numel(d)
    s = jsondecode(fileread(fullfile(d(k).folder, d(k).name)));
    n = double(s.n);
    s.n = n;
    s.phase_index = double(s.phase_index);
    s.J = reshape(double(s.J), n, n);
    s.h = reshape(double(s.h), 1, n);
    s.m0 = reshape(double(s.m0), 1, []);
    if isempty(s.r_pre_max_Ohm); s.r_pre_max_Ohm = NaN; end
    if ~isfield(s, 'r_pre_min_Ohm') || isempty(s.r_pre_min_Ohm); s.r_pre_min_Ohm = NaN; end
    if ~isfield(s, 'detect') || isempty(s.detect); s.detect = 'rise'; end
    s.detect = char(s.detect);
    s.name = char(s.name);
    s.order = char(s.order);
    C{k} = s;
end
S = [C{:}];
end

function c = local_code(m)
% Code of a spin row vector (spin 1 the lowest bit).
c = sum((m(:).' + 1) / 2 .* 2 .^ (0:numel(m) - 1));
end

function t = local_state_txt(c, n)
% State text of a code: u = +1, d = -1, spin 1 first.
t = repmat('d', 1, n);
t(bitget(c, 1:n) == 1) = 'u';
end

function M = local_spins(codes, n)
% Spins (one row per code) of a column of codes.
codes = codes(:);
M = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
end

function Va = local_va(s, I)
% The |V| RUN_PBIT_TEST applies for the field I.
Va = round(min(max(s.V50_V + 2 * s.beta * s.w_V * I, s.v_lo), s.v_hi), 3);
end

function B = local_block(R, s, o, rs)
% Measured law, model laws, distances, baselines and moments of one block.
n = s.n;
nc = 2 ^ n;
N = height(R);
spin = double(R.spin(:));
sw = double(R.sweep(:));
code = double(R.code(:));
valid = R.valid(:) == 1;
up = R.m_new(:) == 1;
Va = double(R.V_abs_V(:));
note = '';
post = sw > o.burn_sweeps;
if ~any(post)
    post = true(N, 1);
    note = 'no update after the burn-in: all updates used';
end
if numel(s.m0) == n
    c0 = local_code(s.m0);
else                                    % the state before the first update
    m1 = local_spins(code(1), n);
    m1(spin(1)) = R.m_old(1);
    c0 = local_code(m1);
end
seq = strcmp(s.order, 'sequential');
PB = smtj_ising_exact(s.J, s.h, s.beta);
[AB, VB] = local_model(s, 'B', Va, valid, up);
[Ac, Vc] = local_model(s, 'cal', Va, valid, up);
[Ae, Ve] = local_model(s, 'eff', Va, valid, up);
Pc = local_law(Ac, Vc, n, seq);
Pe = local_law(Ae, Ve, n, seq);
Pemp = accumarray(code(post) + 1, 1, [nc 1]) / nnz(post);
tv = @(P) 0.5 * sum(abs(Pemp - P(:)));
[b95B, tvB] = local_boot(AB, VB, spin, post, c0, PB, o.n_boot, rs);
[b95c, tvc] = local_boot(Ac, Vc, spin, post, c0, Pc, o.n_boot, rs);
[b95e, tve] = local_boot(Ae, Ve, spin, post, c0, Pe, o.n_boot, rs);
M = local_spins(code(post), n);
if n >= 2; pr = nchoosek(1:n, 2); else; pr = zeros(0, 2); end
MM = zeros(size(M, 1), size(pr, 1));
for q = 1:size(pr, 1); MM(:, q) = M(:, pr(q, 1)) .* M(:, pr(q, 2)); end
[mMu, mSe] = local_bm(M);
[mmMu, mmSe] = local_bm(MM);
Mc = local_spins((0:nc - 1).', n);
mmOf = @(P) local_pair_moments(P, Mc, pr);
idx = find(post);
[~, ~, g] = unique(sw(post));
cEnd = code(accumarray(g, idx, [], @max));
B = struct('name', s.name, 'phase_index', s.phase_index, 'n', n, 'J', s.J, 'h', s.h, ...
    'beta', s.beta, 'V50_V', s.V50_V, 'w_V', s.w_V, 'set_V', s.set_V, 'v_lo', s.v_lo, ...
    'v_hi', s.v_hi, 'order', s.order, 'detect', s.detect, 'n_sweeps', s.n_sweeps, 'm0', s.m0, 'N', N, ...
    'N_post', nnz(post), 'sweeps_done', max([sw; 0]), 'n_valid', nnz(valid), ...
    'n_clipped', nnz(R.clipped == 1), 'n_up', nnz(valid & up), 'note', note, ...
    'states', {arrayfun(@(c) local_state_txt(c, n), (0:nc - 1).', 'UniformOutput', false)}, ...
    'P_emp', Pemp, 'P_B', PB(:), 'P_cal', Pc(:), 'P_eff', Pe(:), ...
    'tvd_B', tv(PB), 'tvd_cal', tv(Pc), 'tvd_eff', tv(Pe), ...
    'b95_B', b95B, 'b95_cal', b95c, 'b95_eff', b95e, ...
    'p_B', local_pboot(tvB, tv(PB)), 'p_cal', local_pboot(tvc, tv(Pc)), 'p_eff', local_pboot(tve, tv(Pe)), ...
    'lab_B', local_label(tv(PB), b95B), 'lab_cal', local_label(tv(Pc), b95c), ...
    'lab_eff', local_label(tv(Pe), b95e), ...
    'm_mean', mMu, 'm_se', mSe, 'm_B', (PB(:).' * Mc), 'm_cal', (Pc(:).' * Mc), ...
    'pairs', pr, 'mm_mean', mmMu, 'mm_se', mmSe, 'mm_B', mmOf(PB), 'mm_cal', mmOf(Pc), ...
    'codes', code, 'spin', spin, 'sweep', sw, 'post', post, 'c_end', cEnd, ...
    'pv', local_pv(s.name, Va, valid, up, s.V50_V, s.w_V));
end

function mm = local_pair_moments(P, Mc, pr)
mm = zeros(1, size(pr, 1));
for q = 1:size(pr, 1)
    mm(q) = P(:).' * (Mc(:, pr(q, 1)) .* Mc(:, pr(q, 2)));
end
end

function [A, V] = local_model(s, kind, Va, valid, up)
% A(i, c + 1): P(m_i = +1) of an update of spin i from code c; V(i, c + 1):
% the probability that the update takes effect (else the spin is kept).
n = s.n;
nc = 2 ^ n;
Mc = local_spins((0:nc - 1).', n);
I = (Mc * s.J.' + s.h).';               % n x nc: h_i + sum_j J_ij m_j
V = ones(n, nc);
if strcmp(kind, 'B')
    A = 1 ./ (1 + exp(-2 * s.beta * I));
    return;
end
Vv = local_va(s, I);
A = 1 ./ (1 + exp(-(Vv - s.V50_V) / s.w_V));
if ~strcmp(kind, 'eff'); return; end
for j = 1:numel(Vv)
    at = abs(Va - Vv(j)) < 5e-4;
    nAll = nnz(at);
    if nAll == 0; continue; end
    nV = nnz(at & valid);
    if nV > 0; A(j) = (nnz(at & valid & up) + 0.5) / (nV + 1); end
    if nV < nAll; V(j) = (nV + 0.5) / (nAll + 1); end
end
end

function K = local_kernel(a, v, i, nc)
% Transition matrix (row = from, column = to) of one update of spin i.
K = zeros(nc);
for c = 0:nc - 1
    cu = bitset(c, i, 1);
    cd = bitset(c, i, 0);
    K(c + 1, cu + 1) = K(c + 1, cu + 1) + v(c + 1) * a(c + 1);
    K(c + 1, cd + 1) = K(c + 1, cd + 1) + v(c + 1) * (1 - a(c + 1));
    K(c + 1, c + 1) = K(c + 1, c + 1) + 1 - v(c + 1);
end
end

function P = local_law(A, V, n, seq)
% Law of the states after the updates: sequential scan = mean over the
% positions of the periodic chain at stationarity; else the random scan.
nc = 2 ^ n;
K = cell(1, n);
for i = 1:n
    K{i} = local_kernel(A(i, :), V(i, :), i, nc);
end
if seq
    Ks = eye(nc);
    for i = 1:n; Ks = Ks * K{i}; end
    p = local_stationary(Ks);
    P = zeros(nc, 1);
    for i = 1:n
        p = p * K{i};
        P = P + p(:) / n;
    end
else
    Kr = zeros(nc);
    for i = 1:n; Kr = Kr + K{i} / n; end
    P = local_stationary(Kr).';
end
P = max(P, 0);
P = P / sum(P);
end

function p = local_stationary(K)
% Row vector p with p K = p, sum(p) = 1 (least squares).
nc = size(K, 1);
p = ([K.' - eye(nc); ones(1, nc)] \ [zeros(nc, 1); 1]).';
end

function [b95, tv] = local_boot(A, V, spin, post, c0, Pref, nBoot, rs)
% tvd of nBoot chains of the model (same spin sequence, start and burn-in).
N = numel(spin);
nc = numel(Pref);
tv = zeros(nBoot, 1);
for r = 1:nBoot
    c = c0;
    cnt = zeros(nc, 1);
    u = rand(rs, N, 2);
    for t = 1:N
        i = spin(t);
        if u(t, 1) < V(i, c + 1)
            c = bitset(c, i, double(u(t, 2) < A(i, c + 1)));
        end
        if post(t); cnt(c + 1) = cnt(c + 1) + 1; end
    end
    tv(r) = 0.5 * sum(abs(cnt / sum(cnt) - Pref(:)));
end
st = sort(tv);
b95 = st(max(1, ceil(0.95 * nBoot)));
end

function p = local_pboot(tv, obs)
p = (1 + nnz(tv >= obs - 1e-12)) / (numel(tv) + 1);
end

function s = local_label(tv, b95)
if tv <= b95 + 1e-12
    s = 'match';
elseif tv <= max(2 * b95, 0.10)
    s = 'near';
else
    s = 'off';
end
end

function [mu, se] = local_bm(x)
% Column means and batch-means standard errors (10 batches, fewer when short).
N = size(x, 1);
q = size(x, 2);
mu = NaN(1, q);
se = NaN(1, q);
if N == 0 || q == 0; return; end
mu = mean(x, 1);
nb = min(10, floor(N / 5));
if nb < 2; return; end
Lb = floor(N / nb);
xb = zeros(nb, q);
for b = 1:nb
    xb(b, :) = mean(x((b - 1) * Lb + (1:Lb), :), 1);
end
se = std(xb, 0, 1) / sqrt(nb);
end

function P = local_pv(name, Va, valid, up, V50, w)
% Per |V| of the valid updates: n, k (up), P = k / n, Wilson 95 %, P_cal.
x = Va(valid);
y = up(valid);
v = unique(x);
nV = numel(v);
P = table(repmat(string(name), nV, 1), v, zeros(nV, 1), zeros(nV, 1), NaN(nV, 1), NaN(nV, 1), ...
          NaN(nV, 1), NaN(nV, 1), 'VariableNames', ...
          {'block', 'V_abs_V', 'n', 'k', 'P', 'P_lo', 'P_hi', 'P_cal'});
for j = 1:nV
    at = abs(x - v(j)) < 5e-4;
    P.n(j) = nnz(at);
    P.k(j) = nnz(at & y);
    P.P(j) = P.k(j) / P.n(j);
    [P.P_lo(j), P.P_hi(j)] = local_wilson(P.k(j), P.n(j));
    P.P_cal(j) = 1 / (1 + exp(-(v(j) - V50) / w));
end
end

function P = local_pv_all(B)
% The per-block P vs V tables and the pooled one (block "all"; P_cal only
% when every block has the same calibration).
P = table(strings(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
          zeros(0, 1), zeros(0, 1), 'VariableNames', ...
          {'block', 'V_abs_V', 'n', 'k', 'P', 'P_lo', 'P_hi', 'P_cal'});
if isempty(B); return; end
for b = 1:numel(B); P = [P; B(b).pv]; end %#ok<AGROW>
sameCal = isscalar(unique([B.V50_V])) && isscalar(unique([B.w_V]));
v = unique(P.V_abs_V);
for j = 1:numel(v)
    at = abs(P.V_abs_V - v(j)) < 5e-4 & P.block ~= "all";
    n = sum(P.n(at));
    k = sum(P.k(at));
    [lo, hi] = local_wilson(k, n);
    pc = NaN;
    if sameCal; pc = 1 / (1 + exp(-(v(j) - B(1).V50_V) / B(1).w_V)); end
    P = [P; {"all", v(j), n, k, k / n, lo, hi, pc}]; %#ok<AGROW>
end
end

function [lo, hi] = local_wilson(k, n)
lo = NaN;
hi = NaN;
if n <= 0; return; end
z = 1.959963984540054;
p = k / n;
d = 1 + z ^ 2 / n;
c = (p + z ^ 2 / (2 * n)) / d;
h = z * sqrt(p * (1 - p) / n + z ^ 2 / (4 * n ^ 2)) / d;
lo = max(0, c - h);
hi = min(1, c + h);
end

function Pr = local_pairs(B)
% G-test of the thinned states and d<m_i m_j> for every two blocks of one size.
Pr = struct('a', {}, 'b', {}, 'G', {}, 'df', {}, 'p', {}, 'label', {}, 'dmm', {}, 'z', {});
for a = 1:numel(B)
    for b = a + 1:numel(B)
        if B(a).n ~= B(b).n; continue; end
        nc = 2 ^ B(a).n;
        O = [accumarray(B(a).c_end + 1, 1, [nc 1]).'; accumarray(B(b).c_end + 1, 1, [nc 1]).'];
        O = O(:, sum(O, 1) > 0);
        Gs = 0;
        df = size(O, 2) - 1;
        p = 1;
        if df >= 1 && all(sum(O, 2) > 0)
            E = sum(O, 2) * sum(O, 1) / sum(O(:));
            nz = O > 0;
            Gs = 2 * sum(O(nz) .* log(O(nz) ./ E(nz)));
            p = gammainc(Gs / 2, df / 2, 'upper');
        end
        if p < 0.01
            lab = 'clear';
        elseif p < 0.05
            lab = 'hint';
        else
            lab = 'none';
        end
        dmm = B(b).mm_mean - B(a).mm_mean;
        z = dmm ./ sqrt(B(a).mm_se .^ 2 + B(b).mm_se .^ 2);
        Pr(end + 1) = struct('a', B(a).name, 'b', B(b).name, 'G', Gs, 'df', df, 'p', p, ...
                             'label', lab, 'dmm', dmm, 'z', z); %#ok<AGROW>
    end
end
end

function T = local_states_table(B)
% One row per block and code: n_obs and the four laws.
C = cell(numel(B), 1);
for b = 1:numel(B)
    nc = numel(B(b).P_emp);
    C{b} = table(repmat(string(B(b).name), nc, 1), (0:nc - 1).', string(B(b).states), ...
                 round(B(b).P_emp * B(b).N_post), B(b).P_emp, B(b).P_B, B(b).P_cal, B(b).P_eff, ...
                 'VariableNames', {'block', 'code', 'state', 'n_obs', 'P_emp', 'P_B', 'P_cal', 'P_eff'});
end
if isempty(C)
    T = table(strings(0, 1), zeros(0, 1), strings(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
              zeros(0, 1), zeros(0, 1), 'VariableNames', ...
              {'block', 'code', 'state', 'n_obs', 'P_emp', 'P_B', 'P_cal', 'P_eff'});
else
    T = vertcat(C{:});
end
end

function L = local_lines(G, o)
B = G.blocks;
L = {sprintf('GIBBS run %s', G.run_dir)};
if ~isempty(o.title); L{end + 1} = sprintf('GIBBS title: %s', o.title); end
L{end + 1} = sprintf('GIBBS blocks: %d (%s), burn-in %d sweep(s), %d simulated chains per baseline', ...
                     numel(B), strjoin(arrayfun(@(q) q.name, B, 'UniformOutput', false), ', '), ...
                     o.burn_sweeps, o.n_boot);
for b = 1:numel(B)
    q = B(b);
    L{end + 1} = sprintf(['BLOCK %s (phase %d): n %d, J %s, h %s, beta %g, V50 %.4f V, w %.4g V, ' ...
                          'set %+.3f V, |V| in [%.3f, %.3f] V, %s, detect %s, %d of %d sweeps'], q.name, ...
                         q.phase_index, q.n, mat2str(q.J), mat2str(q.h), q.beta, q.V50_V, q.w_V, ...
                         q.set_V, q.v_lo, q.v_hi, q.order, q.detect, q.sweeps_done, q.n_sweeps); %#ok<AGROW>
    L{end + 1} = sprintf('BLOCK %s updates: %d (%d after the burn-in), valid %d, up %d, clipped %d%s', ...
                         q.name, q.N, q.N_post, q.n_valid, q.n_up, q.n_clipped, local_paren(q.note)); %#ok<AGROW>
    parts = cell(1, numel(q.P_emp));
    for c = 1:numel(q.P_emp)
        parts{c} = sprintf('%s %.3f / %.3f / %.3f / %.3f', q.states{c}, q.P_emp(c), q.P_B(c), ...
                           q.P_cal(c), q.P_eff(c));
    end
    L{end + 1} = sprintf('BLOCK %s states (measured / Boltzmann / calibrated / effective): %s', ...
                         q.name, strjoin(parts, ' | ')); %#ok<AGROW>
    L{end + 1} = sprintf(['BLOCK %s tvd: Boltzmann %.3f (base95 %.3f, p %.3f) %s | calibrated %.3f ' ...
                          '(%.3f, p %.3f) %s | effective %.3f (%.3f, p %.3f) %s'], q.name, q.tvd_B, ...
                         q.b95_B, q.p_B, q.lab_B, q.tvd_cal, q.b95_cal, q.p_cal, q.lab_cal, q.tvd_eff, ...
                         q.b95_eff, q.p_eff, q.lab_eff); %#ok<AGROW>
    parts = cell(1, q.n);
    for i = 1:q.n
        parts{i} = sprintf('<m%d> %+.3f +- %.3f (B %+.3f, cal %+.3f)', i, q.m_mean(i), q.m_se(i), ...
                           q.m_B(i), q.m_cal(i));
    end
    for k = 1:size(q.pairs, 1)
        parts{end + 1} = sprintf('<m%d m%d> %+.3f +- %.3f (B %+.3f, cal %+.3f)', q.pairs(k, 1), ...
                                 q.pairs(k, 2), q.mm_mean(k), q.mm_se(k), q.mm_B(k), q.mm_cal(k)); %#ok<AGROW>
    end
    L{end + 1} = sprintf('BLOCK %s moments: %s', q.name, strjoin(parts, ' | ')); %#ok<AGROW>
end
for k = 1:numel(G.pairs)
    r = G.pairs(k);
    dz = arrayfun(@(d, z) sprintf('%+.3f (z %+.2f)', d, z), r.dmm, r.z, 'UniformOutput', false);
    if isempty(dz); dz = {'-'}; end
    L{end + 1} = sprintf('PAIR %s vs %s: G %.2f, df %d, p %.3g %s | d<mm> %s', r.a, r.b, r.G, r.df, ...
                         r.p, r.label, strjoin(dz, ', ')); %#ok<AGROW>
end
P = G.pv;
for nm = unique(P.block, 'stable').'
    R = P(P.block == nm, :);
    parts = arrayfun(@(j) sprintf('%.3f V %d/%d %.3f [%.3f, %.3f] cal %.3f', R.V_abs_V(j), R.k(j), ...
                     R.n(j), R.P(j), R.P_lo(j), R.P_hi(j), R.P_cal(j)), 1:height(R), 'UniformOutput', false);
    L{end + 1} = sprintf('PV %s: %s', char(nm), strjoin(parts, ' | ')); %#ok<AGROW>
end
end

function t = local_paren(s)
t = '';
if ~isempty(s); t = sprintf(' (%s)', s); end
end

function file = local_plot(G, o, file)
B = G.blocks;
nb = numel(B);
nTop = min(nb, 4);
cols = lines(max(nb, 1));
fig = figure('Visible', 'off', 'Position', [100 100 1300 900]);
cleanup = onCleanup(@() close(fig));
for b = 1:nTop
    ax = subplot(2, nTop, b);
    nc = numel(B(b).P_emp);
    x = 1:nc;
    bar(ax, x, B(b).P_emp, 0.6, 'FaceColor', [0.65 0.78 0.92]);
    hold(ax, 'on');
    plot(ax, x, B(b).P_B, 'ko', 'MarkerSize', 7, 'LineWidth', 1.2);
    plot(ax, x, B(b).P_cal, 'rx', 'MarkerSize', 8, 'LineWidth', 1.2);
    plot(ax, x, B(b).P_eff, 'b+', 'MarkerSize', 8, 'LineWidth', 1.2);
    if nc <= 16; set(ax, 'XTick', x, 'XTickLabel', B(b).states); end
    ylim(ax, [0 1]);
    grid(ax, 'on');
    title(ax, sprintf('%s: tvd_B %.3f %s, tvd_{eff} %.3f %s', B(b).name, B(b).tvd_B, B(b).lab_B, ...
                      B(b).tvd_eff, B(b).lab_eff), 'FontSize', 9);
    if b == 1
        ylabel(ax, 'P(state)');
        legend(ax, {'measured', 'Boltzmann', 'calibrated', 'effective'}, 'Location', 'north');
    end
end
ax = subplot(2, 2, 3);
hold(ax, 'on');
P = G.pv(G.pv.block ~= "all", :);
for b = 1:nb
    sel = P.block == string(B(b).name);
    if ~any(sel); continue; end
    xb = P.V_abs_V(sel) + (b - (nb + 1) / 2) * 0.004;
    errorbar(ax, xb, P.P(sel), P.P(sel) - P.P_lo(sel), P.P_hi(sel) - P.P(sel), 'o', ...
             'Color', cols(b, :), 'MarkerFaceColor', cols(b, :), 'DisplayName', B(b).name);
end
vv = linspace(min([B.v_lo]), max([B.v_hi]), 200);
plot(ax, vv, 1 ./ (1 + exp(-(vv - B(1).V50_V) / B(1).w_V)), 'k-', 'DisplayName', ...
     sprintf('calibration V50 %.3f V, w %.3g V', B(1).V50_V, B(1).w_V));
xlabel(ax, '|V| of the RESET attempt (V)');
ylabel(ax, 'P(up) (read rose > 15 %)');
ylim(ax, [0 1]);
grid(ax, 'on');
legend(ax, 'Location', 'northwest', 'FontSize', 8);
title(ax, 'p-bit conditionals in the network (95 % Wilson)', 'FontSize', 9);
ax = subplot(2, 2, 4);
hold(ax, 'on');
off = 0;
for b = 1:nb
    t = off + (1:numel(B(b).codes));
    stairs(ax, t, B(b).codes, 'Color', cols(b, :), 'DisplayName', B(b).name);
    off = off + numel(B(b).codes);
    xline(ax, off + 0.5, ':', 'HandleVisibility', 'off');
end
nMax = max([B.n]);
if nMax <= 4
    set(ax, 'YTick', 0:2 ^ nMax - 1, 'YTickLabel', ...
        arrayfun(@(c) local_state_txt(c, nMax), 0:2 ^ nMax - 1, 'UniformOutput', false));
end
ylim(ax, [-0.5, 2 ^ nMax - 0.5]);
xlabel(ax, 'update (all blocks in run order)');
ylabel(ax, 'state after the update');
grid(ax, 'on');
legend(ax, 'Location', 'eastoutside', 'FontSize', 8);
title(ax, 'state trace', 'FontSize', 9);
ttl = 'Time-multiplexed Ising on one cell';
if ~isempty(o.title); ttl = [ttl ': ' o.title]; end
sgtitle(fig, ttl, 'Interpreter', 'none');
print(fig, file, '-dpng', '-r110');
clear cleanup
end
