function G = van_ising_analyze(runDir, opts)
%VAN_ISING_ANALYZE  Boltzmann, causal contrast & repeatable-entry report for RUN_VAN_ISING_HW.
%
%   G = VAN_ISING_ANALYZE(runDir, opts) reads van_ising_updates.csv and
%   van_ising_block_*.json (pure base MATLAB) and exports to opts.out_dir:
%       1. ising_summary.txt
%       2. ising_states.csv
%       3. ising_pv.csv
%       4. van_ising_report.png

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'burn_sweeps', 1);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'van_ising_analyze:UnknownOpt', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end

runDir = char(runDir);
assert(isfolder(runDir), 'van_ising_analyze:NoRun', 'Run dir not found: %s', runDir);
[~, runId] = fileparts(runDir);
csvPath = fullfile(runDir, 'van_ising_updates.csv');
assert(isfile(csvPath), 'van_ising_analyze:NoUpdates', 'van_ising_updates.csv missing in %s', runDir);
T = readtable(csvPath, 'VariableNamingRule', 'preserve', 'TextType', 'string');

d = dir(fullfile(runDir, 'van_ising_block_*.json'));
assert(~isempty(d), 'van_ising_analyze:NoBlocks', 'van_ising_block_*.json missing in %s', runDir);
specs = cell(1, numel(d));
for k = 1:numel(d)
    s = jsondecode(fileread(fullfile(d(k).folder, d(k).name)));
    n = double(s.n);
    s.n = n; s.block_index = double(s.block_index);
    s.J = reshape(double(s.J), n, n); s.h = reshape(double(s.h), 1, n);
    s.name = char(s.name);
    specs{k} = s;
end
S = [specs{:}];
[~, ord] = sort([S.block_index]);
S = S(ord);

L = {sprintf('VAN HITL ISING ANALYSIS | run=%s | total_updates=%d | burn_sweeps=%d', runId, height(T), o.burn_sweeps)};
blocks = struct([]);
stAll  = struct([]);
pvAll  = struct([]);

for k = 1:numel(S)
    s = S(k);
    R = T(T.block_index == s.block_index, :);
    if isempty(R); continue; end
    R = sortrows(R, 'update_index');
    post = double(R.sweep) > o.burn_sweeps;
    if ~any(post); post = true(height(R), 1); end

    n  = s.n; nc = 2^n;
    cd = double(R.code(:));
    [PB, ~, ET] = local_ising_exact(s.J, s.h, s.beta);
    Pemp = accumarray(cd(post) + 1, 1, [nc 1]) / nnz(post);
    tvdB = 0.5 * sum(abs(Pemp - PB(:)));

    minE = min(ET);
    gsCodes = find(abs(ET - minE) < 1e-9) - 1;
    pGsEmp  = sum(Pemp(gsCodes + 1));
    pGsB    = sum(PB(gsCodes + 1));
    rPreValid = R.R_pre_ohm(R.valid == 1);
    if isempty(rPreValid); rPreMed = NaN; rPreCv = NaN;
    else; rPreMed = median(rPreValid); rPreCv = 100 * std(rPreValid) / max(mean(rPreValid), 1e-12);
    end

    [~, ~, g] = unique(double(R.sweep(post)));
    idxP = find(post);
    cEnd = cd(accumarray(g, idxP, [], @max));

    b = struct('name', s.name, 'block_index', s.block_index, 'n', n, ...
        'V50_V', s.V50_V, 'w_V', s.w_V, 'beta', s.beta, 'n_updates', height(R), ...
        'n_post', nnz(post), 'n_valid', nnz(R.valid == 1), ...
        'r_pre_med_ohm', rPreMed, 'r_pre_cv_pct', rPreCv, ...
        'P_emp', Pemp, 'P_B', PB(:), 'E_tab', ET, 'tvd_B', tvdB, ...
        'P_gs_emp', pGsEmp, 'P_gs_B', pGsB, 'c_end', cEnd, ...
        'codes', cd, 'energy', double(R.energy_E(:)));
    if isempty(blocks); blocks = b; else; blocks(end + 1) = b; end %#ok<AGROW>

    L{end + 1} = sprintf('BLOCK %s (%d upd, valid=%d/%d, r_pre_med=%.1f Ohm CV=%.1f%%): TVD_B=%.3f | P_gs=%.3f (B=%.3f) | <E>=%+.2f (B=%+.2f)', ...
        s.name, height(R), b.n_valid, height(R), rPreMed, rPreCv, tvdB, pGsEmp, pGsB, Pemp.' * ET, PB.' * ET); %#ok<AGROW>

    for c = 0:(nc - 1)
        stTxt = repmat('d', 1, n); stTxt(bitget(c, 1:n) == 1) = 'u';
        sr = struct('block', s.name, 'code', c, 'state', stTxt, 'E', ET(c + 1), ...
            'is_gs', double(any(c == gsCodes)), 'P_emp', Pemp(c + 1), 'P_Boltzmann', PB(c + 1));
        if isempty(stAll); stAll = sr; else; stAll(end + 1) = sr; end %#ok<AGROW>
    end
end

% Causal contrast G-test between blocks
pairs = struct([]);
for a = 1:numel(blocks)
    for b = (a + 1):numel(blocks)
        if blocks(a).n ~= blocks(b).n; continue; end
        nc = 2^blocks(a).n;
        O = [accumarray(blocks(a).c_end + 1, 1, [nc 1]).'; accumarray(blocks(b).c_end + 1, 1, [nc 1]).'];
        O = O(:, sum(O, 1) > 0);
        Gs = 0; df = size(O, 2) - 1; pVal = 1;
        if df >= 1 && all(sum(O, 2) > 0)
            E = sum(O, 2) * sum(O, 1) / sum(O(:));
            nz = O > 0;
            Gs = 2 * sum(O(nz) .* log(O(nz) ./ E(nz)));
            pVal = gammainc(Gs / 2, df / 2, 'upper');
        end
        pr = struct('a', blocks(a).name, 'b', blocks(b).name, 'G', Gs, 'df', df, 'p', pVal);
        if isempty(pairs); pairs = pr; else; pairs(end + 1) = pr; end %#ok<AGROW>
        L{end + 1} = sprintf('CAUSAL PAIR %s vs %s: G=%.2f, df=%d, p=%.3g', pr.a, pr.b, Gs, df, pVal); %#ok<AGROW>
    end
end

% P vs |V| across valid updates
vaValid = double(T.V_abs_V(T.valid == 1));
upValid = double(T.m_new(T.valid == 1) == 1);
uVa = unique(round(vaValid, 3));
for j = 1:numel(uVa)
    at = abs(vaValid - uVa(j)) < 5e-4;
    nV = nnz(at); kU = nnz(at & upValid == 1);
    pU = kU / nV;
    [lo, hi] = local_wilson(kU, nV);
    pr = struct('V_abs_V', uVa(j), 'n', nV, 'k_up', kU, 'P_up', pU, 'lo_95', lo, 'hi_95', hi);
    if isempty(pvAll); pvAll = pr; else; pvAll(end + 1) = pr; end %#ok<AGROW>
end

G = struct('run_dir', runDir, 'out_dir', o.out_dir, 'blocks', blocks, ...
    'pairs', pairs, 'pv', pvAll, 'lines', {L}, 'files', {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    fTxt = fullfile(o.out_dir, 'ising_summary.txt');
    fid = fopen(fTxt, 'w');
    if fid > 0; c = onCleanup(@() fclose(fid)); fprintf(fid, '%s\n', L{:}); G.files{end + 1} = fTxt; end
    if ~isempty(stAll)
        fSt = fullfile(o.out_dir, 'ising_states.csv');
        writetable(struct2table(stAll), fSt); G.files{end + 1} = fSt;
    end
    if ~isempty(pvAll)
        fPv = fullfile(o.out_dir, 'ising_pv.csv');
        writetable(struct2table(pvAll), fPv); G.files{end + 1} = fPv;
    end
    if o.plots && ~isempty(blocks)
        fPng = fullfile(o.out_dir, 'van_ising_report.png');
        local_plot_hw(blocks, pvAll, T, runId, fPng);
        G.files{end + 1} = fPng;
    end
end
end

% ========================================================================
function [P, m, E] = local_ising_exact(J, h, beta)
h = h(:); n = numel(h);
codes = (0:2^n - 1)';
m = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
E = -0.5 * sum((m * J) .* m, 2) - m * h;
P = exp(-beta * (E - min(E))); P = P / sum(P);
end

function [lo, hi] = local_wilson(k, n)
if n <= 0; lo = NaN; hi = NaN; return; end
z = 1.959963984540054; p = k / n; d = 1 + z^2 / n;
c = (p + z^2 / (2 * n)) / d; h = z * sqrt(p*(1-p)/n + z^2/(4*n^2)) / d;
lo = max(0, c - h); hi = min(1, c + h);
end

function local_plot_hw(blocks, pvAll, T, runId, pngPath)
f = figure('Visible', 'off', 'Position', [60 60 1320 820]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Panel (a): Max-Cut & Ferro empirical vs Boltzmann
ax1 = nexttile(tl);
x = 0:(numel(blocks(1).P_emp) - 1);
bar(ax1, x - 0.18, blocks(1).P_emp, 0.35, 'FaceColor', [0.2 0.5 0.85], 'DisplayName', blocks(1).name);
hold(ax1, 'on');
plot(ax1, x - 0.18, blocks(1).P_B, 'bo', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', [blocks(1).name ' P_B']);
if numel(blocks) >= 2
    bar(ax1, x + 0.18, blocks(2).P_emp, 0.35, 'FaceColor', [0.85 0.38 0.2], 'DisplayName', blocks(2).name);
    plot(ax1, x + 0.18, blocks(2).P_B, 'r^', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', [blocks(2).name ' P_B']);
end
grid(ax1, 'on'); xlabel(ax1, 'State Code'); ylabel(ax1, 'P(state)');
legend(ax1, 'Location', 'north', 'FontSize', 7.5);
title(ax1, '(a) Causal Ising Distributions vs Exact Boltzmann');

% Panel (b): P(up | |V|) + Calibration Curve
ax2 = nexttile(tl);
if ~isempty(pvAll)
    vx = [pvAll.V_abs_V]; py = [pvAll.P_up];
    errorbar(ax2, vx, py, py - [pvAll.lo_95], [pvAll.hi_95] - py, 'ko', 'MarkerFaceColor', [0.2 0.5 0.85], 'DisplayName', 'Measured P_{up} (95% Wilson)');
    hold(ax2, 'on');
    vv = linspace(min(vx) - 0.03, max(vx) + 0.03, 120);
    plot(ax2, vv, 1 ./ (1 + exp(-(vv - blocks(1).V50_V) ./ blocks(1).w_V)), 'r-', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('Cal V50=%.3fV, w=%.3fV', blocks(1).V50_V, blocks(1).w_V));
end
grid(ax2, 'on'); ylim(ax2, [-0.05 1.05]);
xlabel(ax2, 'Attempt |V| (V)'); ylabel(ax2, 'P(m = +1 | |V|)');
legend(ax2, 'Location', 'northwest', 'FontSize', 8);
title(ax2, '(b) Repeatable-Entry Stochastic Write Sigmoid');

% Panel (c): Repeatable Entry R_pre & Post R_post Stability
ax3 = nexttile(tl);
uIdx = 1:height(T);
semilogy(ax3, uIdx, double(T.R_pre_ohm), 'g.', 'MarkerSize', 6, 'DisplayName', 'R_{pre} (Repeatable Entry)');
hold(ax3, 'on');
semilogy(ax3, uIdx, double(T.R_post_ohm), 'b.', 'MarkerSize', 6, 'DisplayName', 'R_{post} (Spin State)');
grid(ax3, 'on'); xlabel(ax3, 'Hardware Update Index'); ylabel(ax3, 'R (\Omega)');
legend(ax3, 'Location', 'best', 'FontSize', 8);
title(ax3, '(c) Entry Reset R_{pre} & Readout R_{post} Trace');

% Panel (d): Ising Energy Trajectory Across Blocks
ax4 = nexttile(tl);
plot(ax4, uIdx, double(T.energy_E), 'k.-', 'LineWidth', 1.0, 'MarkerSize', 6);
hold(ax4, 'on');
yline(ax4, -4, 'r--', 'E_{min} = -4');
grid(ax4, 'on'); xlabel(ax4, 'Hardware Update Index'); ylabel(ax4, 'Ising Energy E');
title(ax4, '(d) Live Ising Energy Trajectory');

title(tl, sprintf('018S R4C4 HITL Ising Report: %s', runId), 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 130);
close(f);
end
