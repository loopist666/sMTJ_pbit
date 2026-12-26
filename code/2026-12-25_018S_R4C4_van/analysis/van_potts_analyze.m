function G = van_potts_analyze(runDir, opts)
%VAN_POTTS_ANALYZE  Adaptive-K* Potts, per-state scorecard & causal contrast report.
%
%   G = VAN_POTTS_ANALYZE(runDir, opts) reads van_potts_bic.csv,
%   van_potts_cal.csv, van_potts_updates.csv, and van_potts_block_*.json
%   (pure base MATLAB) and exports to opts.out_dir:
%       1. potts_summary.txt
%       2. potts_pvK.csv
%       3. potts_tmat.csv
%       4. potts_per_state.csv
%       5. van_potts_report.png

if nargin < 2 || isempty(opts); opts = struct(); end
o = struct('out_dir', '', 'plots', true, 'burn_sweeps', 1);
f = fieldnames(opts);
for k = 1:numel(f)
    assert(isfield(o, f{k}), 'van_potts_analyze:UnknownOpt', 'Unknown option "%s".', f{k});
    o.(f{k}) = opts.(f{k});
end

runDir = char(runDir);
assert(isfolder(runDir), 'van_potts_analyze:NoRun', 'Run dir not found: %s', runDir);
[~, runId] = fileparts(runDir);

updPath = fullfile(runDir, 'van_potts_updates.csv');
assert(isfile(updPath), 'van_potts_analyze:NoUpdates', 'van_potts_updates.csv missing in %s', runDir);
T = readtable(updPath, 'VariableNamingRule', 'preserve', 'TextType', 'string');

calPath = fullfile(runDir, 'van_potts_cal.csv');
if isfile(calPath)
    C = readtable(calPath, 'VariableNamingRule', 'preserve', 'TextType', 'string');
else
    C = table();
end

d = dir(fullfile(runDir, 'van_potts_block_*.json'));
assert(~isempty(d), 'van_potts_analyze:NoBlocks', 'van_potts_block_*.json missing in %s', runDir);
specs = cell(1, numel(d));
for k = 1:numel(d)
    s = jsondecode(fileread(fullfile(d(k).folder, d(k).name)));
    s.block_index  = double(s.block_index);
    s.n_nodes      = double(s.n_nodes);
    s.K            = double(s.K);
    s.target_state = double(s.target_state);
    s.sign         = double(s.sign);
    s.h_pin        = double(s.h_pin);
    s.beta         = double(s.beta);
    s.th_ratios    = double(s.th_ratios(:)');
    s.edges        = double(s.edges);
    s.name         = char(s.name);
    specs{k}       = s;
end
S = [specs{:}];
[~, ord] = sort([S.block_index]);
S = S(ord);

K  = S(1).K;
th = S(1).th_ratios;

L = {sprintf('VAN HITL ADAPTIVE K*=%d POTTS ANALYSIS | run=%s | total_updates=%d | burn_sweeps=%d | th=%s', ...
    K, runId, height(T), o.burn_sweeps, mat2str(th, 3))};

bicPath = fullfile(runDir, 'van_potts_bic.csv');
if isfile(bicPath)
    Btab = readtable(bicPath, 'VariableNamingRule', 'preserve', 'TextType', 'string');
    for i = 1:height(Btab)
        L{end + 1} = sprintf('  CAL K=%d: BIC=%7.1f | minSep=%.2fx | minCnt=%d | minPeakP=%.2f | adm=%d | sel=%d | ratios=%s', ...
            double(Btab.K(i)), double(Btab.BIC(i)), double(Btab.min_sep(i)), ...
            double(Btab.min_cnt(i)), double(Btab.min_peakP(i)), double(Btab.admissible(i)), ...
            double(Btab.selected(i)), char(Btab.ratios_str(i))); %#ok<AGROW>
    end
end

blocks = struct([]);
tmRows = struct([]);

for k = 1:numel(S)
    s = S(k);
    R = T(T.block_index == s.block_index, :);
    if isempty(R); continue; end
    R = sortrows(R, 'update_index');

    swArr = double(R.sweep(:));
    post  = swArr > o.burn_sweeps;
    if ~any(post); post = true(height(R), 1); end

    Evec = double(R.energy_E(:));
    if s.sign > 0
        targetE = 0;
        initE   = nnz(s.s0(s.edges(:, 1)) == s.s0(s.edges(:, 2)));
    else
        targetE = -size(s.edges, 1) - s.h_pin * s.n_nodes;
        initE   = -nnz(s.s0(s.edges(:, 1)) == s.s0(s.edges(:, 2))) - s.h_pin * nnz(s.s0 == s.target_state);
    end

    [~, ~, g] = unique(swArr(post));
    idxP   = find(post);
    endIdx = accumarray(g, idxP, [], @max);

    eMeanPost = mean(Evec(post));
    pGsPost   = mean(abs(Evec(post) - targetE) < 1e-6);
    pGsEnd    = mean(abs(Evec(endIdx) - targetE) < 1e-6);

    hitIdx = find(abs(Evec - targetE) < 1e-6, 1, 'first');
    if isempty(hitIdx)
        ttsUpd = Inf; ttsSw = Inf;
    else
        ttsUpd = double(R.update_index(hitIdx));
        ttsSw  = double(R.sweep(hitIdx));
    end

    rPreV = double(R.R_pre_ohm(R.valid == 1));
    if isempty(rPreV); rPreMed = NaN; rPreCv = NaN;
    else; rPreMed = median(rPreV); rPreCv = 100 * std(rPreV) / max(mean(rPreV), 1e-12);
    end

    sNew  = double(R.s_new(:));
    occ   = zeros(1, K);
    for c = 1:K; occ(c) = mean(sNew(post) == c); end
    occNz = occ(occ > 0);
    Hbits = -sum(occNz .* log2(occNz));

    [cntM, Pmat] = local_tmatK(sNew, K);
    for rIdx = 1:K
        row = struct('scope', s.name, 'from_state', rIdx, 'n_from', sum(cntM(rIdx, :)));
        for cIdx = 1:K
            row.(sprintf('count_%d', cIdx)) = cntM(rIdx, cIdx);
            row.(sprintf('P_to%d', cIdx))   = Pmat(rIdx, cIdx);
        end
        row.occ_P  = occ(rIdx);
        row.H_bits = Hbits;
        if isempty(tmRows); tmRows = row; else; tmRows(end + 1) = row; end %#ok<AGROW>
    end

    sameEnd = sum(double(R.n_same_edges(endIdx)));
    diffEnd = sum(double(R.n_diff_edges(endIdx)));

    b = struct('name', s.name, 'block_index', s.block_index, 'sign', s.sign, ...
        'target_state', s.target_state, 'n_updates', height(R), 'n_valid', nnz(R.valid == 1), ...
        'r_pre_med_ohm', rPreMed, 'r_pre_cv_pct', rPreCv, ...
        'init_E', initE, 'target_E', targetE, 'E_mean_post', eMeanPost, ...
        'P_gs_post', pGsPost, 'P_gs_end', pGsEnd, ...
        'TTS_sweeps', ttsSw, 'TTS_updates', ttsUpd, ...
        'occ', occ, 'H_bits', Hbits, 'T_mat', Pmat, ...
        'same_end', sameEnd, 'diff_end', diffEnd, 'n_sweeps_post', numel(endIdx), ...
        'u_idx', double(R.update_index(:)), 'energy', Evec);
    if isempty(blocks); blocks = b; else; blocks(end + 1) = b; end %#ok<AGROW>

    L{end + 1} = sprintf(['BLOCK %-15s (%d upd, valid=%d/%d, r_pre=%.1f Ohm CV=%.1f%%): ' ...
        'initE=%+.1f -> <E>=%+.2f (target=%+.1f) | P_gs=%.3f (end=%.3f) | TTS=%.0f sw (%.0f upd) | occ=%s H=%.2f bits'], ...
        s.name, height(R), b.n_valid, height(R), rPreMed, rPreCv, ...
        initE, eMeanPost, targetE, pGsPost, pGsEnd, ttsSw, ttsUpd, mat2str(occ, 2), Hbits); %#ok<AGROW>
end

% Pooled empirical KxK transition matrix across all hardware cycles
sAll = double(T.s_new(:));
occAll = zeros(1, K);
for c = 1:K; occAll(c) = mean(sAll == c); end
nzAll  = occAll(occAll > 0);
HAll   = -sum(nzAll .* log2(nzAll));
[cntAll, PmatAll] = local_tmatK(sAll, K);
for rIdx = 1:K
    row = struct('scope', 'all', 'from_state', rIdx, 'n_from', sum(cntAll(rIdx, :)));
    for cIdx = 1:K
        row.(sprintf('count_%d', cIdx)) = cntAll(rIdx, cIdx);
        row.(sprintf('P_to%d', cIdx))   = PmatAll(rIdx, cIdx);
    end
    row.occ_P  = occAll(rIdx);
    row.H_bits = HAll;
    if isempty(tmRows); tmRows = row; else; tmRows(end + 1) = row; end %#ok<AGROW>
end
L{end + 1} = sprintf('POOLED TRANSITION MATRIX (%d cycles, K*=%d): occ=%s, H=%.2f bits', ...
    height(T), K, mat2str(occAll, 2), HAll);

% Causal edge contrast: coloring (block 1) vs pooled target consensus blocks (2..end)
pairs = struct([]);
if numel(blocks) >= 2
    colSame = blocks(1).same_end; colDiff = blocks(1).diff_end;
    conSame = sum([blocks(2:end).same_end]); conDiff = sum([blocks(2:end).diff_end]);
    O = [colSame, colDiff; conSame, conDiff];
    Gs = 0; df = 1; pVal = 1;
    if all(sum(O, 2) > 0) && all(sum(O, 1) > 0)
        Eexp = sum(O, 2) * sum(O, 1) / sum(O(:));
        nz   = O > 0;
        Gs   = 2 * sum(O(nz) .* log(O(nz) ./ Eexp(nz)));
        pVal = gammainc(Gs / 2, df / 2, 'upper');
    end
    pairs = struct('a', blocks(1).name, 'b', 'target_consensus_all', 'G', Gs, 'df', df, 'p', pVal, 'O', O);
    L{end + 1} = sprintf('CAUSAL EDGE CONTRAST %s vs consensus_all: same_frac=[%.3f vs %.3f], G=%.2f, df=%d, p=%.3g', ...
        blocks(1).name, colSame / max(colSame + colDiff, 1), conSame / max(conSame + conDiff, 1), Gs, df, pVal);
end

% Bias selectivity P(s=1..K | |V|) combining valid cal + live updates
vaPool = []; stPool = []; rpPool = []; rtPool = [];
if ~isempty(C) && ismember('valid', C.Properties.VariableNames) && ismember('s_state', C.Properties.VariableNames)
    mkC = double(C.valid) == 1 & double(C.s_state) >= 1 & double(C.s_state) <= K;
    vaPool = [vaPool; double(C.V_abs_V(mkC))];
    stPool = [stPool; double(C.s_state(mkC))];
    rpPool = [rpPool; double(C.R_post_ohm(mkC))];
    rtPool = [rtPool; double(C.ratio_post_pre(mkC))];
end
mkT = double(T.valid) == 1 & double(T.s_new) >= 1 & double(T.s_new) <= K;
vaPool = [vaPool; double(T.V_abs_V(mkT))];
stPool = [stPool; double(T.s_new(mkT))];
rpPool = [rpPool; double(T.R_post_ohm(mkT))];
rtPool = [rtPool; double(T.ratio_post_pre(mkT))];

pvK = struct([]);
uVa = unique(round(vaPool, 3));
for j = 1:numel(uVa)
    at = abs(vaPool - uVa(j)) < 5e-4;
    nV = nnz(at);
    row = struct('V_abs_V', uVa(j), 'n', nV);
    for c = 1:K
        kc = nnz(at & stPool == c);
        pc = kc / nV;
        [lo, hi] = local_wilson(kc, nV);
        row.(sprintf('k%d', c))    = kc;
        row.(sprintf('P%d', c))    = pc;
        row.(sprintf('lo95_%d', c)) = lo;
        row.(sprintf('hi95_%d', c)) = hi;
    end
    if isempty(pvK); pvK = row; else; pvK(end + 1) = row; end %#ok<AGROW>
end

% Per-state live solving scorecard
perState = struct([]);
Rcol = T(T.block_index == 1 & T.valid == 1, :);
for s = 1:K
    mkS = (stPool == s);
    if any(mkS)
        rMedS = median(rpPool(mkS));
        ratS  = median(rtPool(mkS));
    else
        rMedS = NaN; ratS = NaN;
    end
    pkP = 0; vOpt = NaN;
    if ~isempty(pvK)
        pArr = arrayfun(@(r) r.(sprintf('P%d', s)), pvK);
        nArr = [pvK.n];
        idxM = find(nArr >= 3);
        if isempty(idxM); idxM = 1:numel(pvK); end
        [pkP, iRel] = max(pArr(idxM));
        vOpt = pvK(idxM(iRel)).V_abs_V;
    end
    colOcc = NaN; colRec = NaN;
    if ~isempty(Rcol)
        colOcc = mean(double(Rcol.s_new) == s);
        mkOpt  = (double(Rcol.opt_state) == s);
        if any(mkOpt)
            colRec = mean(double(Rcol.s_new(mkOpt)) == s);
        end
    end
    tSolve = NaN; tAcc = NaN; tTts = NaN;
    tIdx = find([blocks.target_state] == s, 1, 'first');
    if ~isempty(tIdx)
        Rt = T(T.block_index == blocks(tIdx).block_index, :);
        tSolve = blocks(tIdx).P_gs_end;
        tTts   = blocks(tIdx).TTS_updates;
        if ~isempty(Rt)
            tAcc = mean(double(Rt.s_new(end)) == s);
            lastSw = max(double(Rt.sweep));
            swEnd  = Rt(double(Rt.sweep) == lastSw, :);
            if ~isempty(swEnd); tAcc = mean(double(swEnd.s_new) == s); end
        end
    end
    ps = struct('state_s', s, 'n_total', nnz(mkS), 'R_post_med_ohm', rMedS, ...
        'ratio_med', ratS, 'V_opt_V', vOpt, 'cal_peak_P', pkP, ...
        'coloring_occ', colOcc, 'coloring_recall', colRec, ...
        'target_solve_rate', tSolve, 'target_final_acc', tAcc, 'target_TTS_upd', tTts);
    if isempty(perState); perState = ps; else; perState(end + 1) = ps; end %#ok<AGROW>
    L{end + 1} = sprintf('PER-STATE s=%d (R=%.1f Ohm, %.2fx, V*=%.3fV, peakP=%.2f): col_occ=%.2f col_rec=%.2f | target_sol=%.2f acc=%.2f TTS=%.0f upd', ...
        s, rMedS, ratS, vOpt, pkP, colOcc, colRec, tSolve, tAcc, tTts); %#ok<AGROW>
end

G = struct('run_dir', runDir, 'out_dir', o.out_dir, 'K_star', K, 'th_ratios', th, ...
    'blocks', blocks, 'pairs', pairs, 'pvK', pvK, 'per_state', perState, ...
    'T_all', PmatAll, 'occ_all', occAll, 'H_all', HAll, 'lines', {L}, 'files', {{}});

if ~isempty(o.out_dir)
    if ~isfolder(o.out_dir); mkdir(o.out_dir); end
    fTxt = fullfile(o.out_dir, 'potts_summary.txt');
    fid = fopen(fTxt, 'w');
    if fid > 0; c = onCleanup(@() fclose(fid)); fprintf(fid, '%s\n', L{:}); G.files{end + 1} = fTxt; end
    if ~isempty(pvK)
        fPv = fullfile(o.out_dir, 'potts_pvK.csv');
        writetable(struct2table(pvK), fPv); G.files{end + 1} = fPv;
    end
    if ~isempty(tmRows)
        fTm = fullfile(o.out_dir, 'potts_tmat.csv');
        writetable(struct2table(tmRows), fTm); G.files{end + 1} = fTm;
    end
    if ~isempty(perState)
        fPs = fullfile(o.out_dir, 'potts_per_state.csv');
        writetable(struct2table(perState), fPs); G.files{end + 1} = fPs;
    end
    if o.plots && ~isempty(blocks)
        fPng = fullfile(o.out_dir, 'van_potts_report.png');
        local_plot_potts(K, pvK, perState, PmatAll, T, th, runId, fPng);
        G.files{end + 1} = fPng;
    end
end
end

% ========================================================================
function [cnt, Pmat] = local_tmatK(sVec, K)
cnt = zeros(K, K);
for i = 1:(numel(sVec) - 1)
    a = sVec(i); b = sVec(i + 1);
    if a >= 1 && a <= K && b >= 1 && b <= K
        cnt(a, b) = cnt(a, b) + 1;
    end
end
Pmat = zeros(K, K);
for a = 1:K
    rs = sum(cnt(a, :));
    if rs > 0; Pmat(a, :) = cnt(a, :) / rs; end
end
end

function [lo, hi] = local_wilson(k, n)
if n <= 0; lo = NaN; hi = NaN; return; end
z = 1.959963984540054; p = k / n; d = 1 + z^2 / n;
c = (p + z^2 / (2 * n)) / d; h = z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d;
lo = max(0, c - h); hi = min(1, c + h);
end

function local_plot_potts(K, pvK, perState, PmatAll, T, th, runId, pngPath)
f = figure('Visible', 'off', 'Position', [50 50 1380 860]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = lines(K);

% Panel (a): K*-State Bias Selectivity P(s=1..K | |V|)
ax1 = nexttile(tl);
if ~isempty(pvK)
    vx = [pvK.V_abs_V];
    for c = 1:K
        pc = arrayfun(@(r) r.(sprintf('P%d', c)), pvK);
        lc = arrayfun(@(r) r.(sprintf('lo95_%d', c)), pvK);
        hc = arrayfun(@(r) r.(sprintf('hi95_%d', c)), pvK);
        errorbar(ax1, vx, pc, pc - lc, hc - pc, 'o-', 'Color', cols(c, :), ...
            'MarkerFaceColor', cols(c, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('s=%d (%.0f\\Omega)', c, perState(c).R_post_med_ohm));
        hold(ax1, 'on');
    end
end
grid(ax1, 'on'); ylim(ax1, [-0.05 1.08]);
xlabel(ax1, 'Attempt |V| (V)'); ylabel(ax1, 'P(s | |V|)');
legend(ax1, 'Location', 'best', 'FontSize', 7.5);
title(ax1, sprintf('(a) Discovered K*=%d Multi-Nanopillar Selectivity', K));

% Panel (b): Live Energy Trajectories (Coloring vs Per-State Consensus)
ax2 = nexttile(tl);
gIdx = (1:height(T))';
Eall = double(T.energy_E(:));
bId  = double(T.block_index(:));
plot(ax2, gIdx(bId == 1), Eall(bId == 1), 'ko-', 'MarkerSize', 3.5, 'LineWidth', 1.1, ...
    'DisplayName', sprintf('coloring%d_prism (E_{min}=0)', K));
hold(ax2, 'on');
uB = unique(bId);
for i = 2:numel(uB)
    mk = (bId == uB(i));
    st = double(T.target_state(find(mk, 1, 'first')));
    cIdx = max(1, min(K, st));
    plot(ax2, gIdx(mk), Eall(mk), '^-', 'Color', cols(cIdx, :), 'MarkerSize', 4, 'LineWidth', 1.1, ...
        'DisplayName', sprintf('target_s%d', st));
end
yline(ax2, 0, 'k--', 'LineWidth', 0.8, 'HandleVisibility', 'off');
grid(ax2, 'on');
xlabel(ax2, 'Hardware Update Index'); ylabel(ax2, 'Potts Energy E');
legend(ax2, 'Location', 'northeast', 'FontSize', 7, 'Interpreter', 'none');
title(ax2, '(b) Live Problem-Set Energy Trajectories');

% Panel (c): Repeatable Entry R_pre & K*-Band Readout R_post
ax3 = nexttile(tl);
rPre  = double(T.R_pre_ohm(:));
rPost = double(T.R_post_ohm(:));
sNew  = double(T.s_new(:));
semilogy(ax3, gIdx, rPre, 'k.', 'MarkerSize', 5, 'DisplayName', 'R_{pre} (+0.40V Entry)');
hold(ax3, 'on');
for c = 1:K
    mk = (sNew == c);
    if any(mk)
        semilogy(ax3, gIdx(mk), rPost(mk), 'o', 'Color', cols(c, :), 'MarkerSize', 4, ...
            'DisplayName', sprintf('s=%d', c));
    end
end
for j = 1:numel(th)
    semilogy(ax3, gIdx, th(j) * rPre, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.9, ...
        'DisplayName', sprintf('th_%d=%.2fx', j, th(j)));
end
grid(ax3, 'on'); xlabel(ax3, 'Hardware Update Index'); ylabel(ax3, 'R (\Omega)');
legend(ax3, 'Location', 'best', 'FontSize', 7);
title(ax3, sprintf('(c) Entry Reset R_{pre} & K*=%d Band Thresholds', K));

% Panel (d): Per-State Live Solving Scorecard
ax4 = nexttile(tl);
stArr = 1:K;
Y = [[perState.cal_peak_P]', [perState.coloring_recall]', [perState.target_final_acc]'];
bar(ax4, stArr, Y);
grid(ax4, 'on'); ylim(ax4, [0 1.12]);
xLbl = arrayfun(@(r) sprintf('s=%d (%.0f\\Omega)', r.state_s, r.R_post_med_ohm), perState, 'UniformOutput', false);
set(ax4, 'XTick', stArr, 'XTickLabel', xLbl);
ylabel(ax4, 'Accuracy / Recall (0..1)');
legend(ax4, {'Peak Selectivity', 'Coloring Recall', 'Target Consensus Acc'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 7.5);
diagMean = mean(diag(PmatAll));
title(ax4, sprintf('(d) Per-State Hardware Scorecard (mean T_{ss}=%.2f)', diagMean));

title(tl, sprintf('018S R4C4 Adaptive K*=%d Potts Report: %s', K, runId), 'Interpreter', 'none');
exportgraphics(f, pngPath, 'Resolution', 130);
close(f);
end
