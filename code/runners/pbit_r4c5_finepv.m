% pbit_r4c5_finepv.m -- Stage 4a of the R4C5 p-bit campaign (spec table
% smtj_r4c5_stage4_spec_table.md): a fine pv run, the write p-bit P(|V|) on a
% fine |V| grid around the RESET threshold found by pv_b (SET +1.20 V: 0 / 10
% at 0.9 V, 3 / 10 at 1.0 V, 10 / 10 at 1.1 V), to measure its width w.
% Plan PBIT_R4C5_PLANS('pv', set_V / v_list / n_per) (compliance 105 mA, reads
% / contact at -10 mV): check; n_per blocks x [SET hold set_V 5 s, check, RESET
% attempt -|V| 2 s, check], each block a random order of v_list.
% Stops inside the plan (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for
% 5 s, 50 compliance hits in a row, |I| > 135 mA; the budget ends it early; no
% stop on a jump. Exploration mode (user 2026-12-08 23:25): loose labels only.
%
% Variables read from the caller workspace (set them before run()):
%   fpMode    'sim' (default): PbitSimDevice stand-in, temporary folders; 'real':
%             the 4200A, only after the spec table
%   fpSetV    SET bias [V] (default 1.20)
%   fpVList   RESET attempt |V| levels [V] (default 0.96:0.02:1.08)
%   fpNPer    attempts per level (default 10)
%   fpRefRun  optional run folder of an earlier pv run (compared with this one)
%   fpSimV50  sim only: V50 of the stand-in [V] (default 1.02)
%   fpSimW    sim only: w of the stand-in [V] (default 0.015)
%   fpPath    sim only: a folder put first on the path (draft kit files)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('fpMode', 'var'); fpMode = 'sim'; end
if ~exist('fpSetV', 'var'); fpSetV = 1.20; end
if ~exist('fpVList', 'var'); fpVList = 0.96:0.02:1.08; end
if ~exist('fpNPer', 'var'); fpNPer = 10; end
if ~exist('fpRefRun', 'var'); fpRefRun = ''; end
if ~exist('fpSimV50', 'var'); fpSimV50 = 1.02; end
if ~exist('fpSimW', 'var'); fpSimW = 0.015; end
if ~exist('fpPath', 'var'); fpPath = ''; end
assert(any(strcmp(fpMode, {'sim', 'real'})), 'pbit_r4c5_finepv:Mode', 'fpMode must be ''sim'' or ''real''.');
assert(isempty(fpPath) || (strcmp(fpMode, 'sim') && isfolder(fpPath)), 'pbit_r4c5_finepv:Path', ...
       'fpPath is an existing folder and only allowed in sim mode.');
assert(isempty(fpRefRun) || isfolder(fpRefRun), 'pbit_r4c5_finepv:Ref', 'fpRefRun must be a folder.');
if ~isempty(fpPath); addpath(fpPath, '-begin'); end
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
plan = pbit_r4c5_plans('pv', struct('set_V', fpSetV, 'v_list', fpVList, 'n_per', fpNPer));
fprintf('FINEPV mode %s, set_V %+.3f V, |V| %s, %d per level, start %s\n', fpMode, fpSetV, ...
        mat2str(round(fpVList, 3)), fpNPer, char(datetime('now')));
fprintf('FINEPV plan: ceiling %.2f V, budget %d s, %d phases; kit %s\n', plan.ceiling_V, plan.budget_s, ...
        numel(plan.phases), which('pbit_r4c5_plans'));
% Simulator stand-in (sim only): the stage 3 model with V50 / w of the
% expected fine curve.
bip = struct('polarity', -1, 'R_low_Ohm', 28, 'ratio', 1.6, 'V50_V', fpSimV50, 'W_V', fpSimW, ...
             'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
             'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
             'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
             'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 61);
if strcmp(fpMode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_finepv:Locked', 'instrument lock present: %s', lockFile);
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
else
    fprintf('FINEPV sim stand-in: %s\n', jsonencode(bip));
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, bip);
end
fprintf('RESULT finepv status=%s\n', out.status);
fprintf('RESULT finepv reason=%s\n', out.reason);
fprintf('RESULT finepv run_dir=%s\n', out.run_dir);
fprintf('RESULT finepv dataset_dir=%s\n', out.dataset_dir);
summ = {};
W = [];
if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
    oDir = out.dataset_dir;
    if isempty(oDir)                                       % never into data/raw
        oDir = fullfile(S, 'hw', sprintf('fp_%s_%s', fpMode, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    end
    ttl = sprintf('018S R4C5 fine pv, SET %+.2f V (%s)', fpSetV, fpMode);
    try
        wo = struct('kind', 'pv', 'title', ttl);
        if ~isempty(fpRefRun)
            wo.pv_ref = pbit_write_report(fpRefRun, '', struct('kind', 'pv'));
        end
        W = pbit_write_report(out.run_dir, oDir, wo);
        for j = 1:numel(W.lines)
            fprintf('WR %s\n', W.lines{j});
        end
    catch ex
        fprintf('WR failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
    fprintf('RESULT finepv report_dir=%s\n', oDir);
    if exist(fullfile(oDir, 'write_holds.csv'), 'file') == 2
        try
            L = local_split(fullfile(oDir, 'write_holds.csv'));
            for j = 1:numel(L)
                fprintf('FP %s\n', L{j});
            end
            summ = [summ, L(startsWith(L, 'halves') | startsWith(L, 'R_pre'))];
        catch ex
            fprintf('FP failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
end
if ~isempty(W)
    F = W.pv.fit;
    summ{end + 1} = sprintf('fine pv: V50 %.4f V (%.4f..%.4f), w %.3g V, %s, %d attempts', F.V50, F.V50_lo, ...
                            F.V50_hi, F.w, F.side, height(W.holds(W.holds.bias_V < 0, :)));
    summ{end + 1} = sprintf('ising calibration proposal: V50_V %.4f, w_V %.4f (w floored at 0.010 V)', F.V50, ...
                            max(F.w, 0.010));
    if ~isempty(fieldnames(W.pv.compare))
        C = W.pv.compare;
        summ{end + 1} = sprintf('fine pv vs ref: dV50 %+.3f V (common w: %+.3f V), p1 %.3g, p %.3g, shifted %d', ...
                                C.dV50, C.dV50_common, C.p1, C.p, C.shifted);
    end
end
if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
    fprintf('FINEPV ended on a kit stop or an error (status %s: %s).\n', out.status, out.reason);
    summ{end + 1} = sprintf('STOP: status %s, %s', out.status, out.reason);
elseif ~strcmp(out.reason, goal)
    summ{end + 1} = sprintf('NOTE not every goal reached: %s', out.reason);
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('FINEPV end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

function L = local_split(csvFile)
% Drift and state checks of a pv run from write_holds.csv: P per level and a
% logistic fit in the first and the second half of the attempts, and P per
% level for R_pre (the read after the SET hold) below / above its median.
T = readtable(csvFile);
a = T(T.bias_V < 0, :);
sw = a.ratio > 1.15;
v = round(abs(a.bias_V), 3);
uv = unique(v).';
n = height(a);
h1 = (1:n).' <= floor(n / 2);
rm = median(a.R_pre_Ohm);
lo = a.R_pre_Ohm <= rm;
[c1, w1] = local_fit(v(h1), sw(h1));
[c2, w2] = local_fit(v(~h1), sw(~h1));
[c3, w3] = local_fit(v(lo), sw(lo));
[c4, w4] = local_fit(v(~lo), sw(~lo));
L = {};
L{end + 1} = sprintf('halves (first | second half of the attempts) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     local_rows(uv, v, sw, h1), c1, c2, w1, w2);
L{end + 1} = sprintf('R_pre split at its median %.2f Ohm (low | high) P per |V|: %s; fits V50 %.4f / %.4f V, w %.3g / %.3g V', ...
                     rm, local_rows(uv, v, sw, lo), c3, c4, w3, w4);
L{end + 1} = sprintf('R_pre: median %.2f, quartiles %.2f / %.2f, range %.2f..%.2f Ohm; fraction above 60 Ohm %.2f', ...
                     rm, prctile(a.R_pre_Ohm, 25), prctile(a.R_pre_Ohm, 75), min(a.R_pre_Ohm), max(a.R_pre_Ohm), ...
                     mean(a.R_pre_Ohm > 60));
end

function s = local_rows(uv, v, sw, g)
% "level: k/n | k/n" of the group g and of the rest, per level.
parts = cell(1, numel(uv));
for k = 1:numel(uv)
    s1 = g & v == uv(k);
    s2 = ~g & v == uv(k);
    parts{k} = sprintf('%.3f: %d/%d | %d/%d', uv(k), sum(sw(s1)), sum(s1), sum(sw(s2)), sum(s2));
end
s = strjoin(parts, '; ');
end

function [c, w] = local_fit(v, y)
% Logistic maximum likelihood fit P = 1 / (1 + exp(-(v - c) / w)), w >= 2 mV;
% NaN when there are fewer than 4 attempts or no spread of v.
c = NaN;
w = NaN;
if numel(v) < 4 || numel(unique(v)) < 2; return; end
nll = @(p) local_nll(p, v, y);
p0 = [median(v), log(0.02)];
p = fminsearch(nll, p0, optimset('Display', 'off', 'MaxFunEvals', 2000, 'MaxIter', 2000));
c = p(1);
w = max(exp(p(2)), 0.002);
end

function f = local_nll(p, v, y)
w = max(exp(p(2)), 0.002);
z = (v - p(1)) / w;
lp = -log1p(exp(-z));                 % log P
lq = -log1p(exp(z));                  % log (1 - P)
lp(z < -30) = z(z < -30);
lq(z > 30) = -z(z > 30);
f = -sum(y .* lp + (1 - y) .* lq);
end
