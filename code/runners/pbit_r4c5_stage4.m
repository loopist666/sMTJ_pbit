% pbit_r4c5_stage4.m -- Stage 4 of the R4C5 p-bit campaign (spec table
% smtj_r4c5_stage4_spec_table.md): a time-multiplexed Ising network on the one
% cell. Every spin update is a SET hold (+set_V), a check, a RESET attempt at
% |V| = V50 + 2 beta w I_i (I_i = h_i + sum_j J_ij m_j, the field of the other
% spins as last written by this cell, clipped to [v_lo, v_hi]) and a check;
% the spin is +1 when the attempt switched the cell up (R_post / R_pre > 1.15).
% Plan PBIT_R4C5_PLANS('ising') (compliance 105 mA, reads / contact at -10 mV):
%   'aba'  check, F1 (J = [0 1; 1 0]), check, AF (J = -F), check, F2 (= F1),
%          check; 40 sweeps a block (240 updates, about 38 min)
%   'f' / 'af' one block; 'and3' the 3-spin AND gate (h = [1 1 -2])
% Stops inside the plan (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for
% 5 s, 50 compliance hits in a row, |I| > 135 mA; the budget ends it early; no
% stop on a jump.
% Exploration mode (user 2026-12-08 23:25): loose labels only. Per block the
% measured state law is compared with Boltzmann, with the law of the
% calibration and with the law of the in-situ P(|V|) (tvd against a simulated
% baseline: match / near / off); F1 vs AF with the right signs and the
% batch-means |z| of d<m1 m2> >= 2.58 = the network acts; F1 vs F2 with |z| <
% 2.58 = reproducible (the G test of the thinned states is printed too, but it
% ignores the autocorrelation of the chain).
%
% Variables read from the caller workspace (set them before run()):
%   s4Mode     'sim' (default): PbitSimDevice stand-in, temporary folders, no
%              hardware; 'real': the 4200A, only after the spec table
%   s4V50      V50 of the write p-bit, |V| of the RESET attempt [V] (required)
%   s4W        its width w [V] (required)
%   s4Opts     other PBIT_R4C5_PLANS('ising') options (default none)
%   s4SimOpts  sim only: PbitSimDevice fields over the stand-in (default: the
%              stand-in matched to s4V50 / s4W)
%   s4Path     sim only: a folder put first on the path (draft kit files)
%   s4PvRef    optional run folder of a pv plan; the in-situ P(|V|) of this run
%              is compared with it
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('s4Mode', 'var'); s4Mode = 'sim'; end
if ~exist('s4Opts', 'var'); s4Opts = struct(); end
if ~exist('s4SimOpts', 'var'); s4SimOpts = struct(); end
if ~exist('s4Path', 'var'); s4Path = ''; end
if ~exist('s4PvRef', 'var'); s4PvRef = ''; end
assert(any(strcmp(s4Mode, {'sim', 'real'})), 'pbit_r4c5_stage4:Mode', 's4Mode must be ''sim'' or ''real''.');
assert(exist('s4V50', 'var') == 1 && exist('s4W', 'var') == 1, 'pbit_r4c5_stage4:Calibration', ...
       'set s4V50 and s4W (the write p-bit calibration) first.');
assert(isstruct(s4Opts) && ~isfield(s4Opts, 'V50_V') && ~isfield(s4Opts, 'w_V'), 'pbit_r4c5_stage4:Opts', ...
       's4Opts is a struct without V50_V / w_V (use s4V50 / s4W).');
assert(isstruct(s4SimOpts) && (strcmp(s4Mode, 'sim') || isempty(fieldnames(s4SimOpts))), ...
       'pbit_r4c5_stage4:SimOpts', 's4SimOpts is a struct and only allowed in sim mode.');
assert(isempty(s4Path) || (strcmp(s4Mode, 'sim') && isfolder(s4Path)), 'pbit_r4c5_stage4:Path', ...
       's4Path is an existing folder and only allowed in sim mode.');
if ~isempty(s4Path); addpath(s4Path, '-begin'); end
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
o = s4Opts;
o.V50_V = s4V50;
o.w_V = s4W;
plan = pbit_r4c5_plans('ising', o);
est = sum(cellfun(@local_updates, plan.phases));
fprintf('STAGE4 mode %s, V50 %.4f V, w %.4g V, options %s, start %s\n', s4Mode, s4V50, s4W, ...
        jsonencode(s4Opts), char(datetime('now')));
fprintf('STAGE4 plan: ceiling %.2f V, budget %d s, seed %d, %d phases, %d updates planned\n', ...
        plan.ceiling_V, plan.budget_s, plan.seed, numel(plan.phases), est);
fprintf('STAGE4 kit: %s | %s | %s | %s\n', which('run_pbit_test'), which('run_pbit_plan'), ...
        which('pbit_r4c5_plans'), which('pbit_gibbs_report'));
% Simulator stand-in (sim only): the stage 3 model (bipolar write p-bit, rare
% jumps) with its V50 / w set to the calibration handed to the plan.
bip = struct('polarity', -1, 'R_low_Ohm', 28, 'ratio', 1.6, 'V50_V', s4V50, 'W_V', s4W, ...
             'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
             'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
             'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
             'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 41);
if strcmp(s4Mode, 'real')
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage4:Locked', 'instrument lock present: %s', lockFile);
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
else
    so = bip;
    fo = fieldnames(s4SimOpts);
    for j = 1:numel(fo)
        so.(fo{j}) = s4SimOpts.(fo{j});
    end
    fprintf('STAGE4 sim stand-in: %s\n', jsonencode(so));
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, so);
end
fprintf('RESULT ising status=%s\n', out.status);
fprintf('RESULT ising reason=%s\n', out.reason);
fprintf('RESULT ising run_dir=%s\n', out.run_dir);
fprintf('RESULT ising dataset_dir=%s\n', out.dataset_dir);
summ = {};
G = [];
W = [];
if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'pbit_gibbs.csv'), 'file') == 2
    oDir = out.dataset_dir;
    if isempty(oDir)                                       % never into data/raw
        oDir = fullfile(S, 'hw', sprintf('gb_%s_%s', s4Mode, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    end
    ttl = sprintf('018S R4C5 ising %s (%s)', char(string(local_get(s4Opts, 'problem', 'aba'))), s4Mode);
    try
        G = pbit_gibbs_report(out.run_dir, oDir, struct('title', ttl));
        for j = 1:numel(G.lines)
            fprintf('GB %s\n', G.lines{j});
        end
    catch ex
        fprintf('GB failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
    try
        wo = struct('kind', 'pv', 'title', ttl, 'pv_attempts', 'after_set');   % pre-RESET holds are not attempts
        if ~isempty(s4PvRef)
            wo.pv_ref = pbit_write_report(s4PvRef, '', struct('kind', 'pv'));
        end
        W = pbit_write_report(out.run_dir, oDir, wo);
        for j = 1:numel(W.lines)
            fprintf('WR %s\n', W.lines{j});
        end
    catch ex
        fprintf('WR failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
    fprintf('RESULT ising report_dir=%s\n', oDir);
end
if ~isempty(G)
    for b = 1:numel(G.blocks)
        summ{end + 1} = local_block_txt(G.blocks(b)); %#ok<SAGROW>
    end
    nm = arrayfun(@(q) q.name, G.blocks, 'UniformOutput', false);
    if all(ismember({'F1', 'AF'}, nm))
        [~, txt, z] = local_pair(G, 'F1', 'AF');
        mF = G.blocks(strcmp(nm, 'F1')).mm_mean(1);
        mA = G.blocks(strcmp(nm, 'AF')).mm_mean(1);
        acts = mF > 0 && mA < 0 && abs(z(1)) >= 2.58;
        summ{end + 1} = sprintf('F1 vs AF: %s; <m1 m2> %+.3f / %+.3f; loose: network acts %d (signs, |z| >= 2.58)', ...
                                txt, mF, mA, acts);
    end
    if all(ismember({'F1', 'F2'}, nm))
        [~, txt, z] = local_pair(G, 'F1', 'F2');
        rep = all(isfinite(z)) && all(abs(z) < 2.58);
        summ{end + 1} = sprintf('F1 vs F2: %s; loose: reproducible %d (|z| < 2.58; the G test ignores the autocorrelation)', ...
                                txt, rep);
    end
end
if ~isempty(W)
    F = W.pv.fit;
    summ{end + 1} = sprintf('in-situ P(|V|) of the attempts: V50 %.3f V (%.3f..%.3f), w %.3g V, %s (calibration %.3f / %.3g V)', ...
                            F.V50, F.V50_lo, F.V50_hi, F.w, F.side, s4V50, s4W);
    if ~isempty(fieldnames(W.pv.compare))
        C = W.pv.compare;
        summ{end + 1} = sprintf('in-situ vs pv ref: dV50 %+.3f V (common w: %+.3f V), p1 %.3g, p %.3g, shifted %d (test %s)', ...
                                C.dV50, C.dV50_common, C.p1, C.p, C.shifted, C.test);
    end
end
if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
    fprintf('STAGE4 ended on a kit stop or an error (status %s: %s).\n', out.status, out.reason);
    summ{end + 1} = sprintf('STOP: status %s, %s', out.status, out.reason);
elseif ~strcmp(out.reason, goal)
    fprintf('NOTE the plan did not reach every goal (%s)\n', out.reason);
    summ{end + 1} = sprintf('NOTE not every goal reached: %s', out.reason);
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE4 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

function v = local_get(s, f, default)
v = default;
if isstruct(s) && isfield(s, f); v = s.(f); end
end

function n = local_updates(q)
% Planned spin updates of a phase (0 unless it is a gibbs phase).
n = 0;
if strcmp(q.type, 'gibbs'); n = q.n_sweeps * size(q.J, 1); end
end

function [lab, txt, z] = local_pair(G, a, b)
% Label, text and batch-means z of d<m_i m_j> of the pair of blocks a and b
% (either order). z is 0 where both blocks have the same <m_i m_j> and no
% spread, NaN when there is no such pair.
lab = '';
z = NaN;
txt = sprintf('no pair %s / %s', a, b);
if isempty(G.pairs); return; end
pa = {G.pairs.a};
pb = {G.pairs.b};
pr = G.pairs((strcmp(pa, a) & strcmp(pb, b)) | (strcmp(pa, b) & strcmp(pb, a)));
if ~isscalar(pr); return; end
lab = pr.label;
z = pr.z;
z(isnan(z) & pr.dmm == 0) = 0;
zt = strjoin(arrayfun(@(v) sprintf('%+.2f', v), z, 'UniformOutput', false), ' ');
txt = sprintf('G %.1f, df %d, p %.3g, %s; batch-means z of d<mm> %s', pr.G, pr.df, pr.p, pr.label, zt);
end

function s = local_block_txt(q)
% One SUMMARY line of a block: updates, the weight of the ground states
% (measured / Boltzmann), <m_i m_j> and the three tvd labels.
nc = 2 ^ q.n;
M = 2 * (dec2bin(0:nc - 1, q.n) == '1') - 1;   % rows: codes 0..nc-1, spin 1 the last column
M = fliplr(M);                                 % spin 1 first (the lowest bit)
E = -0.5 * sum((M * q.J) .* M, 2) - M * q.h(:);
gs = abs(E - min(E)) < 1e-9;
mm = arrayfun(@(k) sprintf('<m%d m%d> %+.3f +- %.3f (B %+.3f, cal %+.3f)', q.pairs(k, 1), q.pairs(k, 2), ...
              q.mm_mean(k), q.mm_se(k), q.mm_B(k), q.mm_cal(k)), 1:size(q.pairs, 1), 'UniformOutput', false);
s = sprintf(['%s: %d updates (%d valid, %d clipped), %d sweeps; P(ground) %.3f (B %.3f, cal %.3f, eff %.3f); ' ...
             '%s; tvd B %.3f (base95 %.3f) %s, cal %.3f (%.3f) %s, eff %.3f (%.3f) %s'], q.name, q.N, ...
            q.n_valid, q.n_clipped, q.sweeps_done, sum(q.P_emp(gs)), sum(q.P_B(gs)), sum(q.P_cal(gs)), ...
            sum(q.P_eff(gs)), strjoin(mm, ', '), q.tvd_B, q.b95_B, q.lab_B, q.tvd_cal, q.b95_cal, q.lab_cal, ...
            q.tvd_eff, q.b95_eff, q.lab_eff);
end
