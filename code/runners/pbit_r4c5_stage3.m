% pbit_r4c5_stage3.m -- 2026-12-08 Stage 3 of the R4C5 p-bit campaign (spec
% table smtj_r4c5_stage3_spec_table.md). The cell switches bipolar (RESET to
% high R at negative bias, SET to low R at positive bias), so the p-bit of
% this stage is a write p-bit: the probability that a short RESET attempt
% switches the cell up, P(|V|), and how a preconditioning SET bias moves it.
% Chain (PBIT_R4C5_PLANS, compliance 105 mA, reads / contact at -10 mV):
%   cyc    10 x [-1.20 V 10 s, check, +1.00 V 10 s, check]       ceiling 1.20 V
%   mlw    16 x [-1.30 V 10 s, check, V_k 10 s, check], V_k a shuffled
%          +0.90 / +1.00 / +1.10 / +1.20 V                        ceiling 1.30 V
%   pv_a   70 x [SET +0.90 V 5 s, check, RESET attempt V_r 2 s, check],
%          V_r -0.70 .. -1.30 V shuffled (10 per |V|)             ceiling 1.30 V
%   pv_b   the same with SET +1.20 V
%   pv_a2  pv_a again (A-B-A: is a shift of P(|V|) reversible?)
% Stops inside a plan (kit): short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s,
% 50 compliance hits in a row, |I| > 135 mA; the budget ends a plan early; no
% stop on a jump.
% Exploration mode (user 2026-12-08 23:25, looser criteria): the chain stops
% only when a plan ends on a kit stop or an error (status other than
% 'completed', or reason 'stop criterion: ...': short, open, compliance run,
% instrument status, kit abort). A missed goal (e.g. the budget), cyc yields
% below 0.7 and an mlw RESET yield below 0.7 are printed as NOTE lines and the
% next plan runs. Loose labels in the SUMMARY: pv curve usable / extrapolated /
% not usable; pv shift and mlw amplitude effect clear (p < 0.01), hint
% (p < 0.05) or none.
%
% Variables read from the caller workspace (set them before run()):
%   s3Mode     'sim' (default): PbitSimDevice stand-in, temporary folders, no
%              hardware; 'real': the 4200A, only after the user's approval
%   s3Steps    subset of {'cyc', 'mlw', 'pv_a', 'pv_b', 'pv_a2'} (default all)
%   s3SimOpts  sim only: struct of PbitSimDevice fields that override the
%              stand-in in every step (default none; rehearses the chain)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
if ~exist('s3Mode', 'var'); s3Mode = 'sim'; end
if ~exist('s3Steps', 'var'); s3Steps = {'cyc', 'mlw', 'pv_a', 'pv_b', 'pv_a2'}; end
if ~exist('s3SimOpts', 'var'); s3SimOpts = struct(); end
assert(any(strcmp(s3Mode, {'sim', 'real'})), 'pbit_r4c5_stage3:Mode', 's3Mode must be ''sim'' or ''real''.');
assert(isstruct(s3SimOpts) && (strcmp(s3Mode, 'sim') || isempty(fieldnames(s3SimOpts))), ...
       'pbit_r4c5_stage3:SimOpts', 's3SimOpts is a struct and only allowed in sim mode.');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
goal = 'every phase reached its goal';
% Simulator stand-in (sim only; the same model as the rehearsal): cyc fixed
% point about 37 / 68 Ohm, write p-bit V50 0.95 V (1.10 V for pv_b, an
% emulated shift), w 0.08 V.
bip = struct('polarity', -1, 'R_low_Ohm', 28, 'ratio', 1.6, 'V50_V', 0.95, 'W_V', 0.08, ...
             'r0_hz', 5, 'rate_cap_hz', 50, 'freeze_dV', 0.4, 'freeze_w_V', 0.03, ...
             'set_V', 0.45, 'set_rate', 0.1, 'set_state_hz', 5, 'R_min_Ohm', 30, ...
             'drift_V', 0.55, 'drift_rate', 0.02, 'jump_hz', 0.005, 'jump_R_factor', 1.5, ...
             'jump_V50_shift', 0, 'noise_rel', 0.003, 'seed', 31);
st = struct('name', {'cyc', 'mlw', 'pv_a', 'pv_b', 'pv_a2'}, ...
            'plan', {'cyc', 'mlw', 'pv', 'pv', 'pv'}, ...
            'opts', {struct(), struct(), struct('set_V', 0.9), struct('set_V', 1.2), struct('set_V', 0.9)}, ...
            'ref',  {'', '', '', 'pv_a', 'pv_a'}, ...
            'ref2', {'', '', '', '', 'pv_b'}, ...
            'simV50', {0.95, 0.95, 0.95, 1.10, 0.95}, ...
            'seed', {31, 32, 33, 34, 35});
bad = setdiff(s3Steps, {st.name});
assert(isempty(bad), 'pbit_r4c5_stage3:Steps', 'unknown step(s): %s', strjoin(bad, ', '));
fprintf('STAGE3 mode %s, steps %s, start %s\n', s3Mode, strjoin(s3Steps, ' '), char(datetime('now')));
if ~isempty(fieldnames(s3SimOpts))
    fprintf('STAGE3 sim overrides: %s\n', jsonencode(s3SimOpts));
end
Wst = struct();
summ = {};
for k = 1:numel(st)
    q = st(k);
    if ~any(strcmp(q.name, s3Steps)); continue; end
    plan = pbit_r4c5_plans(q.plan, q.opts);
    fprintf('\n==== %s (plan %s): ceiling %.2f V, budget %d s, %d phases, start %s ====\n', q.name, ...
            q.plan, plan.ceiling_V, plan.budget_s, numel(plan.phases), char(datetime('now')));
    if strcmp(s3Mode, 'real')
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_stage3:Locked', 'instrument lock present: %s', lockFile);
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    else
        so = bip;
        so.V50_V = q.simV50;
        so.seed = q.seed;
        fo = fieldnames(s3SimOpts);
        for j = 1:numel(fo)
            so.(fo{j}) = s3SimOpts.(fo{j});
        end
        out = run_pbit_plan(@device_018S_R4C5_pbit, 'sim', plan, 0.105, so);
    end
    fprintf('RESULT %s status=%s\n', q.name, out.status);
    fprintf('RESULT %s reason=%s\n', q.name, out.reason);
    fprintf('RESULT %s run_dir=%s\n', q.name, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', q.name, out.dataset_dir);
    W = [];
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        oDir = out.dataset_dir;
        if isempty(oDir)                                   % never into data/raw
            oDir = fullfile(S, 'hw', sprintf('wr_%s_%s_%s', q.name, s3Mode, char(datetime('now', ...
                   'Format', 'yyyyMMdd_HHmmss'))));
        end
        ttl = sprintf('018S R4C5 %s (%s)', q.name, s3Mode);
        try
            N = pbit_noise_survey(out.run_dir, oDir, struct('title', ttl));
            for j = 1:numel(N.lines)
                fprintf('NS %s %s\n', q.name, N.lines{j});
            end
        catch ex
            fprintf('NS %s failed: %s\n', q.name, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
        try
            wo = struct('kind', q.plan, 'title', ttl);
            if ~isempty(q.ref) && isfield(Wst, q.ref); wo.pv_ref = Wst.(q.ref); end
            W = pbit_write_report(out.run_dir, oDir, wo);
            Wst.(q.name) = W;
            for j = 1:numel(W.lines)
                fprintf('WR %s %s\n', q.name, W.lines{j});
            end
            fprintf('RESULT %s report_dir=%s\n', q.name, oDir);
            if ~isempty(q.ref2) && isfield(Wst, q.ref2)
                W2 = pbit_write_report(out.run_dir, '', struct('kind', 'pv', 'pv_ref', Wst.(q.ref2)));
                fprintf('WR2 %s vs %s: %s\n', q.name, q.ref2, W2.lines{end});
                summ{end + 1} = sprintf('%s vs %s: %s; loose: %s', q.name, q.ref2, W2.lines{end}, ...
                                        local_loose(W2.pv.compare)); %#ok<SAGROW>
            end
        catch ex
            fprintf('WR %s failed: %s\n', q.name, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~isempty(W)
        switch q.plan
            case 'cyc'
                summ{end + 1} = sprintf('cyc: yield RESET %.2f SET %.2f, HRS median %.4g, LRS median %.4g Ohm, window %.3f, separated %d', ...
                    W.cyc.yield_reset, W.cyc.yield_set, W.cyc.hrs.median, W.cyc.lrs.median, W.cyc.window, ...
                    W.cyc.separated); %#ok<SAGROW>
            case 'mlw'
                M = W.mlw;
                summ{end + 1} = sprintf(['mlw: rho %.3f (p %.3g), OLS V %+.3f /V (p %.3g), log R_pre %+.3f ' ...
                    '(p %.3g), separated adjacent pairs %d / %d, RESET up %.2f, SET down %.2f; amplitude ' ...
                    'acts: %s'], M.rho, M.rho_p, M.ols_b(2), M.ols_p(2), M.ols_b(4), M.ols_p(4), ...
                    nnz(~M.adjacent.overlap), height(M.adjacent), M.reset_up, M.set_down, ...
                    local_amp(M)); %#ok<SAGROW>
            case 'pv'
                F = W.pv.fit;
                summ{end + 1} = sprintf('%s: V50 %.3f V (%.3f..%.3f), w %.3g V, %s; loose: %s', q.name, F.V50, ...
                    F.V50_lo, F.V50_hi, F.w, F.side, local_use(F)); %#ok<SAGROW>
                if ~isempty(fieldnames(W.pv.compare))
                    C = W.pv.compare;
                    summ{end + 1} = sprintf(['%s vs %s: dV50 %+.3f V (common w: %+.3f V), p1 %.3g (1 df), ' ...
                        'p %.3g (2 df), shifted %d (test %s); loose: %s'], q.name, q.ref, C.dV50, ...
                        C.dV50_common, C.p1, C.p, C.shifted, C.test, local_loose(C)); %#ok<SAGROW>
                end
        end
    end
    if ~strcmp(out.status, 'completed') || startsWith(out.reason, 'stop criterion')
        fprintf('STAGE3 ends after %s (status %s: %s): kit stop or error; the next plan is not run.\n', ...
                q.name, out.status, out.reason);
        summ{end + 1} = sprintf('STOP after %s: status %s, %s', q.name, out.status, out.reason); %#ok<SAGROW>
        break;
    end
    nt = {};
    if ~strcmp(out.reason, goal)
        nt{end + 1} = sprintf('%s did not reach every goal (%s)', q.name, out.reason); %#ok<SAGROW>
    end
    if isempty(W)
        nt{end + 1} = sprintf('%s has no write analysis', q.name); %#ok<SAGROW>
    elseif strcmp(q.plan, 'cyc') && ~(W.cyc.yield_reset >= 0.7 && W.cyc.yield_set >= 0.7)
        nt{end + 1} = sprintf('cyc yields RESET %.2f / SET %.2f (below 0.7)', W.cyc.yield_reset, ...
                              W.cyc.yield_set); %#ok<SAGROW>
    elseif strcmp(q.plan, 'mlw') && ~(W.mlw.reset_up >= 0.7)
        nt{end + 1} = sprintf('mlw RESET up %.2f at -1.30 V (below 0.7)', W.mlw.reset_up); %#ok<SAGROW>
    end
    for j = 1:numel(nt)
        fprintf('NOTE %s; exploration mode: the chain goes on\n', nt{j});
        summ{end + 1} = ['NOTE ' nt{j}]; %#ok<SAGROW>
    end
end
fprintf('\n');
for j = 1:numel(summ)
    fprintf('SUMMARY %s\n', summ{j});
end
fprintf('STAGE3 end %s\n', char(datetime('now')));
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);

function s = local_use(F)
% Loose usability of a write p-bit curve: a crossing (side fit or steep); a
% V50 outside the scanned 0.70-1.30 V is marked as extrapolated.
if ~any(strcmp(F.side, {'fit', 'steep'}))
    s = 'not usable';
elseif F.V50 >= 0.70 && F.V50 <= 1.30
    s = 'usable';
else
    s = 'usable (V50 extrapolated)';
end
end

function s = local_loose(C)
% Loose label of a pv comparison: p of the main test (1 df when every fit
% crosses, else 2 df), clear below 0.01, hint below 0.05, else none.
if isempty(fieldnames(C))
    s = 'n/a';
    return;
end
if strcmp(C.test, '1 df')
    pp = C.p1;
else
    pp = C.p;
end
if ~isfinite(pp)
    s = 'n/a';
elseif pp < 0.01
    s = sprintf('clear (p %.3g)', pp);
elseif pp < 0.05
    s = sprintf('hint (p %.3g)', pp);
else
    s = sprintf('none (p %.3g)', pp);
end
end

function s = local_amp(M)
% Loose label of the mlw amplitude effect: OLS V coefficient below 0 with
% p below 0.01 (clear) or 0.05 (hint), else none.
b = M.ols_b(2);
pp = M.ols_p(2);
if ~(isfinite(b) && isfinite(pp))
    s = 'n/a';
elseif b < 0 && pp < 0.01
    s = sprintf('clear (p %.3g)', pp);
elseif b < 0 && pp < 0.05
    s = sprintf('hint (p %.3g)', pp);
else
    s = sprintf('none (b %+.3f, p %.3g)', b, pp);
end
end
