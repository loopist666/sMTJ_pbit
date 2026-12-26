function out = run_lr_stage(stageName, R0_ohm, extraOpts)
%RUN_LR_STAGE  Execute one low-R exploration stage ('s1_baseline', 's2a_sweep_low', ...) on 4200A.
if nargin < 3 || isempty(extraOpts); extraOpts = struct(); end
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(W, 'code', 'runners'));
addpath(fullfile(W, 'code', 'analysis'));

pOpts = extraOpts;
pOpts.R0_ohm = R0_ohm;
pOpts.quick  = false;   % NEVER quick in real mode (gemini.md 3.1)

plan = smtj_lr_explore_plans(stageName, pOpts);

% Sim-First check with exact R0_ohm parameters before real execution
fprintf('=== Sim-First check for %s (R0 = %.3f Ohm) ===\n', stageName, R0_ohm);
gSim = 1 / max(R0_ohm, 10) / 0.6;
simOv = struct('G_active_S', gSim, 'G_quiet_S', gSim, 'S0', 0);
outSim = run_smtj(@device_018S_R4C4_smtj, 'sim', plan, simOv, ...
    struct('analyzer', 'smtj_multistate_analyze', 'file', false));
assert(strcmp(outSim.status, 'completed') && strcmp(outSim.verdict, 'pass'), ...
    'run_lr_stage:SimFailed', 'Sim precheck failed for %s: %s', stageName, outSim.reason);

fprintf('\n=== Real 4200A execution for %s ===\n', stageName);
out = run_smtj(@device_018S_R4C4_smtj, 'real', plan, struct(), ...
    struct('analyzer', 'smtj_multistate_analyze', 'label', 'lr_explore'));

% Also copy summary & plots into active workspace results/<stage>_<runId>/
if ~isempty(out.run_dir) && isfolder(out.run_dir)
    [~, rid] = fileparts(out.run_dir);
    wRes = fullfile(W, 'results', [stageName '_' rid]);
    smtj_multistate_analyze(out.run_dir, struct('out_dir', wRes, 'plots', true));
    % Also run standard smtj_analyze (check + holds) into wRes/std_kit
    try
        smtj_analyze(out.run_dir, struct('out_dir', fullfile(wRes, 'std_kit'), ...
            'sections', {{'check', 'holds'}}, 'plots', true));
    catch
    end
    fprintf('WORKSPACE_RESULTS_DIR=%s\n', wRes);
end
fprintf('STAGE_STATUS=%s | VERDICT=%s | REASON=%s\n', out.status, out.verdict, out.reason);
fprintf('lock_present_after_stage=%d\n', exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);
end
