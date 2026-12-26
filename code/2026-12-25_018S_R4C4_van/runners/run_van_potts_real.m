function run_van_potts_real()
% RUN_VAN_POTTS_REAL  Post-approval adaptive K* Potts launcher for 018S R4C4.
%   Checks checkcode == 0, test_dry_run(), and 0 V KXCI instrument connection,
%   executes run_van_potts_hw('real', struct('quick', false)), and writes
%   van_potts_analyze outputs to results/.

K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';

addpath(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
addpath(fullfile(W, 'code', 'runners'));
addpath(fullfile(W, 'code', 'analysis'));

targets = {
    fullfile(K, 'users', 'zhengliang_lin', 'config', 'device_018S_R4C4_smtj.m'), ...
    fullfile(W, 'code', 'runners', 'VanPottsSim.m'), ...
    fullfile(W, 'code', 'runners', 'run_van_potts_hw.m'), ...
    fullfile(W, 'code', 'analysis', 'van_potts_analyze.m'), ...
    fullfile(W, 'code', 'analysis', 'van_state_benchmark_offline.m'), ...
    fullfile(W, 'code', 'runners', 'run_van_potts_real.m')
};
for i = 1:numel(targets)
    cc = checkcode(targets{i});
    if ~isempty(cc)
        for j = 1:numel(cc)
            fprintf('CHECKCODE %s L%d: %s\n', targets{i}, cc(j).line, cc(j).message);
        end
        error('run_van_potts_real:CheckcodeFailed', 'checkcode failed on %s', targets{i});
    end
end
fprintf('CHECKCODE_ALL_ZERO=1\n');

okDry = test_dry_run();
fprintf('DRY_RUN_OK=%d\n', okDry);
assert(okDry, 'run_van_potts_real:DryRunFailed', 'test_dry_run failed.');

cfg = device_018S_R4C4_smtj();
cfg.mode.simulate_instrument = false;
cfg.mode.dry_run = true;
cfg.mode.require_user_confirmation = false;
okConn = test_instrument_connection(cfg);
fprintf('CONN_CHECK_OK=%d\n', okConn);
assert(okConn, 'run_van_potts_real:ConnFailed', 'test_instrument_connection failed.');

out = run_van_potts_hw('real', struct('quick', false));
fprintf('REAL_RUN_STATUS=%s\n', out.status);
fprintf('REAL_RUN_REASON=%s\n', out.reason);
fprintf('REAL_RUN_DIR=%s\n', out.run_dir);
if isfield(out, 'summary') && isstruct(out.summary)
    disp(out.summary);
end

if ~isempty(out.run_dir) && exist(out.run_dir, 'dir')
    [~, runId] = fileparts(out.run_dir);
    outResDir = fullfile(W, 'results', ['van_potts_' runId]);
    G = van_potts_analyze(out.run_dir, struct('out_dir', outResDir, 'plots', true));
    fprintf('ANALYSIS_OUT_DIR=%s (%d files)\n', G.out_dir, numel(G.files));
end
end
