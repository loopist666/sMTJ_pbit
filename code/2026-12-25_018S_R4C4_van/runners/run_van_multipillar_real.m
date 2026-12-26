function run_van_multipillar_real()
% RUN_VAN_MULTIPILLAR_REAL  Post-approval launcher for multi-nanopillar VAN test.
%   Checks checkcode == 0, test_dry_run(), and 0 V KXCI instrument connection,
%   executes run_van_multipillar_test('real', struct('quick', false)), and
%   writes multi-nanopillar conductance analysis outputs to results/.

K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';

addpath(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
addpath(fullfile(W, 'code', 'runners'));
addpath(fullfile(W, 'code', 'analysis'));

targets = {
    fullfile(K, 'users', 'zhengliang_lin', 'config', 'device_018S_R4C4_smtj.m'), ...
    fullfile(W, 'code', 'runners', 'VanMultiPillarSim.m'), ...
    fullfile(W, 'code', 'runners', 'run_van_multipillar_test.m'), ...
    fullfile(W, 'code', 'analysis', 'van_multipillar_analyze.m'), ...
    fullfile(W, 'code', 'runners', 'run_van_multipillar_real.m')
};
for i = 1:numel(targets)
    cc = checkcode(targets{i});
    if ~isempty(cc)
        for j = 1:numel(cc)
            fprintf('CHECKCODE %s L%d: %s\n', targets{i}, cc(j).line, cc(j).message);
        end
        error('run_van_multipillar_real:CheckcodeFailed', 'checkcode failed on %s', targets{i});
    end
end
fprintf('CHECKCODE_ALL_ZERO=1\n');

okDry = test_dry_run();
fprintf('DRY_RUN_OK=%d\n', okDry);
assert(okDry, 'run_van_multipillar_real:DryRunFailed', 'test_dry_run failed.');

cfg = device_018S_R4C4_smtj();
cfg.mode.simulate_instrument = false;
cfg.mode.dry_run = true;
cfg.mode.require_user_confirmation = false;
okConn = test_instrument_connection(cfg);
fprintf('CONN_CHECK_OK=%d\n', okConn);
assert(okConn, 'run_van_multipillar_real:ConnFailed', 'test_instrument_connection failed.');

out = run_van_multipillar_test('real', struct('quick', false));
fprintf('REAL_RUN_STATUS=%s\n', out.status);
fprintf('REAL_RUN_REASON=%s\n', out.reason);
fprintf('REAL_RUN_DIR=%s\n', out.run_dir);
if isfield(out, 'summary') && isstruct(out.summary)
    disp(out.summary);
end

if ~isempty(out.run_dir) && exist(out.run_dir, 'dir')
    [~, runId] = fileparts(out.run_dir);
    outResDir = fullfile(W, 'results', ['van_multipillar_' runId]);
    ana = van_multipillar_analyze(out.run_dir, struct('out_dir', outResDir, 'plots', true));
    fprintf('ANALYSIS_OUT_DIR=%s (%d files)\n', ana.out_dir, numel(ana.files));
end
end
