% smtj_conn.m -- 2026-12-06 pre-run step 3 (spec table section 2):
% KXCI connection test, 0 V only, reset and every output off.
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
disp(which('test_instrument_connection', '-all'));
disp(which('test_read_only', '-all'));
cfg = device_018S_R4C4_smtj();
cfg.mode.simulate_instrument       = false;
cfg.mode.dry_run                   = true;    % 0 V only, never an output on
cfg.mode.require_user_confirmation = false;
ok = test_instrument_connection(cfg);
fprintf('SMTJ_CONN_OK=%d\n', ok);
fprintf('lock file present after test: %d\n', ...
    exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);
