% smtj_ro.m -- 2026-12-06 pre-run step 4 (spec table section 2):
% test_read_only on 018S R4C4: contact check and 10 reads at -0.01 V, 1 mA.
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
cfg = device_018S_R4C4_smtj();
cfg.mode.simulate_instrument       = false;
cfg.mode.dry_run                   = false;   % reading needs the output on
cfg.mode.require_user_confirmation = false;
fprintf('contact %+.3f V, read %+.3f V, read compliance %.3g A, abort %.3g A, Rmin %.3g Ohm\n', ...
    cfg.safety.contact_check.voltage, cfg.read.voltage, cfg.read.compliance, ...
    cfg.safety.max_abs_current, cfg.safety.min_resistance);
assert(abs(cfg.read.voltage) <= 0.0101 && abs(cfg.safety.contact_check.voltage) <= 0.0101 ...
    && cfg.read.compliance <= 1e-3, 'smtj_ro:Envelope', 'read-only envelope is not -0.01 V / 1 mA');
ok = test_read_only(cfg);
fprintf('SMTJ_RO_OK=%d\n', ok);
fprintf('lock file present after test: %d\n', ...
    exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);
