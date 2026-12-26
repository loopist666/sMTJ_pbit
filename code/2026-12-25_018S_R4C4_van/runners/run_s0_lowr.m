% run_s0_lowr.m -- Post-edit regression + S0_CONTACT_VERIFY (-10 mV, 1 mA, 10 reads)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
W = 'c:\Users\Local Admin\Downloads\sMTJ_2026_ZhengliangLin';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
addpath(fullfile(W, 'code', 'runners'));
addpath(fullfile(W, 'code', 'analysis'));

fprintf('=== [0] Post-edit checkcode & test_dry_run ===\n');
cc1 = checkcode(which('device_018S_R4C4_smtj'));
cc2 = checkcode(fullfile(W, 'code', 'runners', 'smtj_lr_explore_plans.m'));
cc3 = checkcode(fullfile(W, 'code', 'analysis', 'smtj_multistate_analyze.m'));
fprintf('checkcode: device=%d, plans=%d, analyze=%d\n', numel(cc1), numel(cc2), numel(cc3));
assert(isempty(cc1) && isempty(cc2) && isempty(cc3), 's0_lr:Checkcode', 'checkcode messages must be 0.');

ok_dry = test_dry_run();
assert(logical(ok_dry), 's0_lr:DryRun', 'test_dry_run failed.');

fprintf('\n=== [S0] test_read_only on 018S_R4C4_smtj (-10 mV, 1 mA compliance) ===\n');
cfg = device_018S_R4C4_smtj();
cfg.mode.simulate_instrument       = false;
cfg.mode.dry_run                   = false;
cfg.mode.require_user_confirmation = false;
cfg.safety.max_abs_voltage         = 0.50;  % bounds placeholders; only -0.010 V is applied
assert(abs(cfg.safety.contact_check.voltage - (-0.01)) < 1e-9, 's0_lr:ContactV');
assert(abs(cfg.read.voltage - (-0.01)) < 1e-9, 's0_lr:ReadV');
assert(cfg.read.compliance <= 1e-3 + 1e-12, 's0_lr:ReadComp');

ok_ro = test_read_only(cfg);
fprintf('S0_LR_RO_OK=%d\n', ok_ro);
fprintf('lock_present_after_s0=%d\n', exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);

% Print newest read_only_check CSV summary
L = dir(fullfile(cfg.raw_root, '*_device_018S_R4C4_smtj_read_only_check'));
L = L([L.isdir]);
if ~isempty(L)
    [~, idx] = max([L.datenum]);
    rd = fullfile(cfg.raw_root, L(idx).name);
    fprintf('S0_RUN_DIR=%s\n', rd);
    csvf = fullfile(rd, 'measurement_data.csv');
    if isfile(csvf)
        T = readtable(csvf, 'VariableNamingRule', 'preserve');
        disp(T);
        fprintf('S0_R_MEAN=%.6g, S0_R_MED=%.6g, S0_R_STD=%.6g, S0_CV_PCT=%.4f\n', ...
            mean(T.resistance_Ohm, 'omitnan'), median(T.resistance_Ohm, 'omitnan'), ...
            std(T.resistance_Ohm, 'omitnan'), 100 * std(T.resistance_Ohm, 'omitnan') / mean(T.resistance_Ohm, 'omitnan'));
    end
end
