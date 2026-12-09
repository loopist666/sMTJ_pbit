% pbit_r4c5_small.m -- 2026-12-08 Stage 1a "small" of the R4C5 p-bit spec
% table (smtj_r4c5_pbit_spec_table.md), approved in chat at 18:31: a check,
% then holds at -0.05, +0.05, -0.10, +0.10 V (30 s each) with a contact check
% and a read at -10 mV after each; compliance 105 mA; plan ceiling 0.30 V.
% Stops: short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s, 50 compliance hits
% in a row, |I| > 135 mA (kit abort), budget. No stop on a resistance jump.
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_small:Locked', 'instrument lock present: %s', lockFile);
plan = pbit_r4c5_plans('small');
assert(plan.ceiling_V <= 0.30 + 1e-12, 'pbit_r4c5_small:Ceiling', 'small plan ceiling above 0.30 V');
fprintf('SMALL plan ceiling %.2f V, budget %d s, %d phases\n', plan.ceiling_V, plan.budget_s, numel(plan.phases));
out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
fprintf('RESULT status=%s\n', out.status);
fprintf('RESULT reason=%s\n', out.reason);
fprintf('RESULT run_dir=%s\n', out.run_dir);
fprintf('RESULT dataset_dir=%s\n', out.dataset_dir);
if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
    nsDir = out.dataset_dir;
    if isempty(nsDir); nsDir = fullfile(S, 'hw', 'ns_small_1'); end   % never into data/raw
    try
        N = pbit_noise_survey(out.run_dir, nsDir, struct('title', '018S R4C5 small (real)'));
        fprintf('NS %s\n', N.lines{:});
        fprintf('NS files in %s\n', nsDir);
    catch ex
        fprintf('NS failed: %s\n', getReport(ex, 'extended', 'hyperlinks', 'off'));
    end
end
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);
