% pbit_r4c5_survey.m -- 2026-12-08 Stage 1b of the R4C5 p-bit spec table
% (smtj_r4c5_pbit_spec_table.md): 'survey' (holds +-0.05 .. +-0.30 V, 60 s
% each, ceiling 0.30 V), then 'survey_hi' (holds +-0.35 .. +-0.80 V in 0.05 V
% steps and +-0.9 .. +-2.0 V in 0.1 V steps, 30 s each, ceiling 2.00 V). A
% check (contact + read at -10 mV) after each hold; compliance 105 mA.
% Stops: short < 8 Ohm on 3 samples, open > 1 MOhm for 5 s, 50 compliance
% hits in a row, |I| > 135 mA (kit abort), budget. No stop on a resistance
% jump. survey_hi runs only when the survey reached every goal and found no
% p-bit grade RTN (step >= 10 %); with such RTN the next step is a map.
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
cd(K);
setup_paths('zhengliang_lin');
lockFile = fullfile(K, 'data', 'instrument_lock.json');
names = {'survey', 'survey_hi'};
for k = 1:numel(names)
    nm = names{k};
    assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_survey:Locked', 'instrument lock present: %s', lockFile);
    plan = pbit_r4c5_plans(nm);
    fprintf('\n==== %s: ceiling %.2f V, budget %d s, %d phases, start %s ====\n', nm, plan.ceiling_V, ...
            plan.budget_s, numel(plan.phases), char(datetime('now')));
    out = run_pbit_plan(@device_018S_R4C5_pbit, 'real', plan, 0.105);
    fprintf('RESULT %s status=%s\n', nm, out.status);
    fprintf('RESULT %s reason=%s\n', nm, out.reason);
    fprintf('RESULT %s run_dir=%s\n', nm, out.run_dir);
    fprintf('RESULT %s dataset_dir=%s\n', nm, out.dataset_dir);
    nRtn = NaN;
    if ~isempty(out.run_dir) && exist(fullfile(out.run_dir, 'measurement_data.csv'), 'file') == 2
        nsDir = out.dataset_dir;
        if isempty(nsDir); nsDir = fullfile(S, 'hw', ['ns_' nm '_1']); end   % never into data/raw
        try
            N = pbit_noise_survey(out.run_dir, nsDir, struct('title', ['018S R4C5 ' nm ' (real)']));
            for j = 1:numel(N.lines)
                fprintf('NS %s %s\n', nm, N.lines{j});
            end
            nRtn = sum(N.holds.rtn > 0);
        catch ex
            fprintf('NS %s failed: %s\n', nm, getReport(ex, 'extended', 'hyperlinks', 'off'));
        end
    end
    if ~strcmp(out.reason, 'every phase reached its goal')
        fprintf('SURVEY ends after %s (%s); the next plan is not run.\n', nm, out.reason);
        break;
    end
    if k < numel(names) && ~(nRtn == 0)
        fprintf('SURVEY ends after %s: p-bit grade RTN in %g hold(s) (NaN = no analysis); report before survey_hi.\n', ...
                nm, nRtn);
        break;
    end
end
fprintf('lock file present after run: %d\n', exist(lockFile, 'file') == 2);
