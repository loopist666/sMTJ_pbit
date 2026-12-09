% smtj_opencheck_real.m -- 2026-12-06 user request 21:11: raise the bias at
% 1 mA compliance to confirm whether 018S R4C4 is open (|V| <= 1 V).
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
addpath(fullfile(S, 'hw'));
out = smtj_opencheck('real');
disp(struct2table(out.steps));
save(fullfile(S, 'hw', 'opencheck_real_out.mat'), 'out');
fprintf('OPENCHECK run dir: %s\n', out.run_dir);
fprintf('lock file present after run: %d\n', exist(fullfile(K, 'data', 'instrument_lock.json'), 'file') == 2);
smtj_opencheck_plot(out, fullfile(S, 'hw', 'opencheck_real.png'), ...
    sprintf('018S R4C4 open check (device data), compliance 1 mA, %s', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'))));
