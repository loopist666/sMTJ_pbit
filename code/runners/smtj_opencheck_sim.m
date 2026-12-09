% smtj_opencheck_sim.m -- rehearsal of smtj_opencheck on the kit simulator.
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
addpath(fullfile(S, 'hw'));
out = smtj_opencheck('sim');
disp(struct2table(out.steps));
smtj_opencheck_plot(out, fullfile(S, 'hw', 'opencheck_sim.png'), 'SIMULATOR rehearsal (not device data)');
cc = checkcode(fullfile(S, 'hw', 'smtj_opencheck.m'), fullfile(S, 'hw', 'smtj_opencheck_plot.m'), '-struct');
n = 0;
for k = 1:numel(cc)
    for j = 1:numel(cc{k})
        fprintf('CC %d line %d: %s\n', k, cc{k}(j).line, cc{k}(j).message);
        n = n + 1;
    end
end
fprintf('CC TOTAL %d\n', n);
