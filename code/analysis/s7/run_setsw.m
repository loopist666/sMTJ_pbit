% RUN_SETSW  Driver for s7_setsw on the four finished Stage 7 runs.
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
R = 'C:\Agent_assist_project\4200_agent_assisted_testing\users\zhengliang_lin\data\raw\';
addpath(fullfile(S, 'ana', 's7'));
tg = {'7d', '7c', '7b', '7a'};
pf = {'2026-12-09_040231', '2026-12-09_041358', '2026-12-09_042642', '2026-12-09_043242'};
runs = struct('tag', {}, 'raw', {}, 'holds', {});
for k = 1:numel(tg)
    runs(k).tag = tg{k};
    runs(k).raw = [R, pf{k}, '_device_018S_R4C5_pbit_pbit_test'];
    runs(k).holds = fullfile(S, 'hw', 's7_out', ['real_', tg{k}, '_20261209_040154'], 's7_holds.csv');
end
E = s7_setsw(runs, fullfile(S, 'ana', 's7', 'xsw'));
save(fullfile(S, 'ana', 's7', 'xsw', 's7_setsw.mat'), 'E');
