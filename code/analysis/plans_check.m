function plans_check(S, K)
% Quick checks of the draft pv options of pbit_r4c5_plans (dev_inst copy).
f = fullfile(S, 'dev', 'pbit_r4c5_plans_dev.m');
r = checkcode(f, '-id');
for k = 1:numel(r)
    fprintf('%d %s %s\n', r(k).line, r(k).id, r(k).message);
end
fprintf('CC %d\n', numel(r));
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(S, 'dev_inst'), '-begin');
disp(which('pbit_r4c5_plans'));
p = pbit_r4c5_plans('pv', struct('set_V', 1.2));
v = cellfun(@local_v, p.phases);
fprintf('default: %d phases, ceiling %.2f, budget %d, levels %s, first 7 %s\n', numel(p.phases), ...
        p.ceiling_V, p.budget_s, mat2str(unique(v(v < 0))), mat2str(v(find(v < 0, 7))));
p2 = pbit_r4c5_plans('pv', struct('set_V', 1.2, 'v_list', 0.96:0.02:1.08, 'n_per', 10));
v2 = cellfun(@local_v, p2.phases);
fprintf('fine: %d phases, ceiling %.2f, budget %d, levels %s, first 7 %s\n', numel(p2.phases), ...
        p2.ceiling_V, p2.budget_s, mat2str(unique(v2(v2 < 0))), mat2str(v2(find(v2 < 0, 7))));
fprintf('fine: SET holds %d at %s\n', nnz(v2 > 0), mat2str(unique(v2(v2 > 0))));
bad = {{'pv', struct('set_V', 1.2, 'v_list', [1 1.1])}, {'pv', struct('set_V', 1.2, 'n_per', 3)}, ...
       {'cyc', struct('v_list', [1 1.1 1.2])}, {'pv', struct('set_V', 1.2, 'v_list', [1 1.0001 1.1])}, ...
       {'pv', struct('set_V', 1.2, 'v_list', [1 1.1 1.6])}, {'ising', struct('V50_V', 1, 'w_V', 0.02, 'n_per', 5)}};
for k = 1:numel(bad)
    try
        pbit_r4c5_plans(bad{k}{1}, bad{k}{2});
        fprintf('BAD %d accepted\n', k);
    catch e
        fprintf('refused %d: %s\n', k, e.identifier);
    end
end
p3 = pbit_r4c5_plans('pv', struct('set_V', 1.2, 'v_list', [1.3 1.4 1.5], 'n_per', 4));
fprintf('ceil3 %.2f, phases %d\n', p3.ceiling_V, numel(p3.phases));
end

function v = local_v(q)
v = NaN;
if strcmp(q.type, 'hold'); v = q.V_V; end
end
