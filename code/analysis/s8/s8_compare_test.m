function s8_compare_test()
%S8_COMPARE_TEST  Synthetic check of S8_COMPARE (labels, pooled fit, plot).
Vlist = [0.90:0.02:1.20, 1.25, 1.30];
out = fullfile(fileparts(mfilename('fullpath')), 'cmp_test_out');
specs = {'t1', 1.10, 0.03, 18, 11; 't2', 1.10, 0.03, 18, 12; 't3', 1.18, 0.03, 18, 13; 't4', 2.00, 0.03, 18, 14};
As = cell(size(specs, 1), 1);
for r = 1:size(specs, 1)
    As{r} = local_fake(specs{r, 1}, specs{r, 2}, specs{r, 3}, specs{r, 4}, specs{r, 5}, Vlist);
end
C = s8_compare(As(1:3), out);
fprintf('%s\n', C.lines{:});
fprintf('PNG %s exists %d\n', C.png, exist(C.png, 'file') == 2);
fprintf('CHECK t1-t2 label %s\n', C.pairs.label(1));
fprintf('CHECK t1-t3 shifted %d\n', C.pairs.label(2) == "shifted");
C2 = s8_compare(As([1 4]), '');
fprintf('%s\n', C2.lines{:});
fprintf('CHECK t1-t4 label %s\n', C2.pairs.label(1));
C3 = s8_compare(As(1), '');
fprintf('CHECK single: %s\n', C3.lines{end});
end

function A = local_fake(tag, V50, w, n, seed, Vlist)
rs = RandStream('mt19937ar', 'Seed', seed);
u = rand(rs, n, 1);
v = V50 + w * log(u ./ (1 - u));
V_rd = NaN(n, 1);
V_last = repmat(Vlist(end), n, 1);
curves = cell(n, 1);
for i = 1:n
    k = find(Vlist >= v(i) - 1e-12, 1);
    q = ones(numel(Vlist), 1);
    if ~isempty(k)
        V_rd(i) = Vlist(k);
        q(k:end) = 0.6;
    end
    curves{i} = [Vlist(:), q];
end
V_abr = V_rd;
V_abr(rand(rs, n, 1) > 0.3) = NaN;
R0 = 100 + 5 * randn(rs, n, 1);
Ct = table((1:n).', V_rd, V_abr, V_last, R0, repmat(numel(Vlist), n, 1), 'VariableNames', ...
           {'cyc', 'V_rd', 'V_abr', 'V_last', 'R0', 'n_steps'});
A = struct('tag', tag, 'Vlist', Vlist, 'f_rd', 0.65, 'C', Ct, 'Frd', s8_fit(V_rd, V_last, Vlist, 200, 81), ...
           'curves', {curves});
end
