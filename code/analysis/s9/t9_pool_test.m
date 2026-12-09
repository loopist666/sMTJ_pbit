% T9_POOL_TEST  Synthetic check of s9_stats / s9_pool (no instrument, no kit).
% Expected Fisher p: 7a protocol A 3/4 vs B+C+D 1/12 -> 0.0269;
% RESET stair 3/8 vs fast 1/8 -> 0.569; SET stair 4/8 vs ramp 0/8 -> 0.0769.
here = fileparts(mfilename('fullpath'));
addpath(here);
types = ['D', repmat('A', 1, 4), repmat('B', 1, 4), repmat('C', 1, 4), repmat('D', 1, 4)];
n = numel(types);
abr = [0, 1 1 1 0, 1 0 0 0, 0 0 0 0, 0 0 0 0];
As = cell(1, 2);
for r = 1:2
    rng(10 + r);
    cyc = (1:n).';
    blk = [0; ones(n - 1, 1)];
    nm = {'cyc', 'blk', 'R_start', 'R_rst1', 'R_rstN', 'R_rfb', 'V_ron', 'n_rup', 'rh0_drift', 'R0', 'n_set', ...
          'V_last', 'dip1', 'q_min', 'reb', 'V_rd', 'j_rd', 'k_rd', 'V_abr', 'j_abr', 'k_abr', 't_sw', 'jump_pct', ...
          'abr_Rpre', 'abr_Rpost', 'n_abr', 'R_end', 'rh1_drift', 'R_fin', 'Imax_mA'};
    C = array2table([cyc, NaN(n, numel(nm) - 1)], 'VariableNames', nm);
    C.blk = blk;
    C.type = string(types(:));
    C.rkind = strings(n, 1);
    C.skind = strings(n, 1);
    C.R_start = 60 + 5 * rand(n, 1);
    C.R_rstN = 95 + 10 * rand(n, 1);
    C.R0 = 100 + 10 * rand(n, 1);
    C.dip1 = 0.78 + 0.05 * rand(n, 1);
    C.q_min = C.dip1 - 0.01;
    C.reb = 1.05 + 0.1 * rand(n, 1);
    C.reb(3) = NaN;
    C.V_rd = 1.10 + 0.08 * rand(n, 1);
    C.n_abr = abr(:);
    setc = cell(n, 1);
    for i = 1:n
        V = (0.90:0.05:1.30).';
        q = linspace(0.8, 0.45, numel(V)).';
        setc{i} = [V, q, V];
        if abr(i)
            C.j_abr(i) = 6;
            C.V_abr(i) = V(6);
            C.k_abr(i) = 3;
            C.t_sw(i) = 0.5 + rand;
        end
    end
    C.R_end = C.R0 .* 0.45;
    As{r} = struct('tag', sprintf('9t%d', r), 'R_cal', 60 + r, 'C', C, 'setc', {setc}, 'f_rd', 0.65);
end
S1 = s9_stats(As{1}.C, '');
fprintf('%s\n', S1{:});
oDir = fullfile(here, 'pool_test_out');
P = s9_pool(As, oDir);
fprintf('%s\n', P.lines{:});
fprintf('PNG %s exists %d\n', P.png, exist(P.png, 'file') == 2);
fprintf('ROW %d %d\n', size(S1, 1), size(P.lines, 1));
