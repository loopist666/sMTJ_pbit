% c11cfg_v2.m -- Stage 11 settings after the stage 10 result (spec table
% smtj_r4c5_stage11_spec_table.md, section 7a). The ramp V_rd of the low state
% crept up to +1.06 .. +1.14 V at the end of 10a2 (LRS still ~35-37 Ohm), so
% the test grid is moved up (0.60 and 0.85 V out, 1.15 and 1.30 V in) and the
% standard SET is the D-write SET at +1.30 V (20 of 20 gave the LRS in 10a2).
% Run this before pbit_r4c5_stage11.m: it only sets c11Cfg.
c11Cfg = struct();
c11Cfg.std = struct('V', 1.30, 'n', 1, 's', 2);
c11Cfg.rst = struct('V', 1.30, 'n', 3, 's', 2);
c11Cfg.test = struct('V', [0.70 0.80 0.90 0.95 1.00 1.05 1.10 1.15 1.20 1.30], 'n_rep', 5, 's', 2);
c11Cfg.rhold0_s = 10;
c11Cfg.rhold1_s = 5;
c11Cfg.thr = 0.75;
c11Cfg.branch_ohm = 60;
c11Cfg.budget_s = 3000;
fprintf('C11CFG v2: std %+.2f V, rst -%.2f V x %d, grid %s V, %d blocks\n', c11Cfg.std.V, c11Cfg.rst.V, ...
        c11Cfg.rst.n, mat2str(c11Cfg.test.V), c11Cfg.test.n_rep);
