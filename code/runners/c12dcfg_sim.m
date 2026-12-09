% c12dcfg_sim.m -- stage 12d (D write + U probe sawtooth) rehearsal settings
% for the PbitSimDevice stand-in (two levels: R_low = c12dSimRlow, R_high =
% 1.6 x R_low). Short holds, 2 episodes of one D write and 3 U cycles. With the
% default R_low 36 Ohm the D write is ready (band [20, 50] Ohm); with
% c12dSimRlow = 60 (set after this script) every D write ends not_ready and
% the runner restarts at the next unit (sub runs).
c12dCfg = struct();
c12dCfg.std = struct('V', 1.30, 'n', 1, 's', 2);
c12dCfg.rst = struct('V', 1.30, 'n', 3, 's', 2);
c12dCfg.rhold0_s = 4;
c12dCfg.rhold1_s = 3;
c12dCfg.test = struct('V', [1.05 1.15 1.25], 's', 2);
c12dCfg.n_u = 3;
c12dCfg.n_ep = 2;
c12dCfg.D = struct('V', [1.30 1.35 1.40 1.45 1.50], 'hold_s', 2, 'settle_s', 0.5, 'lo', 20, 'hi', 50, ...
                   'stop_ohm', 16, 'rhold_s', 4);
c12dCfg.final_s = 10;
c12dCfg.thr = 0.75;
c12dCfg.branch_ohm = 60;
c12dCfg.budget_s = 3240;
c12dCfg.tag_s = 3300;
c12dCfg.max_sub = 10;
fprintf('C12DCFG sim: n_ep %d, n_u %d, test %s V, D ladder %s V, band [%g, %g] Ohm\n', c12dCfg.n_ep, c12dCfg.n_u, ...
        mat2str(c12dCfg.test.V), mat2str(c12dCfg.D.V), c12dCfg.D.lo, c12dCfg.D.hi);
