% c13cfg_sim.m -- stage 13 (D write + one write cycle) rehearsal settings for
% the PbitSimDevice stand-in (two levels: R_low = c13SimRlow, R_high = 1.6 x
% R_low). Short holds, 5 episodes of one D write and one write cycle (each of
% the 5 test biases once). With the default R_low 32 Ohm the D write is ready
% (band [20, 36] Ohm); with c13SimRlow = 60 (set after this script) every D
% write ends not_ready and the runner restarts at the next unit (sub runs).
c13Cfg = struct();
c13Cfg.std = struct('V', 1.30, 'n', 0, 's', 2);
c13Cfg.rst = struct('V', 1.30, 'n', 3, 's', 2);
c13Cfg.rhold0_s = 4;
c13Cfg.rhold1_s = 8;
c13Cfg.test = struct('V', [0.90 1.00 1.10 1.20 1.30], 's', 2);
c13Cfg.n_u = 1;
c13Cfg.n_ep = 5;
c13Cfg.D = struct('V', [1.30 1.35 1.40 1.45 1.50], 'hold_s', 2, 'settle_s', 0.5, 'lo', 20, 'hi', 36, ...
                  'stop_ohm', 16, 'rhold_s', 4);
c13Cfg.final_s = 10;
c13Cfg.thr = 0.5;
c13Cfg.branch_ohm = 60;
c13Cfg.budget_s = 3240;
c13Cfg.tag_s = 3300;
c13Cfg.max_sub = 10;
fprintf('C13CFG sim: n_ep %d, n_u %d, test %s V, D ladder %s V, band [%g, %g] Ohm\n', c13Cfg.n_ep, c13Cfg.n_u, ...
        mat2str(c13Cfg.test.V), mat2str(c13Cfg.D.V), c13Cfg.D.lo, c13Cfg.D.hi);
