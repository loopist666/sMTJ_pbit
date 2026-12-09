% c14cfg_sim.m -- stage 14 (deep D write + one write cycle) rehearsal settings
% for the PbitSimDevice stand-in (two levels: R_low = c14SimRlow, R_high = 1.6
% x R_low). Short holds, 5 episodes of one D write (ladder +1.30..+1.80 V, band
% [20, 32.5] Ohm) and one write cycle (each of the 5 test biases once). The
% kit budget is cut to 400 s so that a run tag needs three kit runs (chunks of
% 2, 2 and 1 episodes; the final read hold only in the last). With the default
% R_low 31 Ohm the D write is ready; with c14SimRlow = 60 (set after this
% script) every D write ends not_ready and the runner restarts at the next unit
% (with 34 Ohm the stand-in still reaches the band at +1.70..+1.80 V).
c14Cfg = struct();
c14Cfg.std = struct('V', 1.30, 'n', 0, 's', 2);
c14Cfg.rst = struct('V', 1.30, 'n', 3, 's', 2);
c14Cfg.rhold0_s = 4;
c14Cfg.rhold1_s = 8;
c14Cfg.test = struct('V', [0.90 1.00 1.05 1.10 1.20], 's', 2);
c14Cfg.n_u = 1;
c14Cfg.n_ep = 5;
c14Cfg.D = struct('V', round(1.30:0.05:1.80, 3), 'hold_s', 2, 'settle_s', 0.5, 'lo', 20, 'hi', 32.5, ...
                  'stop_ohm', 16, 'rhold_s', 4);
c14Cfg.final_s = 10;
c14Cfg.thr = 0.5;
c14Cfg.branch_ohm = 60;
c14Cfg.budget_s = 400;
c14Cfg.tag_s = 3600;
c14Cfg.max_sub = 30;
fprintf('C14CFG sim: n_ep %d, n_u %d, test %s V, D ladder %s V, band [%g, %g] Ohm, budget %g s\n', c14Cfg.n_ep, ...
        c14Cfg.n_u, mat2str(c14Cfg.test.V), mat2str(c14Cfg.D.V), c14Cfg.D.lo, c14Cfg.D.hi, c14Cfg.budget_s);
