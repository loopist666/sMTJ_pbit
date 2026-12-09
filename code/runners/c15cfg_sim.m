% c15cfg_sim.m -- stage 15 (RESET-verify + one write cycle) rehearsal settings
% for the PbitSimDevice stand-in (two levels: R_low = c15SimRlow, R_high = 1.6
% x R_low; a negative bias RESETs it to R_high with P(high) = 1 / (1 +
% exp(-(|V| - V50) / W)) per ladder step, c15SimRst). Short read holds, 5
% episodes of one R-verify (ladder -1.30..-1.65 V, 3 s steps, band [42, 5000]
% Ohm) and one write cycle (each of the 5 test biases once). R.stop_ohm is 50
% Ohm here (the stand-in shows its state at bias, 35 or 56 Ohm, so the early
% end fires only once it is RESET, like the cell; with the real 30 Ohm every
% sim step would end early). The kit budget is cut to 400 s so that a run tag
% needs two kit runs (chunks of 4 and 1 episodes; the final read hold only in
% the last). For the not_ready path set c15Cfg.R.V = [-1.30 -1.35 -1.40] after
% this script: most R-verifies use up the ladder and the runner restarts with
% the write cycle of the same episode.
c15Cfg = struct();
c15Cfg.rst = struct('V', 1.30, 'n', 0, 's', 2);
c15Cfg.R = struct('V', round(-(1.30:0.05:1.65), 3), 'hold_s', 3, 'settle_s', 0.5, 'lo', 42, 'hi', 5000, ...
                  'stop_ohm', 50, 'rhold_s', 6);
c15Cfg.test = struct('V', [0.90 1.00 1.10 1.20 1.30], 's', 2);
c15Cfg.rhold1_s = 20;
c15Cfg.n_u = 1;
c15Cfg.n_ep = 5;
c15Cfg.final_s = 10;
c15Cfg.thr = 0.5;
c15Cfg.Rref = 35;
c15Cfg.budget_s = 400;
c15Cfg.tag_s = 3600;
c15Cfg.max_sub = 30;
fprintf(['C15CFG sim: n_ep %d, n_u %d, test %s V, R ladder %s V of %g s, band [%g, %g] Ohm, stop %g Ohm, ' ...
         'budget %g s\n'], c15Cfg.n_ep, c15Cfg.n_u, mat2str(c15Cfg.test.V), mat2str(c15Cfg.R.V), c15Cfg.R.hold_s, ...
        c15Cfg.R.lo, c15Cfg.R.hi, c15Cfg.R.stop_ohm, c15Cfg.budget_s);
