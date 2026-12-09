% c12wcfg_sim.m -- stage 12 (write-verify) rehearsal settings for the
% PbitSimDevice stand-in (two levels: R_low 36 Ohm, R_high ~57.6 Ohm). The
% bands cover every prepare path: band 1 holds R_low (ready after a SET),
% band 2 lies between the levels (overshoot), band 3 holds R_high (ready
% without a step), band 4 lies above R_high (not_ready). Short holds.
c12wCfg = struct();
c12wCfg.std = struct('V', 1.30, 'n', 1, 's', 2);
c12wCfg.rst = struct('V', 1.30, 'n', 3, 's', 2);
c12wCfg.rhold0_s = 4;
c12wCfg.rhold1_s = 6;
c12wCfg.final_s = 10;
c12wCfg.bands = [34 38.5; 44 50; 55 60; 62 70];
c12wCfg.Vc = [1.00 1.00 1.00 1.00];
c12wCfg.lad = struct('step', 0.02, 'below', 0.08, 'above', 0.06, 'hold_s', 2, 'settle_s', 0.5);
c12wCfg.n_rep = 2;
c12wCfg.budget_s = 3240;
c12wCfg.tag_s = 3300;
c12wCfg.max_sub = 12;
fprintf('C12WCFG sim: bands %s Ohm, Vc %s V, n_rep %d\n', mat2str(c12wCfg.bands), mat2str(c12wCfg.Vc), c12wCfg.n_rep);
