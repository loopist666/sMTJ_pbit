function p = smtj_hr_sim_defaults()
%SMTJ_HR_SIM_DEFAULTS  SMTJSIMDEVICE parameters that mimic the high-resistance (HR) state of 018S R4C4.
%
%   p = SMTJ_HR_SIM_DEFAULTS() returns the simulator parameters RUN_SMTJ_HR
%   uses in 'sim' mode (overrides of the caller go on top). They copy the
%   S3 open-check of 2026-12-06 roughly and are NOT a physical model:
%       G 7 uS at |V| = 1 V in both branches, c 0.5
%           -> R(+-1 V) about 143 kOhm, R(+-0.05 V) about 285 kOhm
%       sigma 0.13 uA at 1 V (about 2 % of |I| at every bias), OU tau 0.3 s,
%       no jumps, no drift
%       I_offset -21 nA on every reading (also at 0 V)
%   Both branches have the same conductance, so a prep changes nothing
%   (a cell that is not programmable); pass G_quiet_S / G_active_S to
%   rehearse a programmable cell, rtn_* to rehearse telegraph noise.
%
%   See also RUN_SMTJ_HR, SMTJSIMDEVICE.

p = struct('G_quiet_S', 7e-6, 'G_active_S', 7e-6, 'c_quiet', 0.5, 'c_active', 0.5, ...
    'sigma_quiet_A', 1.3e-7, 'sigma_active_A', 1.3e-7, 'tau_noise_s', 0.3, 'jump_hz', 0, ...
    'drift_A_per_s', 0, 'I_offset_A', -2.1e-8);
end
