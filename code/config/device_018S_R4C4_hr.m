function cfg = device_018S_R4C4_hr()
%DEVICE_018S_R4C4_HR  Cell 018S R4C4 in its high-resistance state (p-bit route).
%
%   Owner  : users/zhengliang_lin
%   Device : sample 018S, cell R4C4. The sMTJ_annealing docs call R4C4 and
%            R4C5 one device, but on 2026-12-08 the user confirmed that R4C5
%            is a different physical cell, the one to the left of R4C4 (see
%            device_018S_R4C5_smtj.m). The repo data (msee_1029, "R4C5") show
%            19-38 Ohm. On 2026-12-06 (S2/S3) this cell read about
%            0.14-0.29 MOhm instead: R(-1 V) 143 kOhm, R(+1 V) 142 kOhm,
%            R(+-0.05 V) about 290 kOhm, about 2 % fluctuation, a 0 V
%            offset of about -21 nA. The user decided to treat this state
%            as a new device ("HR"). The low-R file device_018S_R4C4_smtj.m
%            stays closed.
%   Tests  : tests/smtj/run_smtj_hr.m      runner (sim / real) for the HR plans
%            tests/smtj/smtj_hr_plans.m    named plans of smtj_hr_spec_table
%            tests/smtj/run_smtj_test.m    segment executor (shared)
%            analysis/smtj/smtj_hr_analyze.m per-run analysis and verdicts
%
%   Envelope (user ceilings 2026-12-06: 105 mA, |V| 5 V; the HR spec table
%   approved 21:34 stays far below them):
%       cfg.safety.max_abs_voltage 5 V    hard ceiling; the runner lowers it
%                                         to each plan's own ceiling
%                                         (1.05-1.07 V, 1.55 V for preps)
%       cfg.safety.max_abs_current 100 uA emergency abort on a measured |I|
%                                         above it (plan compliance <= 50 uA)
%       cfg.safety.min_resistance  10 kOhm emergency abort below it (the HR
%                                         cell is >= 140 kOhm up to 1 V)
%   The runner sets every segment's compliance (10 uA for the first contact
%   check, 30 uA for reads and holds, 50 uA for preps and writes).
%
%   This file keeps the simulator and closed gates. Real runs go only through
%   run_smtj_hr('real', planName) after the user approved the HR spec table.
%
%   Usage:
%       setup_paths('zhengliang_lin')
%       cfg = device_018S_R4C4_hr();

cfg = default_config();

% ---- owner (REQUIRED) ----------------------------------------------------
cfg = apply_user_folder(cfg, 'zhengliang_lin');

% ---- identity (REQUIRED) -------------------------------------------------
cfg.device.device_id = '018S_R4C4_hr';
cfg.device.sample_id = '018S';
cfg.device.notes     = ['sMTJ cell 018S R4C4 (not R4C5, the cell to its left) in the high-resistance ' ...
                        'state (about 0.14-0.29 MOhm): p-bit route, SMU1 on probe A, GNDU on probe B.'];

% ---- safety envelope -----------------------------------------------------
cfg.safety.max_abs_voltage     = 5.0;     % [V] user ceiling; runner lowers it per plan
cfg.safety.max_abs_current     = 1e-4;    % [A] emergency abort (plans use <= 50 uA)
cfg.safety.min_resistance      = 1e4;     % [Ohm] suspected short below this
cfg.safety.max_compliance_hits = 5;       % consecutive hits in read mode -> abort

% ---- contact check: -50 mV, 10 uA compliance -----------------------------
% At -0.05 V the HR cell gives about 0.17-0.19 uA. Below 10 nA = open
% (> 5 MOhm), above 2.5 uA = short or back in a low-R state (< 20 kOhm).
cfg.safety.contact_check.voltage     = -0.05;   % [V]
cfg.safety.contact_check.min_current = 1e-8;    % [A]
cfg.safety.contact_check.max_current = 2.5e-6;  % [A]

% ---- read ----------------------------------------------------------------
cfg.read.voltage    = -0.05;   % [V] only used by kit helpers; the plans set their own biases
cfg.read.compliance = 1e-5;    % [A] first contact check; the runner sets later values

% ---- DC / pulse placeholders (these tests apply no kit pulses or sweeps) --
% validate_config checks them against the plan ceiling, so they stay small.
cfg.dc.v_start          = 0.0;
cfg.dc.v_positive_max   = 0.5;
cfg.dc.v_negative_max   = -0.5;
cfg.dc.v_step           = 0.05;
cfg.dc.compliance       = 1e-5;
cfg.dc.num_cycles       = 1;
cfg.pmu.enabled            = false;
cfg.pmu.current_range_A    = 100e-6;  % [A] validate_config checks these even with
cfg.pmu.max_current_A      = 90e-6;   %     the PMU off (<= max_abs_current, < 0.95 x range)
cfg.pulse.timing_source    = 'pc';
cfg.pulse.set_amplitudes   = 0.4;
cfg.pulse.reset_amplitudes = -0.4;
cfg.pulse.widths           = 20e-3;
cfg.pulse.compliance       = 1e-5;
cfg.ltp_ltd.set_amplitudes   = 0.4;
cfg.ltp_ltd.reset_amplitudes = -0.4;
cfg.ltp_ltd.width            = 20e-3;
cfg.endurance.set_amplitude_V   = 0.4;
cfg.endurance.reset_amplitude_V = -0.4;
cfg.endurance.width_s           = 20e-3;
[cfg.retention.states.amplitude_V] = deal(0.4, -0.4);
[cfg.retention.states.width_s]     = deal(20e-3);
cfg.initial_states.coarse_amplitude_set   = 0.4;
cfg.initial_states.fine_amplitude_set     = 0.3;
cfg.initial_states.coarse_amplitude_reset = -0.4;
cfg.initial_states.fine_amplitude_reset   = -0.3;
cfg.initial_states.coarse_width           = 20e-3;
cfg.initial_states.fine_width             = 20e-3;

% ---- wiring --------------------------------------------------------------
cfg.instrument.return_path = 'gndu';

% ---- execution mode: simulator unless the runner is called in 'real' -----
cfg.mode.simulate_instrument       = true;
cfg.mode.dry_run                   = true;
cfg.mode.require_user_confirmation = true;

% ---- confirmation gates: CLOSED -------------------------------------------
% The user approved smtj_hr_spec_table on 2026-12-06 21:34 (default option:
% preps up to +-1.5 V in steps 1.0 -> 1.25 -> 1.5 V, stop on a 30 % drop of
% R). Opened 2026-12-06 23:36 after the HR kit passed the simulator checks
% (smtj_hr_selftest 11/11, smtj_selftest 11/11, test_dry_run 116/0,
% checkcode 0). Closed 23:38 (H0 contact check open, 19 MOhm at -50 mV).
% Reopened 2026-12-08 17:06 after the user re-landed the probes on "R4C5",
% which I took for the same device. Closed 17:10: the H0 contact check hit
% the 10 uA compliance at -50 mV (R <= 5 kOhm, stopped at 0 V), and the user
% then confirmed that R4C5 is a different physical cell (left of R4C4), so
% that run (2026-12-08_170719) belongs to R4C5, not to this file. Reopen
% only with the probes back on R4C4 and the user's go-ahead.
cfg.safety.compliance_confirmed = false;
cfg.safety.limits_confirmed     = false;
end
