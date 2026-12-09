function cfg = device_018S_R4C4_smtj()
%DEVICE_018S_R4C4_SMTJ  sMTJ cell 018S R4C4 (also logged as R4C5) for the sMTJ p-bit kit.
%
%   Owner  : users/zhengliang_lin
%   Device : sample 018S, cell R4C4. The same physical cell is called R4C5 in
%            some msee_1029 workbooks of github.com/loopist666/sMTJ_annealing
%            (two substrate labels, one device). There it read 26-53 mA at
%            -1 V (19-38 Ohm) depending on the last preparation pulse:
%            about 51 mA and quiet after +1.5 V, about 31 mA and active after
%            -1.5 V (compliance 105 mA, no field, read -1 V).
%   Tests  : tests/smtj/run_smtj.m        runner (sim / real), plan checks
%            tests/smtj/run_smtj_test.m   segment executor (check, hold,
%                                         pcurve, gibbs)
%            tests/smtj/smtj_plans.m      named plans of the spec table
%            analysis/smtj/smtj_analyze.m per-run analysis and verdicts
%
%   Envelope (user ceilings 2026-12-06: compliance 105 mA, |V| 5 V; the plans
%   approach them in stages and no plan goes above 2 V):
%       cfg.safety.max_abs_voltage 5 V   hard ceiling; the runner lowers it to
%                                        each plan's own ceiling
%       cfg.safety.max_abs_current 135 mA  emergency abort on a measured |I|
%                                        above it (compliance <= 0.8 x this)
%       cfg.safety.min_resistance  8 Ohm   emergency abort below it (the quiet
%                                        branch is about 19 Ohm at -1 V and
%                                        17 Ohm during a +1.5 V prep)
%   The runner sets every segment's compliance (1 mA for the first contact
%   check, up to 105 mA for preps and reads).
%
%   This file keeps the simulator and closed gates. Real runs go only through
%   run_smtj(@device_018S_R4C4_smtj, 'real', plan) after the spec table is
%   approved in chat.
%
%   Usage:
%       setup_paths('zhengliang_lin')
%       cfg = device_018S_R4C4_smtj();

cfg = default_config();

% ---- owner (REQUIRED) ----------------------------------------------------
cfg = apply_user_folder(cfg, 'zhengliang_lin');

% ---- identity (REQUIRED) -------------------------------------------------
cfg.device.device_id = '018S_R4C4_smtj';
cfg.device.sample_id = '018S';
cfg.device.notes     = ['sMTJ cell 018S R4C4 (same device as R4C5 in the sMTJ_annealing ' ...
                        'msee_1029 workbooks): p-bit tests, SMU1 on probe A, GNDU on probe B.'];

% ---- safety envelope -----------------------------------------------------
cfg.safety.max_abs_voltage     = 5.0;     % [V] user ceiling; runner lowers it per plan
cfg.safety.max_abs_current     = 0.135;   % [A] emergency abort (105 mA <= 0.8 x 135 mA)
cfg.safety.min_resistance      = 8;       % [Ohm] suspected hard short below this
cfg.safety.max_compliance_hits = 5;       % consecutive hits in read mode -> abort

% ---- contact check: tiny bias, 1 mA compliance ---------------------------
% At -0.01 V a 20-40 Ohm cell gives 0.25-0.5 mA. Below 1 uA = open (> 10 kOhm),
% above 0.95 mA = short (< 10.5 Ohm, the 1 mA compliance clamps there).
cfg.safety.contact_check.voltage     = -0.01;   % [V]
cfg.safety.contact_check.min_current = 1e-6;    % [A]
cfg.safety.contact_check.max_current = 0.95e-3; % [A]

% ---- read ----------------------------------------------------------------
cfg.read.voltage    = -0.01;   % [V] only used by kit helpers; the plans set their own biases
cfg.read.compliance = 1e-3;    % [A] first contact check; the runner sets later values

% ---- DC / pulse placeholders (these tests apply no kit pulses or sweeps) --
% validate_config checks them against the plan ceiling, so they stay small.
cfg.dc.v_start          = 0.0;
cfg.dc.v_positive_max   = 0.5;
cfg.dc.v_negative_max   = -0.5;
cfg.dc.v_step           = 0.05;
cfg.dc.compliance       = 1e-3;
cfg.dc.num_cycles       = 1;
cfg.pmu.enabled            = false;
cfg.pulse.timing_source    = 'pc';
cfg.pulse.set_amplitudes   = 0.4;
cfg.pulse.reset_amplitudes = -0.4;
cfg.pulse.widths           = 20e-3;
cfg.pulse.compliance       = 1e-3;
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
% Opened 2026-12-06 20:56 after the user approved the spec table in chat
% (smtj_spec_table, 13 plans, 5 V / 105 mA ceilings). Closed again 21:34 the
% same day: the cell read about 0.14-0.29 MOhm (S2/S3) instead of 19-38 Ohm,
% and the user decided to treat that state as a new device
% (device_018S_R4C4_hr.m). Reopen only after the user confirms that the cell
% is back at 20-40 Ohm. run_smtj opens them only for the simulator; a 'real'
% run is refused by validate_config while they are false.
cfg.safety.compliance_confirmed = false;
cfg.safety.limits_confirmed     = false;
end
