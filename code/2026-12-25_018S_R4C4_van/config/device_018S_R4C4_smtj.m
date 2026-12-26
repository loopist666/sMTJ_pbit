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

% ---- contact check: wide-range low-bias (-20 mV, 1 mA compliance) --------
% Covers both low-R (~21-50 Ohm -> 0.4-0.95 mA) and unknown high-R states up
% to ~4 MOhm (>= 5 nA at -20 mV) during exploratory testing; > 0.95 mA (< 21
% Ohm) flags a hard probe short.
cfg.safety.contact_check.voltage     = -0.02;   % [V]
cfg.safety.contact_check.min_current = 5e-9;    % [A]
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

% ---- confirmation gates: CLOSED (after real adaptive K*=5 Potts run 2026-12-26 01:21) ----
% Opened 2026-12-06 20:56 after the user approved the spec table in chat
% (smtj_spec_table, 13 plans, 5 V / 105 mA ceilings). Closed again 21:34 the
% same day: the cell read about 0.14-0.29 MOhm (S2/S3) instead of 19-38 Ohm,
% and the user decided to treat that state as a new device
% (device_018S_R4C4_hr.m).
% Reopened 2026-12-25 01:31 (S0=38.77 Ohm, S1=38.1 Ohm, S2a reset to ~212 kOhm
% at +0.40 V; closed 01:44). Reopened 02:16 on user approval of Wide-Range
% (12 Ohm..5 MOhm) +-1.50 V plan: run 2026-12-25_021822 jumped out of ~215 kOhm
% HR back to ~48 Ohm at +0.80 V, cycled 30 kOhm / 46 Ohm / 26-27 Ohm through
% +-1.15 V, and opened to ~4.8 GOhm (-21 pA) during -1.30 V; closed 02:24.
% Reopened 2026-12-25 18:58 after user approved run_van_multistate_test('real'):
% run 2026-12-25_185949 recorded 3022 rows (40 segments, 1 wakeup recovery,
% K=3 switching at -0.80 V) before kit aborted at +0.80 V / 29.71 mA
% (5 consecutive read-mode compliance hits against 30 mA limit); closed 19:05.
% Reopened 2026-12-25 19:30 on explicit user request to relax compliance
% (<=80 mA 'dc' hold, <=60 mA wakeup), wait for state return on high current,
% and run directly on real 4200A-SCS: run 2026-12-25_193030 completed
% (5558 rows, 193 segments, 747.5 s, max |V|=1.85 V, 8 compliance hits with
% zero aborts, n_recoveries=3, n_woken=1); closed 19:43.
% Reopened 2026-12-25 20:54 on user request ("尝试重新唤醒"): run
% 2026-12-25_205447 found self-relaxed nanogap state without needing wakeup
% pulses (n_recoveries=0, max |V|=0.90 V, 0 compliance hits) and sustained
% K=2 telegraph switching at -0.250 V (51 transitions, dBIC=196.0); closed 21:07.
% Reopened 2026-12-25 22:45 on user approval of run_van_multipillar_test('real'):
% run 2026-12-25_224547 completed cleanly (5359 rows, 79 segments, 501.9 s,
% max |V|=0.95 V, 0 compliance hits, 0 aborts); closed 22:54.
% Reopened 2026-12-25 23:07 on user approval ("开始") of run_van_ising_hw('real'):
% run 2026-12-25_230926 completed cleanly (3886 rows, 88 Ising updates, 421.8 s,
% max |V|=0.5000 V, 0 compliance hits, V50=0.2400 V, w=0.0250 V); closed 23:17.
% Reopened 2026-12-26 01:08 on user approval ("开始") of run_van_potts_real:
% run 2026-12-26_010956 completed cleanly (5913 rows, 140 Potts updates, 664.0 s,
% auto-discovered K*=5 [th=1.70/2.87/3.89/5.09x], max |V|=0.6600 V, 0 comp hits); closed 01:21.
cfg.safety.compliance_confirmed = false;
cfg.safety.limits_confirmed     = false;
end
