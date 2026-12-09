function cfg = device_018S_R4C5_pbit()
%DEVICE_018S_R4C5_PBIT  Cell 018S R4C5 in its ~62 Ohm state, for the p-bit tests.
%
%   Owner  : users/zhengliang_lin
%   Device : sample 018S, cell R4C5 (the cell left of R4C4; not the source of
%            the msee_1029 data of github.com/loopist666/sMTJ_annealing).
%   History: 2026-12-08 17:14 read 263.7 Ohm at -10 mV (CV 0.17 %). The
%            stage_check of the 2026-12-06 table (run 2026-12-08_171537,
%            device file device_018S_R4C5_smtj.m) ended on 3 compliance hits
%            at +1 V (15.9 mA). The read-only re-check at 17:23 gave
%            61.62 Ohm (CV 0.03 %): the +1 V step left the cell in a stable
%            ~62 Ohm state, likely a soft breakdown of the barrier (not
%            proven). The sister cell 052s R2C2 had a similar ~62 Ohm state
%            that switched (telegraph) only at about +0.6 to +0.73 V.
%   Plan   : 2026-12-08 17:30 the user chose to keep this cell, treat 61.6 Ohm
%            as its new state and characterize its noise at |V| <= 0.3 V to
%            see whether it can still be a p-bit. The user's stop rules: no
%            emergency stop on a resistance jump (the device jumps), compliance
%            105 mA, and reaching the compliance is not by itself a reason for
%            an emergency stop. AGENTS.md rule 8 still stops a short, an open
%            and a sustained compliance (see the values below).
%            18:31 the user approved the spec table, allowed up to 2 V and
%            confirmed that a drop to 8-20 Ohm is no reason to stop. The
%            small run at 18:36 (|V| <= 0.1 V) was quiet: reads 63.6 Ohm at
%            -10 mV, no RTN, no compliance hit.
%   Tests  : tests/pbit/run_pbit_plan.m      runner (sim / real)
%            tests/pbit/pbit_r4c5_plans.m    the plans of the R4C5 spec table
%            analysis/pbit/pbit_noise_survey.m  noise / R(V) / read analysis
%
%   Envelope:
%       cfg.safety.max_abs_voltage 2.0 V  hard ceiling (the user's limit of
%                                        2026-12-08 18:31); every plan of
%                                        pbit_r4c5_plans sets its own ceiling
%                                        at or below it (small / survey
%                                        0.30 V, survey_hi 2.00 V, map
%                                        |center| + 0.04 V)
%       cfg.safety.max_abs_current 135 mA emergency abort on a measured |I|
%                                        above it (105 mA <= 0.8 x 135 mA)
%       cfg.safety.min_resistance  8 Ohm  a read below it is a suspected short
%                                        (the run's short_ohm is the same)
%       cfg.safety.max_compliance_hits 50 consecutive compliance hits in read
%                                        mode -> kit abort (about 4 s at one
%                                        reading per 78 ms; the kit default).
%                                        A hit needs R <= |V| / 105 mA: 2.9
%                                        Ohm at 0.3 V (a short, the short
%                                        rule acts first), 19 Ohm at 2 V.
%                                        Above 0.84 V the short rule cannot
%                                        act at the compliance (V / I stays
%                                        above 8 Ohm), so 50 hits in a row end
%                                        the run there.
%   run_pbit_plan sets the DC / read compliance to the value passed to it
%   (105 mA for this cell) and lowers max_abs_voltage to the plan ceiling.
%
%   The gates below are open since 2026-12-08 18:36 (the R4C5 spec table was
%   approved in chat); they are closed again at the end of the campaign.
%   run_pbit_plan refuses 'real' while they are false.
%
%   Usage:
%       setup_paths('zhengliang_lin')
%       cfg = device_018S_R4C5_pbit();

cfg = default_config();

% ---- owner (REQUIRED) ----------------------------------------------------
cfg = apply_user_folder(cfg, 'zhengliang_lin');

% ---- identity (REQUIRED) -------------------------------------------------
cfg.device.device_id = '018S_R4C5_pbit';
cfg.device.sample_id = '018S';
cfg.device.notes     = ['sMTJ cell 018S R4C5 (left of R4C4) in its ~62 Ohm state after the ' ...
                        '+1 V event of 2026-12-08: noise and p-bit tests up to |V| = 2 V ' ...
                        '(small and survey at <= 0.3 V first), SMU1 on probe A, GNDU on probe B.'];

% ---- safety envelope -----------------------------------------------------
cfg.safety.max_abs_voltage     = 2.0;     % [V] hard ceiling (user, 2026-12-08 18:31); plans set their own
cfg.safety.max_abs_current     = 0.135;   % [A] emergency abort (105 mA <= 0.8 x 135 mA)
cfg.safety.min_resistance      = 8;       % [Ohm] suspected hard short below this
cfg.safety.max_compliance_hits = 50;      % consecutive hits in read mode -> abort
cfg.safety.max_test_duration   = 3600;    % [s] per run (the plans set budget_s below it)

% ---- contact check: -10 mV ------------------------------------------------
% At -0.01 V the 61.6 Ohm state gives 0.16 mA. Below 10 nA = open (> 1 MOhm,
% the same as the run's open_ohm), above 1.25 mA = short (< 8 Ohm, the same
% as min_resistance). Jumps between these limits are data, not a stop.
cfg.safety.contact_check.voltage     = -0.01;   % [V]
cfg.safety.contact_check.min_current = 1e-8;    % [A]
cfg.safety.contact_check.max_current = 1.25e-3; % [A]

% ---- read ----------------------------------------------------------------
cfg.read.voltage    = -0.01;   % [V] the reference read between holds
cfg.read.compliance = 1e-3;    % [A] placeholder; run_pbit_plan sets the approved value

% ---- DC / pulse placeholders (these tests apply no kit pulses or sweeps) --
% validate_config checks them against the plan ceiling (0.30 V for the small
% and survey plans; run_pbit_plan sets max_abs_voltage to it), so they stay small.
cfg.dc.v_start          = 0.0;
cfg.dc.v_positive_max   = 0.2;
cfg.dc.v_negative_max   = -0.2;
cfg.dc.v_step           = 0.05;
cfg.dc.compliance       = 1e-3;
cfg.dc.num_cycles       = 1;
cfg.pmu.enabled            = false;
cfg.pulse.timing_source    = 'pc';
cfg.pulse.set_amplitudes   = 0.2;
cfg.pulse.reset_amplitudes = -0.2;
cfg.pulse.widths           = 20e-3;
cfg.pulse.compliance       = 1e-3;
cfg.ltp_ltd.set_amplitudes   = 0.2;
cfg.ltp_ltd.reset_amplitudes = -0.2;
cfg.ltp_ltd.width            = 20e-3;
cfg.endurance.set_amplitude_V   = 0.2;
cfg.endurance.reset_amplitude_V = -0.2;
cfg.endurance.width_s           = 20e-3;
[cfg.retention.states.amplitude_V] = deal(0.2, -0.2);
[cfg.retention.states.width_s]     = deal(20e-3);
cfg.initial_states.coarse_amplitude_set   = 0.2;
cfg.initial_states.fine_amplitude_set     = 0.1;
cfg.initial_states.coarse_amplitude_reset = -0.2;
cfg.initial_states.fine_amplitude_reset   = -0.1;
cfg.initial_states.coarse_width           = 20e-3;
cfg.initial_states.fine_width             = 20e-3;

% ---- wiring --------------------------------------------------------------
cfg.instrument.return_path = 'gndu';

% ---- execution mode: simulator unless the runner is called in 'real' -----
cfg.mode.simulate_instrument       = true;
cfg.mode.dry_run                   = true;
cfg.mode.require_user_confirmation = true;

% ---- confirmation gates: CLOSED --------------------------------------------
% Opened 2026-12-08 18:36 after the user approved the R4C5 p-bit spec table
% in chat (18:31, in translation: "don't stop; why the 0.3 V limit, the
% voltage may go up to 2 V; continue"): no stop on a drop to 8-20 Ohm, up to
% 2 V allowed, the small run first. max_abs_voltage was raised from 0.3 to
% 2.0 V at 18:41, after the small run; the survey above 0.3 V (survey_hi)
% runs only after the user has seen the small run and said to continue.
% Closed 2026-12-09 17:10 at the user's request (chat, 17:09): other people
% use the bench since 14:50 and Stage 15 is postponed. Last device read
% 35.78 Ohm (2026-12-09 14:08:59). Reopen only after the user approves the
% resumption in chat; then run pbit_r4c5_ro.m in 'real' (it needs the gates
% open) before any write, and stop if the read is far from ~35 Ohm.
cfg.safety.compliance_confirmed = false;
cfg.safety.limits_confirmed     = false;
end
