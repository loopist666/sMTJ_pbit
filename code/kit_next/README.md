# p-bit telegraph tests (`tests/pbit/`, `analysis/pbit/`)

A p-bit MTJ switches at random between two resistance levels. Its 50 % bias (V50)
wanders from run to run, and the levels themselves can jump. For this device a
change of resistance level is **data, not a fault**. The older I-t flow
(`run_it_series` / `run_it_sequence_test`) uses a fixed bias list and stops when
the read resistance changes, so it tends to stop just as switching starts.

This framework runs a list of **phases** instead. After every window of data it
decides what to do next: step the bias, recenter, or end the phase. The decision
comes from a telegraph detector (`pbit_levels`, two main levels). Only the kit's
low-level layers are reused: `begin_measurement` / `finish_measurement`,
`set_voltage`, `measure_current`, `check_contact`, `append_measurement_row` and
`file_dataset`. The voltage tests change nothing in the shared kit. The
constant-current test (`run_pbit_cc`, section "Constant-current test") uses the
kit's `set_current` / `measure_voltage` (KXCI `DI` / `TV`, added 2026-11-29; see
`kit_requests/2026-11-29_current_source_DI.md`).

## Files

| File | Role |
|---|---|
| `tests/pbit/run_pbit_plan.m` | Entry point. Checks the plan against the device file, runs `run_pbit_test`, files one dataset folder and writes the report. |
| `tests/pbit/run_pbit_test.m` | The test itself, built on the kit skeleton. `help run_pbit_test` lists every phase field and its default. |
| `tests/pbit/PbitSimDevice.m` | Two-state telegraph simulator: sigmoid P(V), wandering V50 (random walk plus an optional steady drift `V50_drift_V_per_s`), level jumps, a negative-bias set, and fault injection (open / short / compliance). Under a current source (`readVoltage`, `advance_current`): V = I R, clamped at the voltage compliance; `cc_gain` -1 / 0 models a reversed / ignored `DI`. Used only in `'sim'` mode. |
| `tests/pbit/pbit_selftest.m` | Self-test: the detector on synthetic traces (including a 3-level trace and a fast flicker) and on real traces (the J / K drifts and the p-bit runs S / T; skipped when the data are missing), the fit, and 14 simulator scenarios. Run it after any change. |
| `tests/pbit/pbit_gibbs_selftest.m` | Self-test of the `gibbs` phase and `pbit_gibbs_report` (simulator only, on an R4C5 stand-in): report, plans, refusal, sim, open and drop checks (38 checks, 2026-12-09). Run it after any change to the gibbs code or the R4C5 plans. |
| `tests/pbit/pbit_r4c5_plans.m` | Named plans of the R4C5 spec tables (cell 018S R4C5), e.g. `'map'`, `'cyc'`, `'mlw'`, `'pv'`, `'ising'`; `help pbit_r4c5_plans` lists the plans and their options. The `'ising'` plan is refused without a calibration (V50_V, w_V), with V50 above v_hi, a too small w, a set_V above the ceiling or an estimate above the time limit. |
| `tests/pbit/run_pbit_cc.m` | Entry point of the constant-current test: checks the plan against the device file (current-source opt-in `cfg.safety.max_source_current`, voltage compliance at most 0.9 x the plan ceiling), runs `run_pbit_cc_test`, files one `NN_PBITCC_<V>V` dataset folder with the run's plots and tables. |
| `tests/pbit/run_pbit_cc_test.m` | p-bit telegraph test under a constant current: check, di_check, ramp, ladder, hold. `help run_pbit_cc_test` lists every field and its default. |
| `tests/pbit/pbit_cc_selftest.m` | Self-test of the constant-current test (simulator only): 28 checks in 10 scenarios (found, not_found, headroom, open, short, reversed / ignored `DI`, budget, argument errors). Run it after any change. |
| `analysis/pbit/pbit_levels.m` | Telegraph detector: KDE modes split into two main levels, hysteresis states, abrupt / stepwise / gradual transitions, P_hiR, raw and corrected rates, dwell times, and the time spent between the levels. |
| `analysis/pbit/pbit_sigmoid_fit.m` | Logistic fit of P_hiR(V) that returns V50 and the width w. |
| `analysis/pbit/pbit_report.m` | Plots and tables for one dataset folder. |
| `analysis/pbit/pbit_write_report.m` | Write cycles, multi-level SET and write p-bit of one hold / check run (plans `'cyc'`, `'mlw'`, `'pv'`): per-hold ratios, HRS / LRS window, levels per bias, P(\|V\|) with a logistic fit. |
| `analysis/pbit/pbit_gibbs_report.m` | Time-multiplexed Ising network of one run with `gibbs` phases: per block the measured state law against Boltzmann (and simulated ideal chains), P(m = +1) against the field, block comparisons (e.g. F against AF). |

## Quick start

```matlab
setup_paths('zhengliang_lin');
ph = {struct('type', 'check'), ...
      struct('type', 'find', 'v_start', 0.600, 'v_step', 0.005, 'v_stop', 0.720, ...
             'probe_s', 30, 'eval_s', 10), ...
      struct('type', 'map', 'n_rounds', 2, 'hold_s', 30)};
plan = struct('ceiling_V', 0.75, 'label', 'telegraph');
plan.phases = ph;
out = run_pbit_plan(@device_052s_R2C2_pbit, 'sim', plan, 0.024);   % rehearsal first
out = run_pbit_plan(@device_052s_R2C2_pbit, 'real', plan, 0.024);  % then the 4200A
```

`'sim'` writes everything into a temporary folder, which is printed as
`PBIT sim data in ...`. `'real'` is refused before any bias (error
`run_pbit_plan:GatesClosed` / `run_pbit_cc:GatesClosed`) unless the device file
itself sets `cfg.safety.compliance_confirmed` and `limits_confirmed` to true,
which is done only after the run's spec table is approved. The runners open the
gates for the simulator only (fixed 2026-12-08; before that, both runners also
opened them in `'real'`).

## Phases

| Phase | What it does | Goal outcome | Other outcomes |
|---|---|---|---|
| `check` | Contact check at +0.05 V, then one read at `cfg.read.voltage` | `ok` | stop on open / short |
| `prepare` | Holds at `biases_V` in order, each followed by 0 V and a read; ends when the read R is inside [`r_lo_Ohm`, `r_hi_Ohm`]. A hold ends early once the median R at bias of the last 10 samples passes `hold_stop_ohm` (checked every 1 s) and, when R is brought down, right after its first compliance hit (decision note `compliance hit`; the 5-hit stop still applies) | `ready` | `overshoot`, `not_ready` |
| `find` | Steps the bias from `v_start` to `v_stop` and evaluates every `eval_s`. Ends at the first bias where it switches; the bias stays on. With `probe_max_s` > `probe_s`, a step that is still drifting at `probe_s` (the median R of the last `eval_s` differs by `drift_frac` or more from the `eval_s` before) stays on, one `eval_s` at a time, up to `probe_max_s` (action `extend`). | `found` | `jumped` (the median R of the last `jump_window_s` is `jump_ratio` × above or below the median R of the phase's first `eval_s` window), `not_found` |
| `map` | Rounds of holds at center + `offsets_V` in random order. Fits P(V) each round and recenters on V50, limited to `max_shift_V` per round and `max_total_shift_V` in total. With `drift_dP` (default 0.3; NaN = off) every round also starts and ends with a hold at the center; when the two P_hiR differ by more than `drift_dP`, V50 moved during the round, so the round neither recenters nor enters the all-rounds fit (action `drift`). | `done` | `no_center`, `lost`, `drift` (every round drifted) |
| `track` | Windows of `window_s`; steps the bias by `v_step` to keep P_hiR between `p_lo` and `p_hi`, within ±`range_V` | `done` | `lost`, `no_center`, `bad_bias` |
| `hold` | One long hold at `V_V`, or else the last tracked bias, V50 or the found V. With `v_min` / `v_max`, a bias outside [`v_min`, `v_max`] is refused before it is applied | `done` | `no_center`, `bad_bias` |
| `gibbs` | Time-multiplexed Gibbs sampling of a small Ising problem (J, h; 1 to 8 spins) on the one cell, used as a write p-bit. One update of spin i is one write attempt: an optional pre hold at `pre_V` and a check, a hold at `set_V` and a check (R_pre), an attempt at \|V\| = clip(V50_V + 2 β w_V I_i, v_lo, v_hi) with the sign of `reset_sign` and a check (R_post). `detect` `'rise'` (default): m_i = +1 when R_post / R_pre > 1 + θ; `'drop'` (θ < 1): m_i = +1 when R_post / R_pre < 1 − θ, for a cell whose stochastic switch is a SET (then `set_V` is its RESET). An update with R_pre above `r_pre_max_Ohm` or below `r_pre_min_Ohm` keeps m_i (valid 0). Writes `pbit_gibbs.csv` and one JSON per block | `done` | `bad_bias` (set_V, v_hi or \|pre_V\| above the ceiling, before any bias) |

The first phase that misses its goal ends the run. Its outcome is the result
(e.g. "not found up to 0.72 V"), not a failure.

In `map` and `track`, `slope_sign` NaN (the default) means the run's sign of
dP_hiR/dV: that of the last fit when it is +1 or -1, else `cfg.pbit.slope_sign`.

## Safety

- `'real'` needs the device file's own gates (`compliance_confirmed`,
  `limits_confirmed`) set to true; otherwise the run is refused before any bias.
- `plan.ceiling_V` must be at or below the device file's `cfg.safety.max_abs_voltage`.
  Every explicit bias in the phases must be at or below `plan.ceiling_V`.
- `compliance_A` must be at most 0.8 × the device file's `cfg.safety.max_abs_current`
  (the kit's emergency abort).
- Stop criteria (status `aborted`, reason `stop criterion: ...`):
  - `stop_after_hits` (5) consecutive compliance hits;
  - R < `short_ohm` (20 Ω) on `short_points` (3) samples at bias;
  - R > `open_ohm` (1 MΩ), or no current, for `open_s` (5 s);
  - instrument status other than ok;
  - every kit abort (30 mA, voltage limit, duration).
- `budget_s` (default 0.9 × `cfg.safety.max_test_duration`) ends the run normally.
  A plan whose estimate exceeds that limit is refused before any bias.
- There is **no** "×10 read change" stop and no reference-read CV gate. Switching
  and level changes are what this test measures.
- Follow the kit rules: simulate first, and do a small run before a long one.

## Output

- Run directory `data/raw/<date_time>_device_<id>_pbit_test/`, the master copy
  (never edited afterwards):
  - `measurement_data.csv`: one row per sample; `sample_kind` is bias / read / contact.
  - `pbit_decisions.csv`: one row per evaluated window and the action taken.
  - `pbit_holds.csv`: one row per constant-bias hold.
  - `pbit_run.png`, plus the kit's metadata and `run_summary.txt`.
- Dataset folder `analysis/<date>_<device>_<label>/NN_PBIT_<V>V/`, made by
  `file_dataset`, with:
  - `raw/` (a copy of the run directory);
  - `pbit_overview.png`, `pbit_PV.png`, `pbit_track.png`, `pbit_dwell.png`, `pbit_rates.png`;
  - `pbit_report_holds.csv`, `pbit_report_rounds.csv`, `pbit_summary.txt`.

  The verdict is STOP only after a safety stop, a kit abort or a failed run.

## Detector (`pbit_levels`, defaults)

x = log10 R. Each sample is weighted by the time to the next one. The noise σ is
1.4826 × MAD(diff x) / √2.

1. **Modes.** A time-weighted kernel density of x (bandwidth 1.5σ). Neighbouring
   modes are merged while they are closer than max(8σ, log10 1.10) or the density
   between them stays above 0.6 × the smaller peak. Modes holding < 2 % of the
   time are dropped; `n_modes` counts the rest.
2. **Levels.** The kept modes are cut into a low and a high group where the
   time-weighted between-group variance is largest (`level_pick` `'split'`). The
   heaviest mode of each group gives a level; the other modes are intermediate
   levels. The two levels count only if they are ≥ 8σ and ≥ 10 % apart and the
   lighter group holds ≥ 2 % of the time. `min_rel_step` 0.10 keeps the
   sub-levels of 052s R2C2 (a few % apart; main step ≥ 25 %) in one level; lower
   it for a device with a smaller step. `level_method` `'twomeans'` gives the v1
   split.
3. **States.** Hysteresis at 25 % of the step. Time on an intermediate level
   counts for the state it was reached from; `frac_between` is the fraction of
   time spent between the two hysteresis bands. Samples more than 50 % of the step
   beyond either level are "out".
4. **Transitions.** A transition is abrupt when it takes ≤ 3 samples, and
   stepwise when it is slower but its single-sample jumps of ≥ 5σ add up to at
   least half of the way (a step through intermediate levels; counted as abrupt
   and in `n_stepwise`). Anything else is gradual (drift).
5. **Switching.** At least 4 transitions with both directions seen, at most
   max(1, 25 %) of them gradual, and less than 20 % of the time out.

Corrected rates undo the flips that happen between samples (two-state Markov
model). A monotonic drift crosses the threshold at most once and does so
gradually, so it is never reported as switching. `pbit_selftest` checks this on
the real J and K holds. It also checks the recorded p-bit runs of 2026-11-28
(run S: map holds h1–h4 switch, h5, h6 and h10–h15 do not; run T: none of the
20 s windows switches), a synthetic 3-level trace (P_hiR within 0.03, transition
count within 10 %) and a fast flicker between two sub-levels about 4 % apart,
which must not switch.

## Constant-current test

Under a voltage bias the resistance of 052s R2C2 drifted up, the current fell
and the telegraph stopped within minutes. `run_pbit_cc` holds the current
instead and reads the device voltage; R = V / I_set.

```matlab
setup_paths('zhengliang_lin');
plan = struct('ceiling_V', 2.0, 'vcomp_V', 1.0, 'i_max_A', 8.6e-3, 'compliance_A', 20e-3, ...
              'label', 'cc_telegraph');
plan.phases = {struct('type', 'check'), struct('type', 'di_check'), ...
               struct('type', 'ramp', 'i_stop_A', 6e-3), ...
               struct('type', 'ladder', 'i_start_A', 6.4e-3, 'i_stop_A', 8.6e-3), ...
               struct('type', 'hold', 'duration_s', 600)};
out = run_pbit_cc(@device_052s_R2C2_pbit, 'sim', plan);    % rehearsal first
out = run_pbit_cc(@device_052s_R2C2_pbit, 'real', plan);   % then the 4200A
```

- The device file must opt in: `cfg.safety.max_source_current` (the kit default
  0 refuses every current); `plan.i_max_A` may not exceed it.
- `di_check` comes first: 0 A, then 0.1 mA at 0.2 V voltage compliance, TV and TI
  read back. KXCI acknowledges commands it does not execute, so a reversed or
  ignored `DI` (or a wrong range code) must fail here, before any real current.
- Stops: 5 consecutive voltage-compliance hits (open or R too high), V / I below
  20 Ohm on 3 samples (short or reversed source), TI more than 20 % off on 3
  checks, any instrument status other than ok, a failed di_check.
- Headroom (V near 0.95 x vcomp) ends a step or a hold as data, not as a fault.
- `DI` / `TV`, the range code (`cfg.instrument.smu_current_range_code`) and the
  `TV` reply format are UNVERIFIED on this 4200A until the first di_check passes.

## Limits

- One sample every ~0.078 s (SMU `DV` + `TI`), so dwells shorter than ~0.2 s are
  not resolved. Faster sampling needs new kit-level commands; current bias is in
  `run_pbit_cc` (kit `DI` / `TV`, 2026-11-29).
- After a `lost` or `jumped` outcome there is no automatic recovery: the agent or
  operator decides whether to run `prepare`.
- The detector assumes two main levels. Time on an intermediate level counts for
  the state it was reached from (see `frac_between`), and σ comes out too large
  when jumps are very frequent (a jump every few samples), which can hide a
  small step.

## History

- 2026-11-28, v1: first version.
- 2026-11-28, v2: detector v2 (KDE modes, split pick, stepwise transitions;
  calibrated on runs S and T), `map` drift check (`drift_dP`), slope-sign guard
  in `map` / `track`, `hold` `v_min` / `v_max`, simulator `V50_drift_V_per_s`,
  and two more simulator scenarios (`map_drift`, `hold_range`).
- 2026-11-29: constant-current test (`run_pbit_cc`, `run_pbit_cc_test`,
  `pbit_cc_selftest`) on the kit's new `set_current` / `measure_voltage`;
  current-source mode in `PbitSimDevice` (`pbit_selftest` still 45 / 0).
- 2026-12-08 / 12-09 (R4C5 campaign): `pbit_r4c5_plans`, `pbit_write_report`,
  `PbitSimDevice` `polarity` / `set_state_hz` (2026-12-08); the `gibbs` phase,
  `pbit_gibbs_report` and `pbit_gibbs_selftest` (installed 2026-12-09 00:28);
  gibbs `pre_V` / `pre_s` (2026-12-09 01:31). This section was not updated at
  the time; the entry was added on 2026-12-09.
- 2026-12-09: gibbs `detect` (`'rise'` | `'drop'`; `'drop'` for a cell whose
  stochastic switch is a SET, as R4C5 in its low state) and `r_pre_min_Ohm`
  (an update whose set_V hold left R_pre below it keeps m_i); the JSON of a
  block and the BLOCK line of `pbit_gibbs_report` show `detect`;
  `pbit_gibbs_selftest` 38 / 0 (4 more refusals, 5 drop checks),
  `pbit_selftest` 45 / 0.
