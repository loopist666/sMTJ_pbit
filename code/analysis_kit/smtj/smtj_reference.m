function ref = smtj_reference()
%SMTJ_REFERENCE  Reference numbers and fixed conformance criteria (018S R4C4 / R4C5).
%
%   ref = SMTJ_REFERENCE() returns the msee_1029 numbers of
%   github.com/loopist666/sMTJ_annealing (results/msee_1029_analysis, same cell,
%   read -1 V, compliance 105 mA, no field, prep about 17.9 s, metrics of
%   results/device_figures_20261113/build.py) and the criteria fixed BEFORE any
%   new data (2026-12-06):
%
%       C1  mean|I|(after +prep) - mean|I|(after -prep) >= 10 mA, every cycle
%       C2  after +prep in [45.2, 58.1] mA and after -prep in [26.7, 35.9] mA
%           (the +-1.5 V / +-2 V reference ranges widened by 10 %)
%       C3  sigma_resid(active) / sigma_resid(quiet) >= 10, quiet < 30 uA,
%           active > 50 uA
%       C4  C1-C3 in every cycle
%       CONFORMS = C1-C4 hold; PARTIAL = C1 and C3 hold but C2 fails;
%       NOT = otherwise.
%   Informational only: increment tail fraction, residual AC1, band RMS
%   0.2-3 Hz, drift, short-read levels.
%
%   Metric definitions (SMTJ_TRACE_METRICS): x = |I|; causal EMA baseline
%   b_0 = x_0, r_i = x_i - b_{i-1}, b_i = b_{i-1} + (1 - exp(-dt_i / 2 s)) r_i;
%   sigma_resid = std(r) over 10-140 s of a long read (2-19 s of a short read).
%
%   See also SMTJ_ANALYZE, SMTJ_TRACE_METRICS.

ref.source = ['github.com/loopist666/sMTJ_annealing results/msee_1029_analysis ' ...
              '(018S R4C4 = R4C5, read -1 V, compliance 105 mA, no field)'];
ref.read_V = -1.0;
ref.ema_tau_s = 2;
ref.window_long_s = [10 140];
ref.window_short_s = [2 19];
ref.window_other_s = [2 Inf];

% long reads (10-140 s), mean |I| [mA] and sigma_resid [uA]
ref.after_pos15 = struct('mean_mA', [50.2 51.7], 'sigma_uA', [6.1 9.8], 'sigma_med_uA', 7.8);
ref.after_neg15 = struct('mean_mA', [29.7 31.8], 'sigma_uA', [128 314], 'sigma_med_uA', 257);
ref.after_pos20 = struct('mean_mA', [52.2 52.8], 'sigma_uA', [4.9 6.7]);
ref.after_neg20 = struct('mean_mA', [30.4 32.6], 'sigma_uA', [89 213]);
ref.initial     = struct('mean_mA', [24.6 27.2], 'sigma_uA', [336 1002]);
ref.read_after_long_m15 = struct('mean_mA', 37.6, 'sigma_uA', 23);
ref.short_after_pos_mA = 52.2;
ref.short_after_neg_mA = 33.7;
ref.band_rms_uA = struct('after_pos', 3.3, 'after_neg', 125);
ref.prep_mA = struct('pos15', 87.1, 'neg15', 79.2, 'pm20', 105);
ref.test_read_m15_mA = [68 72.5];
ref.active_drift_mA_per_record = -1;

% fixed criteria
ref.crit.C1_min_gap_mA = 10;
ref.crit.C2_pos_mA = [45.2 58.1];
ref.crit.C2_neg_mA = [26.7 35.9];
ref.crit.C3_ratio_min = 10;
ref.crit.C3_quiet_max_uA = 30;
ref.crit.C3_active_min_uA = 50;
end
