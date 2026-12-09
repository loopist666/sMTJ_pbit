function m = smtj_trace_metrics(t, x, win, tau_s)
%SMTJ_TRACE_METRICS  Noise metrics of one constant-bias record (repo definitions).
%
%   m = SMTJ_TRACE_METRICS(t, x, win) with t [s] from the hold start, x = |I|
%   [A] and win = [t_lo t_hi] [s]; m = SMTJ_TRACE_METRICS(t, x, win, tau_s)
%   sets the EMA time constant (default 2 s).
%
%   The causal EMA baseline runs over the whole record from its first reading
%   (b_0 = x_0, r_i = x_i - b_{i-1}, b_i = b_{i-1} + (1 - exp(-dt_i/tau)) r_i);
%   the statistics use the readings inside the window. A record shorter than
%   the window uses its end (t_hi = T); if fewer than 5 s remain, t_lo drops
%   to min(t_lo, T/3); m.window_note says so.
%
%   m fields: n, t_lo, t_hi, T_s, dt_med_s, mean_A, std_A, median_A,
%   sigma_resid_A, ac1_resid, tail_frac (|z| > 3 of standardized diff(x)),
%   band_rms_A (0.2-3 Hz band of the uniformly resampled window, FFT),
%   drift_A_per_s (linear slope), events_hz (residual hysteresis events for
%   h = 5, 20, 100, 500 uA), window_note.
%
%   See also SMTJ_REFERENCE, SMTJ_ANALYZE.

if nargin < 4 || isempty(tau_s); tau_s = 2; end
t = double(t(:));
x = double(x(:));
k = isfinite(t) & isfinite(x);
t = t(k);
x = x(k);
m = struct('n', 0, 't_lo', NaN, 't_hi', NaN, 'T_s', NaN, 'dt_med_s', NaN, 'mean_A', NaN, ...
    'std_A', NaN, 'median_A', NaN, 'sigma_resid_A', NaN, 'ac1_resid', NaN, 'tail_frac', NaN, ...
    'band_rms_A', NaN, 'drift_A_per_s', NaN, 'events_hz', NaN(1, 4), 'window_note', '');
if numel(t) < 3
    m.window_note = 'fewer than 3 readings';
    return;
end
[t, o] = sort(t);
x = x(o);
T = t(end);
m.T_s = T;
lo = win(1);
hi = min(win(2), T);
if hi - lo < 5
    lo = min(lo, T / 3);
    m.window_note = sprintf('record %.1f s: window shortened to %.1f-%.1f s', T, lo, hi);
elseif win(2) > T
    m.window_note = sprintf('record %.1f s: window ends at %.1f s', T, hi);
end
m.t_lo = lo;
m.t_hi = hi;

% causal EMA residual over the whole record
r = NaN(size(x));
b = x(1);
for i = 2:numel(x)
    r(i) = x(i) - b;
    b = b + (1 - exp(-(t(i) - t(i - 1)) / tau_s)) * r(i);
end
w = t >= lo & t <= hi;
xw = x(w);
tw = t(w);
rw = r(w & isfinite(r));
m.n = numel(xw);
if m.n < 3
    m.window_note = strtrim([m.window_note ' fewer than 3 readings in the window']);
    return;
end
m.dt_med_s = median(diff(tw));
m.mean_A = mean(xw);
m.std_A = std(xw);
m.median_A = median(xw);
if numel(rw) >= 3
    m.sigma_resid_A = std(rw);
    c = corrcoef(rw(1:end - 1), rw(2:end));
    m.ac1_resid = c(1, 2);
    hs = [5 20 100 500] * 1e-6;
    for j = 1:numel(hs)
        m.events_hz(j) = local_events(rw, hs(j)) / max(hi - lo, eps);
    end
end
dx = diff(xw);
if numel(dx) >= 3 && std(dx) > 0
    z = (dx - mean(dx)) / std(dx);
    m.tail_frac = mean(abs(z) > 3);
end
pc = polyfit(tw - tw(1), xw, 1);
m.drift_A_per_s = pc(1);
m.band_rms_A = local_band(tw, xw, m.dt_med_s, [0.2 3]);
end

% ------------------------------------------------------------------------
function n = local_events(r, h)
% Transitions between the +h and -h hysteresis states of the residual.
s = 0;
n = 0;
for i = 1:numel(r)
    if r(i) > h
        if s == -1; n = n + 1; end
        s = 1;
    elseif r(i) < -h
        if s == 1; n = n + 1; end
        s = -1;
    end
end
end

function v = local_band(t, x, dt, band)
v = NaN;
if ~(dt > 0) || numel(t) < 16
    return;
end
tg = (t(1):dt:t(end))';
if numel(tg) < 16
    return;
end
xg = interp1(t, x, tg, 'linear');
xg = xg - polyval(polyfit(tg - tg(1), xg, 1), tg - tg(1));
N = numel(xg);
f = (0:N - 1)' / (N * dt);
f(f > 1 / (2 * dt)) = f(f > 1 / (2 * dt)) - 1 / dt;    % signed frequencies
X = fft(xg);
X(abs(f) < band(1) | abs(f) > band(2)) = 0;
y = real(ifft(X));
v = sqrt(mean(y .^ 2));
end
