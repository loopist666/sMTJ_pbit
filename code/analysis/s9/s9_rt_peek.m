function s9_rt_peek(runDir, phases, label)
%S9_RT_PEEK  R(t) inside selected holds of a finished run (offline).
%
%   S9_RT_PEEK(runDir, phases, label) loads measurement_data.csv of the
%   finished run in runDir and, for every hold phase index in PHASES, prints
%   the bias, number of samples, sample interval, R at bias at the first,
%   2nd, 3rd, 5th, 10th and last sample, the ratio last / first, the time at
%   which R first crosses halfway between the first and last sample (t50) and
%   the largest drop between consecutive samples with its time. Then the read
%   (check, sample_kind 'read') right before and after the hold.

T = readtable(fullfile(runDir, 'measurement_data.csv'), 'TextType', 'string');
for p = phases(:)'
    sel = T.phase_index == p & T.phase_type == "hold";
    if ~any(sel)
        fprintf('%s phase %d: no hold samples\n', label, p);
        continue;
    end
    t = T.t_hold_s(sel);
    R = T.resistance_Ohm(sel);
    V = T.applied_voltage_V(sel);
    n = numel(R);
    idx = unique(min([1 2 3 5 10 n], n));
    dR = R(2:end) ./ R(1:end - 1);
    [mn, km] = min(dR);
    half = (R(1) + R(end)) / 2;
    if R(end) < R(1)
        k50 = find(R <= half, 1);
    else
        k50 = find(R >= half, 1);
    end
    if isempty(k50); t50 = NaN; else; t50 = t(k50); end
    rdB = T.resistance_Ohm(T.phase_index == p - 1 & T.sample_kind == "read");
    rdA = T.resistance_Ohm(T.phase_index == p + 1 & T.sample_kind == "read");
    if isempty(rdB); rdB = NaN; end
    if isempty(rdA); rdA = NaN; end
    fprintf(['%s phase %d: bias %+.3f V, %d samples, dt %.3f s, t1 %.3f s; R at bias %s (samples %s); ' ...
        'last/first %.3f; t50 %.3f s; biggest step x%.3f at %.3f s; read before %.2f, after %.2f Ohm\n'], ...
        label, p, median(V), n, median(diff(t)), t(1), mat2str(round(R(idx)', 2)), mat2str(idx), ...
        R(end) / R(1), t50, mn, t(km + 1), rdB(end), rdA(end));
end
end
