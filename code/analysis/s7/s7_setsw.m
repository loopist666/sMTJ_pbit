function E = s7_setsw(runs, outDir)
% S7_SETSW  Offline: abrupt switching events inside bias holds (finished runs only).
%   runs: struct array with fields tag, raw (raw run dir), holds (s7_holds.csv).
%   For every hold / prepare step with |V| >= 0.5 V, the R-at-bias trace is
%   scanned for the largest change in log R within <= 2 samples (first 2
%   samples skipped). SET (V > 0): event if drop > 5 % and > 8 robust SD of
%   the sample-to-sample log changes. RESET (V < 0): event if rise > 3 % and
%   > 8 robust SD.
if ~exist(outDir, 'dir'); mkdir(outDir); end
fid = fopen(fullfile(outDir, 's7_setsw.txt'), 'w');
c = onCleanup(@() fclose(fid));
E = struct('tag', {}, 'V', {}, 'role', {}, 'hi', {}, 'ev', {}, 'tsw', {}, 'dlog', {}, ...
    'dur', {}, 'Rpre', {}, 'Rpost', {}, 't', {}, 'Rb', {});
for r = 1:numel(runs)
    H = readtable(runs(r).holds, 'TextType', 'string');
    D = readtable(fullfile(runs(r).raw, 'measurement_data.csv'), 'TextType', 'string');
    D = D(D.sample_kind == "bias", :);
    sel = abs(H.bias_V) >= 0.5;
    Hs = H(sel, :);
    for k = 1:height(Hs)
        q = D.hold_index == Hs.hold_index(k) & D.phase_index == Hs.phase_index(k);
        t = D.t_hold_s(q);
        R = D.resistance_Ohm(q);
        ok = isfinite(t) & isfinite(R) & R > 0;
        t = t(ok);
        R = R(ok);
        [t, ix] = sort(t);
        R = R(ix);
        e = struct('tag', runs(r).tag, 'V', Hs.bias_V(k), 'role', Hs.role(k), 'hi', Hs.hold_index(k), ...
            'ev', false, 'tsw', NaN, 'dlog', NaN, 'dur', NaN, 'Rpre', Hs.R_pre(k), 'Rpost', Hs.R_post(k), ...
            't', t, 'Rb', R);
        if numel(R) >= 6
            y = log(R);
            dy = diff(y);
            s = 1.4826 * median(abs(dy - median(dy)));
            d1 = [dy; NaN];
            d2 = [y(3:end) - y(1:end-2); NaN; NaN];
            d1(1:2) = NaN;
            d2(1:2) = NaN;
            e.dur = t(end);
            if e.V > 0
                [m1, i1] = min(d1);
                [m2, i2] = min(d2);
                if m2 < m1
                    m = m2; i = i2 + 1;
                else
                    m = m1; i = i1 + 1;
                end
                e.dlog = m;
                e.ev = m < log(0.95) && m < -8 * s;
            else
                [m1, i1] = max(d1);
                [m2, i2] = max(d2);
                if m2 > m1
                    m = m2; i = i2 + 1;
                else
                    m = m1; i = i1 + 1;
                end
                e.dlog = m;
                e.ev = m > log(1.03) && m > 8 * s;
            end
            e.tsw = t(min(i, numel(t)));
        end
        E(end + 1) = e; %#ok<AGROW>
    end
end
tags = unique(string({E.tag}), 'stable');
for r = 1:numel(tags)
    for sgn = [1 -1]
        sel = string({E.tag}) == tags(r) & sign([E.V]) == sgn;
        if ~any(sel); continue; end
        Er = E(sel);
        ev = [Er.ev];
        nm = 'SET';
        if sgn < 0; nm = 'RESET'; end
        local_pr(fid, '%s %s: %d holds/steps, %d with abrupt events\n', tags(r), nm, numel(Er), sum(ev));
        Vs = unique([Er.V]);
        for v = Vs
            sv = [Er.V] == v;
            Ev = Er(sv & ev);
            if isempty(Ev)
                local_pr(fid, '  %+.2f V: %d, events 0\n', v, sum(sv));
            else
                local_pr(fid, '  %+.2f V: %d, events %d; t_sw [%s] s of [%s] s; jump at bias [%s] %%; read %s\n', ...
                    v, sum(sv), numel(Ev), num2str([Ev.tsw], '%.2f '), num2str([Ev.dur], '%.1f '), ...
                    num2str(100 * (exp([Ev.dlog]) - 1), '%.0f '), local_reads(Ev));
            end
        end
    end
end
fig = figure('Visible', 'off', 'Position', [50 50 1500 520]);
evS = [E.ev] & [E.V] > 0;
evR = [E.ev] & [E.V] < 0;
subplot(1, 3, 1);
hold on;
ix = find(evS);
for k = ix
    plot(E(k).t, E(k).Rb / E(k).Rb(1), '-');
end
grid on;
xlabel('t in hold [s]');
ylabel('R at bias / first sample');
title(sprintf('abrupt SET events (%d)', numel(ix)));
subplot(1, 3, 2);
hold on;
ix = find(evR);
for k = ix
    plot(E(k).t, E(k).Rb / E(k).Rb(1), '-');
end
grid on;
xlabel('t in hold [s]');
ylabel('R at bias / first sample');
title(sprintf('abrupt RESET events (%d)', numel(ix)));
subplot(1, 3, 3);
hold on;
pS = [E.V] > 0;
rr = [E.Rpost] ./ [E.Rpre];
plot([E(pS & ~[E.ev]).Rpre], rr(pS & ~[E.ev]), 'o', 'Color', [0.6 0.6 0.6], 'DisplayName', 'SET, no event');
plot([E(evS).Rpre], rr(evS), 'rs', 'MarkerFaceColor', 'r', 'DisplayName', 'SET, abrupt event');
set(gca, 'XScale', 'log');
grid on;
xlabel('read before [Ohm] (log)');
ylabel('read after / before');
title('SET steps: read ratio vs start');
legend('Location', 'southwest');
exportgraphics(fig, fullfile(outDir, 's7_setsw.png'), 'Resolution', 110);
close(fig);
end

function s = local_reads(Ev)
s = '';
for k = 1:numel(Ev)
    s = [s, sprintf('%.0f->%.0f ', Ev(k).Rpre, Ev(k).Rpost)]; %#ok<AGROW>
end
s = char(strtrim(s));
end

function local_pr(fid, varargin)
s = char(sprintf(varargin{:}));
fprintf('%s', s);
fprintf(fid, '%s', s);
end
