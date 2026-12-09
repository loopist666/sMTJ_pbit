% SETSW_FIRST  Where does the SET change happen? First at-bias sample vs end.
S = 'C:\Users\Local Admin\.gemini\antigravity\brain\48a0dfe2-2f6f-4bf8-956e-ffeb7f72921e\scratch';
L = load(fullfile(S, 'ana', 's7', 'xsw', 's7_setsw.mat'));
E = L.E;
tags = unique(string({E.tag}), 'stable');
for r = 1:numel(tags)
    sel = find(string({E.tag}) == tags(r) & [E.V] > 0);
    rr = [E(sel).Rpost] ./ [E(sel).Rpre];
    big = sel(rr < 0.9);
    if isempty(big)
        fprintf('%s: no SET step with read ratio < 0.9\n', tags(r));
        continue;
    end
    t1 = arrayfun(@(e) e.t(1), E(big));
    b1 = arrayfun(@(e) e.Rb(1), E(big));
    b2 = arrayfun(@(e) e.Rb(min(3, numel(e.Rb))), E(big));
    be = arrayfun(@(e) e.Rb(end), E(big));
    rb = [E(big).Rpre];
    ra = [E(big).Rpost];
    fprintf(['%s: %d SET steps with read ratio < 0.9 (of %d): read %.1f -> %.1f Ohm (median); first sample at %.3f s; ' ...
        'R at bias first / 3rd / end %.1f / %.1f / %.1f Ohm; first/end %.3f (range %.3f..%.3f); read_before / Rbias_first %.2f, read_after / Rbias_end %.2f\n'], ...
        tags(r), numel(big), numel(sel), median(rb), median(ra), median(t1), median(b1), median(b2), median(be), ...
        median(b1 ./ be), min(b1 ./ be), max(b1 ./ be), median(rb ./ b1), median(ra ./ be));
end
% reference: no-switch states in the 7a staircase (+1.00..+1.05 V, read ~80-100 Ohm)
sel = find(string({E.tag}) == "7a" & [E.V] > 0.97 & [E.V] < 1.07);
fprintf('7a ref (+1.00/+1.05 V, no switch): read %.1f Ohm, R at bias first %.1f Ohm, ratio %.2f\n', ...
    median([E(sel).Rpre]), median(arrayfun(@(e) e.Rb(1), E(sel))), median([E(sel).Rpre] ./ arrayfun(@(e) e.Rb(1), E(sel))));
sel = find(string({E.tag}) == "7a" & [E.V] > 1.17);
fprintf('7a ref (+1.20..+1.30 V, after switch): read %.1f Ohm, R at bias end %.1f Ohm, ratio %.2f\n', ...
    median([E(sel).Rpost]), median(arrayfun(@(e) e.Rb(end), E(sel))), median([E(sel).Rpost] ./ arrayfun(@(e) e.Rb(end), E(sel))));
