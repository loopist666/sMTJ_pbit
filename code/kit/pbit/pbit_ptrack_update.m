function [c, Vn, action, note] = pbit_ptrack_update(c, w, p)
%PBIT_PTRACK_UPDATE  One window of the power-tracking controller (pure function, no instrument).
%
%   c = PBIT_PTRACK_UPDATE([], [], p)                    start state: scan at p.p_start_W
%   [c, Vn, action, note] = PBIT_PTRACK_UPDATE(c, w, p)  after one window
%
%   p   fields of cfg.pbit_ptrack (checked by RUN_PBIT_PTRACK_TEST): p_start_W,
%       dp_W, p_min_W, p_max_W, dv_max_V, v_min, v_max, quiet_windows,
%       p_hiR_low, notfound_windows, headroom_windows, headroom_frac
%   w   one window: index, t_end_s, V_V (bias of the window), R_H_Ohm (80th
%       percentile of R), P_H_W (V^2 / R_H), n_trans, excursion (logical),
%       p_hiR
%   c   state: state ('scan' | 'hold'), P_target_W, quiet, n_pmax_quiet,
%       n_headroom, found, found_window, found_t_s, found_V_V,
%       found_P_target_W, found_P_H_W, found_I_H_A, done ('' | 'not_found' |
%       'headroom'), done_note
%   Vn  bias of the next window [V]; action: 'found' | 'hold' | 'scan_up' |
%       'rescan_up' | 'hold_down' | 'no_data'
%
%   Rules (P0 = the target in force during the window):
%     scan  an excursion -> hold (the first one is recorded as found: t, V,
%           P_target, P_H, I_H = V / R_H); else P_target = min(P0 + dp_W, p_max_W)
%     hold  0 transitions -> quiet + 1, else quiet = 0; quiet >= quiet_windows
%           -> scan and P_target + dp_W; transitions > 0 and p_hiR < p_hiR_low
%           -> P_target = max(P0 - dp_W, p_min_W)
%     Vn = sqrt(P_target R_H), clamped to V_V +/- dv_max_V, then to
%     [v_min, v_max] (no finite R_H: Vn = V_V, nothing else changes)
%     done 'not_found': P0 at p_max_W with 0 transitions for notfound_windows
%          windows in a row; 'headroom': V_V at v_max and P_H < headroom_frac P0
%          for headroom_windows windows in a row
%
%   See also RUN_PBIT_PTRACK_TEST, PBIT_PTRACK_SELFTEST.

if isempty(c)
    c = struct('state', 'scan', 'P_target_W', p.p_start_W, 'quiet', 0, 'n_pmax_quiet', 0, ...
               'n_headroom', 0, 'found', false, 'found_window', NaN, 'found_t_s', NaN, ...
               'found_V_V', NaN, 'found_P_target_W', NaN, 'found_P_H_W', NaN, ...
               'found_I_H_A', NaN, 'done', '', 'done_note', '');
    Vn = NaN;
    action = 'init';
    note = '';
    return;
end
V = w.V_V;
Vn = V;
P0 = c.P_target_W;
if ~(isfinite(w.R_H_Ohm) && w.R_H_Ohm > 0)
    action = 'no_data';
    note = 'no finite R in the window: V and P_target kept';
    return;
end
nTr = w.n_trans;
if strcmp(c.state, 'scan')
    if w.excursion
        c.state = 'hold';
        c.quiet = 0;
        action = 'hold';
        if ~c.found
            c.found = true;
            c.found_window = w.index;
            c.found_t_s = w.t_end_s;
            c.found_V_V = V;
            c.found_P_target_W = P0;
            c.found_P_H_W = w.P_H_W;
            c.found_I_H_A = V / w.R_H_Ohm;
            action = 'found';
        end
        note = sprintf('excursion (%d transitions): hold at P_target %.3f mW', nTr, 1e3 * P0);
    else
        c.P_target_W = min(P0 + p.dp_W, p.p_max_W);
        action = 'scan_up';
        note = sprintf('no excursion: P_target %.3f -> %.3f mW', 1e3 * P0, 1e3 * c.P_target_W);
    end
else
    if nTr == 0; c.quiet = c.quiet + 1; else; c.quiet = 0; end
    if c.quiet >= p.quiet_windows
        c.state = 'scan';
        c.quiet = 0;
        c.P_target_W = min(P0 + p.dp_W, p.p_max_W);
        action = 'rescan_up';
        note = sprintf('%d quiet windows: scan again, P_target %.3f -> %.3f mW', p.quiet_windows, ...
                       1e3 * P0, 1e3 * c.P_target_W);
    elseif nTr > 0 && isfinite(w.p_hiR) && w.p_hiR < p.p_hiR_low
        c.P_target_W = max(P0 - p.dp_W, p.p_min_W);
        action = 'hold_down';
        note = sprintf('P_hiR %.2f < %.2f: P_target %.3f -> %.3f mW', w.p_hiR, p.p_hiR_low, ...
                       1e3 * P0, 1e3 * c.P_target_W);
    else
        action = 'hold';
        note = sprintf('hold at P_target %.3f mW (%d transitions, quiet %d)', 1e3 * P0, nTr, c.quiet);
    end
end
if P0 >= p.p_max_W * (1 - 1e-9) && nTr == 0
    c.n_pmax_quiet = c.n_pmax_quiet + 1;
else
    c.n_pmax_quiet = 0;
end
if V >= p.v_max - 1e-9 && w.P_H_W < p.headroom_frac * P0
    c.n_headroom = c.n_headroom + 1;
else
    c.n_headroom = 0;
end
Vn = sqrt(c.P_target_W * w.R_H_Ohm);
Vn = min(max(Vn, V - p.dv_max_V), V + p.dv_max_V);
Vn = min(max(Vn, p.v_min), p.v_max);
Vn = round(Vn, 6);
if c.n_pmax_quiet >= p.notfound_windows
    c.done = 'not_found';
    c.done_note = sprintf('P_target at p_max %.3f mW with 0 transitions for %d windows', ...
                          1e3 * p.p_max_W, c.n_pmax_quiet);
elseif c.n_headroom >= p.headroom_windows
    c.done = 'headroom';
    c.done_note = sprintf('V at v_max %.3f V and P_H %.3f mW < %.2f x P_target %.3f mW for %d windows', ...
                          p.v_max, 1e3 * w.P_H_W, p.headroom_frac, 1e3 * P0, c.n_headroom);
end
note = sprintf('%s; V %.4f -> %.4f V', note, V, Vn);
end
