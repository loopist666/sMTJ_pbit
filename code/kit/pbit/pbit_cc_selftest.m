function ok = pbit_cc_selftest(opt)
%PBIT_CC_SELFTEST  Self-test of the constant-current p-bit test (simulator only).
%
%   ok = PBIT_CC_SELFTEST()     runs every check
%   ok = PBIT_CC_SELFTEST(opt)  with options (struct; an unknown field is an error):
%       cfgFcn     device configuration function (default @device_052s_R2C2_pbit)
%       scenarios  default all: sim, found, not_found, headroom, open, short,
%                  di_rev, di_ign, budget, errors
%       keep_dirs  keep the temporary folders of passing scenarios (default false)
%
%   Checks:
%     sim        PBITSIMDEVICE under a current source: V = I R, the clamp at
%                vcomp (a hit; the current falls to vcomp / R), the drive and
%                the clock of advance_current, a reversed source (cc_gain -1)
%     found      RUN_PBIT_CC in 'sim' mode: check -> di_check -> ramp to 6 mA ->
%                ladder 6.8-8.4 mA -> 120 s hold on a device with I50 = 7.5 mA:
%                outcomes, the di_check (V/I within 5 % of the contact R),
%                I_best in [7.2, 7.8] mA, the hold windows switching, the
%                envelope (V < 1 V), TI along the steps, the ramp down to 0 A,
%                the final read and the files
%     not_found  I50 = 12 mA: the ladder ends not_found
%     headroom   R 162 Ohm: V passes 0.95 x vcomp at 6 mA; the ramp ends
%                headroom without a compliance hit; 6 ramp-down levels
%     open, short  device faults at 40 s: safety stop (compliance hits, short),
%                current straight to 0 A, no final read
%     di_rev, di_ign  reversed (cc_gain -1) and ignored (cc_gain 0) DI command:
%                di_check fails, the run stops at 0.1 mA, final read done
%     budget     budget_s 30: the run ends at the budget (completed)
%     errors     argument errors and the refused / failed paths
%   Prints SELFTEST PASS|FAIL <check>: <details> for every check and the total.
%   Never uses the instrument: every run is 'sim'.
%
%   See also RUN_PBIT_CC, RUN_PBIT_CC_TEST, PBITSIMDEVICE, PBIT_SELFTEST.

narginchk(0, 1);
if nargin < 1 || isempty(opt); opt = struct(); end
o = local_options(opt);
t0 = tic;
fprintf('SELFTEST started %s\n', char(datetime('now')));
C = struct('name', {}, 'pass', {}, 'details', {});
for k = 1:numel(o.scenarios)
    nm = char(o.scenarios{k});
    fprintf('SELFTEST scenario %s ---------------------------------------------\n', nm);
    n0 = numel(C);
    d = {};
    try
        if strcmp(nm, 'sim')
            C = local_sim(C);
        else
            [C, d] = local_scenario(C, nm, o.cfgFcn);
        end
    catch ex
        C = local_check(C, ['scenario ' nm], false, ['error: ' getReport(ex, 'extended', 'hyperlinks', 'off')]);
    end
    d = d(~cellfun(@isempty, d));
    if all([C(n0 + 1:end).pass]) && ~o.keep_dirs
        for j = 1:numel(d)
            if isfolder(d{j}); rmdir(d{j}, 's'); end
        end
    elseif ~isempty(d)
        fprintf('SELFTEST sim dirs kept: %s\n', strjoin(d, ', '));
    end
end
nP = sum([C.pass]);
nF = numel(C) - nP;
fprintf('SELFTEST TOTAL: %d pass, %d fail, %.0f s\n', nP, nF, toc(t0));
if nF > 0
    fprintf('SELFTEST FAILED: %s\n', strjoin({C(~[C.pass]).name}, ', '));
end
ok = nF == 0;
end

% ========================================================================
function o = local_options(opt)
o.cfgFcn = @device_052s_R2C2_pbit;
o.scenarios = {'sim', 'found', 'not_found', 'headroom', 'open', 'short', 'di_rev', 'di_ign', ...
               'budget', 'errors'};
o.keep_dirs = false;
f = fieldnames(opt);
for k = 1:numel(f)
    if ~isfield(o, f{k})
        error('pbit_cc_selftest:UnknownOption', 'Unknown option "%s".', f{k});
    end
    o.(f{k}) = opt.(f{k});
end
if ischar(o.scenarios) || isstring(o.scenarios); o.scenarios = cellstr(o.scenarios); end
end

function C = local_check(C, name, pass, details)
pass = isscalar(pass) && islogical(pass) && pass;
C(end + 1) = struct('name', name, 'pass', pass, 'details', details);
if pass; tag = 'PASS'; else; tag = 'FAIL'; end
fprintf('SELFTEST %s %s: %s\n', tag, name, details);
end

function C = local_sim(C)
% PBITSIMDEVICE under a current source (no run).
q = struct('R_low_Ohm', 100, 'noise_rel', 0, 'V50_V', 5, 'walk_V_per_rts', 0, 'jump_hz', 0, ...
           'drift_rate', 0, 'seed', 3);
s = PbitSimDevice(q);
[V, hit, Ia] = s.readVoltage(5e-3, 1.0);
C = local_check(C, 'sim V = I R', abs(V - 0.5) < 1e-3 && ~hit && abs(Ia - 5e-3) < 1e-12, ...
                sprintf('V %.5f V (expected 0.5), hit %d, I %.4g A', V, hit, Ia));
[V, hit, Ia] = s.readVoltage(5e-3, 0.3);
C = local_check(C, 'sim clamp at vcomp', V == 0.3 && hit && abs(Ia - 3e-3) < 1e-9, ...
                sprintf('V %.5f V (vcomp 0.3), hit %d, I %.4g A (expected 3e-3)', V, hit, Ia));
t1 = s.now_s();
s.advance_current(2, 5e-3);
C = local_check(C, 'sim drive and clock', abs(s.drive_V(5e-3) - 0.5) < 1e-12 && ...
                abs(s.now_s() - t1 - 2) < 1e-9, sprintf('drive %.4f V, clock +%.4f s', ...
                s.drive_V(5e-3), s.now_s() - t1));
q.cc_gain = -1;
s = PbitSimDevice(q);
[V, hit, Ia] = s.readVoltage(5e-3, 1.0);
C = local_check(C, 'sim reversed source', abs(V + 0.5) < 1e-3 && ~hit && Ia == -5e-3, ...
                sprintf('V %.5f V (expected -0.5), hit %d, I %.4g A', V, hit, Ia));
end

function plan = local_base_plan()
plan = struct('ceiling_V', 2.0, 'vcomp_V', 1.0, 'i_max_A', 8.6e-3, 'compliance_A', 20e-3, ...
              'label', 'selftest');
plan.phases = {struct('type', 'check'), struct('type', 'di_check'), ...
               struct('type', 'ramp', 'i_stop_A', 6e-3), ...
               struct('type', 'ladder', 'i_start_A', 6.8e-3, 'i_stop_A', 8.4e-3, 'i_step_A', 2e-4, ...
                      'dwell_s', 20), ...
               struct('type', 'hold', 'duration_s', 120)};
end

function s = local_base_sim()
s = struct('R_low_Ohm', 95, 'ratio', 1.15, 'V50_V', 0.7125, 'W_V', 0.01, 'walk_V_per_rts', 0, ...
           'jump_hz', 0, 'drift_rate', 0, 'noise_rel', 0.003, 'seed', 7);
end

function [C, dirs] = local_scenario(C, nm, cfgFcn)
% One simulator scenario through RUN_PBIT_CC ('sim' only, never 'real').
dirs = {}; %#ok<NASGU> (every case sets it)
plan = local_base_plan();
sim = local_base_sim();
switch nm
    case 'found'
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        s = out.summary;
        oc = local_outcomes(out);
        C = local_check(C, 'found outcomes', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'ok', 'ok', 'found', 'done'}), ...
                        sprintf('status %s, phases %s, reason: %s', out.status, strjoin(oc, ' '), out.reason));
        dR = local_num(s, 'di_R_Ohm') / local_num(s, 'R_contact_Ohm') - 1;
        C = local_check(C, 'found di_check', local_num(s, 'di_pass') == 1 && abs(dR) < 0.05, sprintf( ...
            'pass %g, 0 A: TI %.3g A, TV %.3g V; 0.1 mA: TI %.4g A, TV %.4g V, V/I %.4g Ohm vs contact %.4g Ohm', ...
            local_num(s, 'di_pass'), local_num(s, 'di_I0_A'), local_num(s, 'di_V0_V'), local_num(s, 'di_I1_A'), ...
            local_num(s, 'di_V1_V'), local_num(s, 'di_R_Ohm'), local_num(s, 'R_contact_Ohm')));
        Ib = local_num(s, 'I_best_A');
        C = local_check(C, 'found I_best', Ib >= 7.2e-3 - 1e-12 && Ib <= 7.8e-3 + 1e-12, sprintf( ...
            'I_best %.4g mA (P_hiR %.3f); %g switching step(s) %.4g-%.4g mA (sim I50 7.5 mA)', 1e3 * Ib, ...
            local_num(s, 'best_p_hiR'), local_num(s, 'n_switch_steps'), 1e3 * local_num(s, 'I_switch_first_A'), ...
            1e3 * local_num(s, 'I_switch_last_A')));
        nw = local_num(s, 'hold_windows');
        nsw = local_num(s, 'hold_switch_windows');
        C = local_check(C, 'found hold', nw >= 5 && nsw >= nw - 1 && local_num(s, 'hold_n_trans') >= 50, ...
            sprintf('%g/%g windows switching; %.4g mA for %.0f s: P_hiR %.3f, %g transitions, V %.4f -> %.4f V', ...
            nsw, nw, 1e3 * local_num(s, 'hold_I_A'), local_num(s, 'hold_s'), local_num(s, 'hold_p_hiR'), ...
            local_num(s, 'hold_n_trans'), local_num(s, 'hold_V_first_V'), local_num(s, 'hold_V_last_V')));
        C = local_check(C, 'found envelope', local_num(s, 'vmax_V') < 1.0 && ...
                        local_num(s, 'imax_A') <= 8.4e-3 + 1e-12, sprintf('vmax %.4f V, imax %.4g mA', ...
                        local_num(s, 'vmax_V'), 1e3 * local_num(s, 'imax_A')));
        S = local_table(out.run_dir, 'pbit_cc_steps.csv');
        tiOk = false;
        tiTxt = 'no steps table';
        if ~isempty(S)
            k = S.kind == "step";
            e = abs(S.I_meas_mean_A(k) ./ S.set_current_A(k) - 1);
            tiOk = any(k) && all(S.n_ti(k) >= 1) && all(e < 0.01);
            tiTxt = sprintf('%d steps, n_ti %d-%d, largest TI error %.2g', sum(k), min(S.n_ti(k)), ...
                            max(S.n_ti(k)), max(e));
        end
        C = local_check(C, 'found TI along the steps', tiOk, tiTxt);
        T = local_table(out.run_dir, 'measurement_data.csv');
        endOk = false;
        endTxt = 'no data';
        if ~isempty(T)
            rd = find(T.sample_kind == "rampdown");
            nExp = floor(local_num(s, 'hold_I_A') / 1e-3 - 1e-9) + 1;
            endOk = numel(rd) == nExp && T.set_current_A(rd(end)) == 0 && ...
                    isfinite(local_num(s, 'R_read_final_Ohm')) && T.sample_kind(end) == "read";
            endTxt = sprintf('%d ramp-down rows (expected %d), last at %.4g A, final read R %.4g Ohm', ...
                             numel(rd), nExp, T.set_current_A(rd(max(1, end))), local_num(s, 'R_read_final_Ohm'));
        end
        C = local_check(C, 'found ramp down and final read', endOk, endTxt);
        miss = [local_missing(out.run_dir, {'measurement_data.csv', 'pbit_cc_steps.csv', ...
                'pbit_cc_windows.csv', 'pbit_cc_run.png', 'pbit_cc_steps.png'}), ...
                local_missing(out.dataset_dir, {'pbit_cc_run.png', 'pbit_cc_steps.png', ...
                'pbit_cc_steps.csv', 'pbit_cc_windows.csv'})];
        C = local_check(C, 'found files', isempty(miss), sprintf('run %s, dataset %s; missing: %s', ...
                        out.run_dir, out.dataset_dir, local_list(miss)));
    case 'not_found'
        sim.V50_V = 1.14;
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        C = local_check(C, 'not_found', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'ok', 'ok', 'not_found'}) && ...
                        local_num(out.summary, 'n_switch_steps') == 0, sprintf('status %s, phases %s: %s', ...
                        out.status, strjoin(oc, ' '), local_note(out)));
    case 'headroom'
        sim.R_low_Ohm = 162;
        sim.V50_V = 1.5;
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        oc = local_outcomes(out);
        T = local_table(out.run_dir, 'measurement_data.csv');
        nRd = NaN;
        nHit = NaN;
        if ~isempty(T)
            nRd = sum(T.sample_kind == "rampdown");
            nHit = sum(T.compliance_hit(T.sample_kind == "bias"));
        end
        lastI = NaN;
        if ~isempty(out.steps); lastI = out.steps(end).set_current_A; end
        C = local_check(C, 'headroom', strcmp(out.status, 'completed') && ...
                        isequal(oc, {'ok', 'ok', 'headroom'}) && abs(lastI - 6e-3) < 1e-12 && ...
                        nRd == 6 && nHit == 0, sprintf(['status %s, phases %s, last step %.4g mA, ' ...
                        '%g ramp-down rows, %g hits: %s'], out.status, strjoin(oc, ' '), 1e3 * lastI, nRd, ...
                        nHit, local_note(out)));
    case {'open', 'short'}
        sim.fault = nm;
        sim.fault_after_s = 40;
        key = 'compliance';
        if strcmp(nm, 'short'); key = 'short'; end
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        s = out.summary;
        kind = local_str(s, 'stop_kind');
        why = local_str(s, 'stop_reason');
        dur = local_num(s, 'duration_s');
        T = local_table(out.run_dir, 'measurement_data.csv');
        nRead = NaN;
        nRd = NaN;
        if ~isempty(T)
            nRead = sum(T.sample_kind == "read");
            nRd = sum(T.sample_kind == "rampdown");
        end
        pass = strcmp(out.status, 'aborted') && strcmp(kind, 'safety') && contains(why, key) && ...
               dur >= 40 && dur < 45 && nRead == 1 && nRd == 1 && startsWith(out.reason, 'stop criterion') && ...
               contains(out.dataset_dir, '_PBITCC_');
        C = local_check(C, ['scenario ' nm ' stop'], pass, sprintf(['status %s, stop %s after %.1f s ' ...
            '(fault at 40 s): %s; %g read(s), %g ramp-down row(s); dataset %s'], out.status, kind, dur, why, ...
            nRead, nRd, out.dataset_dir));
    case {'di_rev', 'di_ign'}
        sim.cc_gain = -1;
        if strcmp(nm, 'di_ign'); sim.cc_gain = 0; end
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        s = out.summary;
        oc = local_outcomes(out);
        pass = strcmp(out.status, 'aborted') && isequal(oc, {'ok', 'di_fail'}) && ...
               strcmp(local_str(s, 'stop_kind'), 'di_fail') && abs(local_num(s, 'imax_A') - 1e-4) < 1e-12 && ...
               isfinite(local_num(s, 'R_read_final_Ohm')) && startsWith(out.reason, 'stop criterion') && ...
               ~isempty(out.dataset_dir);
        C = local_check(C, ['scenario ' nm], pass, sprintf('status %s, phases %s, imax %.4g A, final read %.4g Ohm: %s', ...
                        out.status, strjoin(oc, ' '), local_num(s, 'imax_A'), local_num(s, 'R_read_final_Ohm'), ...
                        local_str(s, 'stop_reason')));
    case 'budget'
        plan.budget_s = 30;
        out = run_pbit_cc(cfgFcn, 'sim', plan, sim);
        dirs = {out.sim_dir};
        s = out.summary;
        dur = local_num(s, 'duration_s');
        T = local_table(out.run_dir, 'measurement_data.csv');
        nRd = NaN;
        if ~isempty(T); nRd = sum(T.sample_kind == "rampdown"); end
        pass = strcmp(out.status, 'completed') && strcmp(local_str(s, 'stop_kind'), 'budget') && ...
               dur >= 30 && dur < 40 && nRd >= 1 && isfinite(local_num(s, 'R_read_final_Ohm'));
        C = local_check(C, 'scenario budget', pass, sprintf('status %s, stop %s, %.1f s, %g ramp-down rows: %s', ...
                        out.status, local_str(s, 'stop_kind'), dur, nRd, out.reason));
    case 'errors'
        [C, dirs] = local_errors(C, cfgFcn, plan);
    otherwise
        error('pbit_cc_selftest:UnknownScenario', 'Unknown scenario "%s".', nm);
end
end

function [C, dirs] = local_errors(C, cfgFcn, plan)
% Argument errors (raised before any run) and the refused / failed paths.
dirs = {};
id = local_err(@() run_pbit_cc(@() local_nosrc(cfgFcn), 'sim', plan));
C = local_check(C, 'errors no current-source opt-in', strcmp(id, 'run_pbit_cc:NoCurrentSource'), id);
p = plan;
p.i_max_A = 9.6e-3;
id = local_err(@() run_pbit_cc(cfgFcn, 'sim', p));
C = local_check(C, 'errors i_max above the source limit', strcmp(id, 'run_pbit_cc:BigCurrent'), id);
p = plan;
p.vcomp_V = 1.9;
id = local_err(@() run_pbit_cc(cfgFcn, 'sim', p));
C = local_check(C, 'errors vcomp above 0.9 x ceiling', strcmp(id, 'run_pbit_cc:BigVcomp'), id);
p = plan;
p.bogus = 1;
id = local_err(@() run_pbit_cc(cfgFcn, 'sim', p));
C = local_check(C, 'errors unknown plan field', strcmp(id, 'run_pbit_cc:UnknownField'), id);
p = plan;
p.ceiling_V = 5.5;
id = local_err(@() run_pbit_cc(cfgFcn, 'sim', p));
C = local_check(C, 'errors plan ceiling above the device ceiling', ...
                strcmp(id, 'run_pbit_cc:AboveDeviceCeiling'), id);
p = plan;
p.compliance_A = 0.025;
id = local_err(@() run_pbit_cc(cfgFcn, 'sim', p));
C = local_check(C, 'errors compliance above 0.8 x abort', strcmp(id, 'run_pbit_cc:BigCompliance'), id);
p = plan;
p.phases{4}.i_stop_A = 9e-3;
out = run_pbit_cc(cfgFcn, 'sim', p);
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors ladder above i_max -> refused', strcmp(out.status, 'refused') && ...
                isempty(out.run_dir) && contains(out.reason, 'AboveImax'), ...
                sprintf('status %s, reason: %s', out.status, out.reason));
p = plan;
p.phases(2) = [];
out = run_pbit_cc(cfgFcn, 'sim', p);
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors no di_check -> refused', strcmp(out.status, 'refused') && ...
                isempty(out.run_dir) && contains(out.reason, 'NoDiCheck'), ...
                sprintf('status %s, reason: %s', out.status, out.reason));
out = run_pbit_cc(cfgFcn, 'sim', plan, struct('no_such_parameter', 1));
dirs{end + 1} = out.sim_dir;
C = local_check(C, 'errors run error -> failed + STOP dataset', strcmp(out.status, 'failed') && ...
                contains(out.reason, 'UnknownParameter') && ~isempty(out.run_dir) && ...
                ~isempty(out.dataset_dir), sprintf('status %s, run %s, dataset %s, reason: %s', ...
                out.status, out.run_dir, out.dataset_dir, out.reason));
end

function c = local_nosrc(cfgFcn)
% The device configuration without the current-source opt-in.
c = cfgFcn();
c.safety.max_source_current = 0;
end

% ------------------------------------------------------------------------
function oc = local_outcomes(out)
oc = {};
if isstruct(out.phases) && ~isempty(out.phases); oc = {out.phases.outcome}; end
end

function s = local_note(out)
s = '';
if isstruct(out.phases) && ~isempty(out.phases); s = out.phases(end).note; end
end

function v = local_num(s, f)
v = NaN;
if isstruct(s) && isfield(s, f) && isnumeric(s.(f)) && isscalar(s.(f)); v = double(s.(f)); end
end

function v = local_str(s, f)
v = '';
if isstruct(s) && isfield(s, f); v = char(string(s.(f))); end
end

function miss = local_missing(d, names)
miss = {};
for k = 1:numel(names)
    if isempty(d) || ~isfile(fullfile(d, names{k})); miss{end + 1} = names{k}; end %#ok<AGROW>
end
end

function s = local_list(c)
s = 'none';
if ~isempty(c); s = strjoin(c, ', '); end
end

function T = local_table(runDir, name)
% One CSV of a run folder as a table (empty when missing).
T = table();
if isempty(runDir); return; end
f = fullfile(runDir, name);
if ~isfile(f); return; end
T = readtable(f, 'VariableNamingRule', 'preserve', 'TextType', 'string');
end

function id = local_err(f)
try
    f();
    id = '(no error)';
catch ex
    id = ex.identifier;
end
end
