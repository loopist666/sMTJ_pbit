function out = smtj_opencheck(runMode, biases_V)
%SMTJ_OPENCHECK  Open-circuit confirmation on 018S R4C4 at a fixed 1 mA compliance.
%
%   out = SMTJ_OPENCHECK('real') is the check the user asked for on 2026-12-06
%   21:11 after the contact check read about 36 nA at -10 mV ("increase the
%   voltage and test once more to confirm whether it is open"):
%       1. output on at 0 V, 3 readings (zero offset)
%       2. ladder -0.01 -0.02 -0.05 -0.1 -0.2 -0.5 -1.0 V, then
%          +0.05 +0.1 +0.2 +0.5 +1.0 V: direct step from 0 V, 0.2 s settle,
%          5 readings, back to 0 V, 0.3 s, 2 readings
%       3. final contact read at -0.01 V (5 readings), then 0 V and off
%   Compliance 1 mA throughout (the approved contact-check value; at most
%   1 mW in the cell), ceiling 1.05 V (the approved stage_check ceiling).
%   Bias only through SET_VOLTAGE, readings through MEASURE_CURRENT (which
%   keeps the kit abort at 135 mA). The ladder stops at the first compliance
%   hit, a kit abort or 3 bad statuses in a row; the final -0.01 V read is
%   still taken unless the session aborted.
%
%   out = SMTJ_OPENCHECK('sim') rehearses the same sequence on the kit
%   simulator (data in a temporary folder).
%   out = SMTJ_OPENCHECK(runMode, biases_V) uses another ladder (|V| <= 1 V).
%
%   Output out: status, reason, run_dir, steps (struct array: V, I_med_A,
%   I_min_A, I_max_A, R_med_ohm, n, hits), zero_A (all 0 V readings), final
%   (the -0.01 V read), rows (every reading).

if nargin < 1 || isempty(runMode); runMode = 'sim'; end
if nargin < 2 || isempty(biases_V)
    biases_V = [-0.01 -0.02 -0.05 -0.1 -0.2 -0.5 -1.0 0.05 0.1 0.2 0.5 1.0];
end
runMode = validatestring(runMode, {'sim', 'real'});
comp   = 1e-3;     % [A] fixed compliance
ceilV  = 1.05;     % [V] ceiling of this check
nRead  = 5;
nZero  = 2;
assert(all(abs(biases_V) <= 1.0 + 1e-12), 'smtj_opencheck:Bias', 'biases above 1 V are not part of this check');

K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
cd(K);
setup_paths('zhengliang_lin');
cfg = device_018S_R4C4_smtj();
cfg.mode.require_user_confirmation = false;
if strcmp(runMode, 'real')
    cfg.mode.simulate_instrument = false;
    cfg.mode.dry_run             = false;
else                                     % kit simulator, data in a temporary folder
    cfg.mode.simulate_instrument = true;
    cfg.mode.dry_run             = true;
    simDir = tempname;
    cfg.data_root     = simDir;
    cfg.raw_root      = fullfile(simDir, 'raw');
    cfg.metadata_root = fullfile(simDir, 'metadata');
    cfg.log_root      = fullfile(simDir, 'logs');
    fprintf('OPENCHECK simulator, data in %s\n', simDir);
end
cfg.safety.max_abs_voltage = ceilV;      % lowered from the 5 V device ceiling
cfg.read.compliance  = comp;
cfg.dc.compliance    = comp;
cfg.pulse.compliance = comp;

out = struct('status', 'failed', 'reason', '', 'run_dir', '', 'steps', [], 'zero_A', [], ...
             'final', [], 'rows', []);
[run, inst, guard, owns] = begin_measurement(cfg, 'smtj_opencheck', []); %#ok<ASGLU>
out.run_dir = run.dir;
S = struct('run', run, 'inst', inst, 'cfg', cfg, 't0', tic, 'n', 0, 'comp', comp, ...
           'rows', struct('sample_index', {}, 't_s', {}, 'phase', {}, 'V_set_V', {}, 'I_A', {}, ...
                          'R_ohm', {}, 'compliance_A', {}, 'compliance_hit', {}, 'status', {}));
steps = struct('V', {}, 'I_med_A', {}, 'I_min_A', {}, 'I_max_A', {}, 'R_med_ohm', {}, 'n', {}, 'hits', {});
stopWhy = '';
nBad = 0;
fin = struct('V', -0.01, 'I_med_A', NaN, 'R_med_ohm', NaN, 'n', 0);
try
    configure_instruments(inst, cfg, 'read');
    if ~set_voltage(inst, cfg, 0)
        error('smtj_opencheck:ZeroRefused', 'set_voltage 0 V refused: %s', inst.LastError);
    end
    pause(0.3);
    for j = 1:3
        S = local_read(S, 'zero', 0);
    end
    for v = biases_V
        if ~isempty(stopWhy) || inst.Aborted; break; end
        if ~set_voltage(inst, cfg, v)
            stopWhy = sprintf('set_voltage %+.3f V refused: %s', v, inst.LastError);
            break;
        end
        pause(0.2);
        I = NaN(nRead, 1);
        hits = 0;
        for j = 1:nRead
            [S, smp] = local_read(S, 'step', v);
            I(j) = smp.I;
            hits = hits + smp.hit;
            if smp.aborted
                stopWhy = sprintf('kit abort at %+.3f V: %s', v, inst.LastError);
                break;
            end
            if ~smp.ok
                nBad = nBad + 1;
                if nBad >= 3
                    stopWhy = sprintf('3 readings in a row with status %s at %+.3f V', smp.st, v);
                    break;
                end
            else
                nBad = 0;
            end
            if smp.hit
                stopWhy = sprintf('compliance hit at %+.3f V (|I| = %.4g A, compliance %.4g A)', v, abs(smp.I), comp);
                break;
            end
        end
        if ~inst.Aborted
            set_voltage(inst, cfg, 0);
            pause(0.3);
            for j = 1:nZero
                S = local_read(S, 'zero', 0);
            end
        end
        Im = median(I, 'omitnan');
        steps(end + 1) = struct('V', v, 'I_med_A', Im, 'I_min_A', min(I), 'I_max_A', max(I), ...
            'R_med_ohm', v / Im, 'n', nnz(isfinite(I)), 'hits', hits); %#ok<AGROW>
        fprintf('OPENCHECK %+.3f V: I_med %+.4g A (min %+.4g, max %+.4g), R_med %.4g Ohm, hits %d\n', ...
            v, Im, min(I), max(I), v / Im, hits);
    end
    if ~inst.Aborted
        set_voltage(inst, cfg, -0.01);
        pause(0.2);
        I = NaN(5, 1);
        for j = 1:5
            [S, smp] = local_read(S, 'final', -0.01);
            I(j) = smp.I;
            if smp.aborted || smp.hit; break; end
        end
        set_voltage(inst, cfg, 0);
        Im = median(I, 'omitnan');
        fin = struct('V', -0.01, 'I_med_A', Im, 'R_med_ohm', -0.01 / Im, 'n', nnz(isfinite(I)));
        fprintf('OPENCHECK final -0.010 V: I_med %+.4g A, R_med %.4g Ohm\n', Im, -0.01 / Im);
    end
    status = 'completed';
    if ~isempty(stopWhy) || inst.Aborted
        status = 'aborted';
        if isempty(stopWhy); stopWhy = inst.LastError; end
    end
catch err
    status = 'failed';
    stopWhy = sprintf('%s: %s', err.identifier, err.message);
    emergency_shutdown(inst, sprintf('smtj_opencheck error: %s', err.message));
end
z = [S.rows(strcmp({S.rows.phase}, 'zero')).I_A];
res = struct('test', 'smtj_opencheck');
res.summary = struct('n_readings', S.n, 'n_steps', numel(steps), 'stop_reason', stopWhy, ...
    'zero_med_A', median(z, 'omitnan'), 'final_I_A', fin.I_med_A, 'final_R_ohm', fin.R_med_ohm);
finish_measurement(run, cfg, inst, res, status, stopWhy);
out.status = status;
out.reason = stopWhy;
out.steps = steps;
out.zero_A = z;
out.final = fin;
out.rows = S.rows;
fprintf('OPENCHECK status %s %s | %d readings | 0 V readings median %+.3g A (min %+.3g, max %+.3g)\n', ...
    status, stopWhy, S.n, median(z, 'omitnan'), min(z), max(z));
end

% ------------------------------------------------------------------------
function [S, smp] = local_read(S, phase, V)
[iA, info] = measure_current(S.inst, S.cfg, 1);
st = char(string(info.status));
hit = logical(info.compliance_hit);
R = NaN;
if abs(V) >= 0.005 && isfinite(iA) && iA ~= 0; R = V / iA; end
S.n = S.n + 1;
row = struct('sample_index', S.n, 't_s', toc(S.t0), 'phase', phase, 'V_set_V', V, 'I_A', iA, ...
    'R_ohm', R, 'compliance_A', S.comp, 'compliance_hit', double(hit), 'status', st);
append_measurement_row(S.run.data_csv, row);
S.rows(end + 1) = row;
smp = struct('I', iA, 'hit', hit, 'ok', strcmp(st, 'ok') && isfinite(iA), 'st', st, ...
    'aborted', strcmp(st, 'aborted') || S.inst.Aborted);
end
