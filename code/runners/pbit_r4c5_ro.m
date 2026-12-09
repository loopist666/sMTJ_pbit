% pbit_r4c5_ro.m -- 2026-12-08 read-only state check of 018S R4C5 after the
% survey_hi abort (19:36: the +1.6 V hold was clamped at 105 mA for ~4 s and
% the state is unknown). Runs the kit's test_read_only: a contact check at
% -10 mV, then 10 reads at -10 mV. No write, no bias above 10 mV.
% Compliance 105 mA (the user's value for bias, read and contact). The contact
% check stops on |I| > 1.25 mA (R < 8 Ohm, short) or |I| < 10 nA (open).
%
% Variables read from the caller workspace (set them before run()):
%   roMode  'sim' (default): the kit's virtual session (RramSimulator), data
%           in a temporary folder, no lock, no hardware
%           'real': the 4200A; only after the user's approval in chat
%   simOhm  resistance of the virtual device in 'sim' (default 26 Ohm)
K = 'C:\Agent_assist_project\4200_agent_assisted_testing';
cd(K);
setup_paths('zhengliang_lin');
addpath(fullfile(K, 'tests'));
if ~exist('roMode', 'var'); roMode = 'sim'; end
if ~exist('simOhm', 'var'); simOhm = 26; end
lockFile = fullfile(K, 'data', 'instrument_lock.json');

cfg = device_018S_R4C5_pbit();
cfg.safety.max_abs_voltage = 0.30;            % only -10 mV is used here
cfg.dc.compliance    = 0.105;
cfg.read.compliance  = 0.105;
cfg.pulse.compliance = 0.105;                 % no pulses in this check
cfg.mode.require_user_confirmation = false;   % -batch cannot answer prompts
cfg.mode.dry_run = false;                     % reading needs the output on

switch roMode
    case 'real'
        assert(exist(lockFile, 'file') ~= 2, 'pbit_r4c5_ro:Locked', ...
            'instrument lock present: %s', lockFile);
        assert(isequal(cfg.safety.compliance_confirmed, true) && ...
            isequal(cfg.safety.limits_confirmed, true), ...
            'pbit_r4c5_ro:GatesClosed', 'the device gates are closed');
        cfg.mode.simulate_instrument = false;
    case 'sim'
        simDir = tempname;
        cfg.mode.simulate_instrument = true;
        cfg.data_root     = simDir;
        cfg.raw_root      = fullfile(simDir, 'raw');
        cfg.metadata_root = fullfile(simDir, 'metadata');
        cfg.log_root      = fullfile(simDir, 'logs');
        cfg.sim.G_hrs      = 1 / simOhm;      % one state only: no switching
        cfg.sim.G_lrs      = 1 / simOhm;
        cfg.sim.v_set      = 50;
        cfg.sim.v_reset    = -50;
        cfg.sim.sigma_read = 0.002;
        fprintf('RO sim data in %s (virtual R %.4g Ohm)\n', simDir, simOhm);
    otherwise
        error('pbit_r4c5_ro:Mode', 'roMode must be ''sim'' or ''real''');
end

assert(abs(cfg.read.voltage) <= 0.0101 && abs(cfg.safety.contact_check.voltage) <= 0.0101 ...
    && cfg.read.compliance <= 0.105 + 1e-12 && cfg.dc.compliance <= 0.105 + 1e-12, ...
    'pbit_r4c5_ro:Envelope', 'read-only envelope is not -0.01 V / 105 mA');
fprintf(['RO mode %s | device %s | contact %+.3f V (short above %.3g A, open below %.3g A) | ' ...
    'read %+.3f V | compliance %.3g A | abort %.3g A\n'], roMode, cfg.device.device_id, ...
    cfg.safety.contact_check.voltage, cfg.safety.contact_check.max_current, ...
    cfg.safety.contact_check.min_current, cfg.read.voltage, cfg.read.compliance, ...
    cfg.safety.max_abs_current);

ok = test_read_only(cfg);
fprintf('RO_OK=%d\n', ok);
fprintf('lock file present after test: %d\n', exist(lockFile, 'file') == 2);
