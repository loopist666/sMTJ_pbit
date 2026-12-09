classdef SmtjSimDevice < handle
%SMTJSIMDEVICE  Two-branch sMTJ stand-in (018S R4C4 like) for RUN_SMTJ_TEST in 'sim' mode.
%
%   sim = SMTJSIMDEVICE(s) builds the device from the struct s (any subset of
%   the parameters below; an unknown field is an error). RUN_SMTJ_TEST puts it
%   into inst.Sim, so the kit's MEASURE_CURRENT reads it through readCurrent.
%   It is a test double for the code paths, NOT a physical model: its numbers
%   only mimic the msee_1029 records of github.com/loopist666/sMTJ_annealing.
%
%   Model:
%       state S in [0, 1]: 1 = quiet branch (after a positive prep),
%                          0 = active branch (after a negative prep)
%       G1(S) = G_active + (G_quiet - G_active) S        [S] at |V| = 1 V
%       c(S)  = c_active + (c_quiet - c_active) S        nonlinearity
%       Idet(V) = G1 V (1 + c (V^2 - 1))
%       a bias V moves S toward S*(V) = 1 / (1 + exp(-(V - prep_V0) / prep_Vs))
%       with the time constant prep_tau0_s exp((prep_Vc - |V|) / prep_Vw)
%       (a -1 V read barely disturbs the state, a 1.5 V prep rewrites it in
%       about a second)
%       noise: standardized OU process (tau_noise_s) plus jumps (jump_hz x
%       activity, size jump_sigma_rel), scaled by sigma(S) (log interpolation
%       between sigma_active_A and sigma_quiet_A) and by |Idet(V)| / |Idet(-1)|
%       slow drift of |I| in the active branch: drift_A_per_s (1 - S)
%       random telegraph noise (off unless rtn_rel ~= 0): a two-state
%       Markov variable Q in {0, 1} with relaxation time rtn_tau_s and
%       stationary P(Q = 1) = 1 / (1 + exp(-(V - rtn_V0) / rtn_Vs)); the
%       deterministic |I| is multiplied by (1 + rtn_rel Q)
%       I_offset_A is added to every reading (also at 0 V, like the SMU
%       offset of about -21 nA seen on 2026-12-06)
%       fault 'open' (1e7 Ohm), 'short' (10 Ohm), 'hard_short' (5 Ohm),
%       'compliance' (0.5 Ohm) replaces the device once the clock reaches
%       fault_after_s; 'noswitch' freezes S (no prep effect); 'stuck' loses
%       every 0 V command once the clock reaches fault_after_s (the output
%       stays at the last nonzero bias); 'soft_bd' multiplies the current
%       by 2.5 (R falls to 40 %) once the time spent at |V| >= 0.9 V reaches
%       fault_after_s
%   Every reading advances the simulated clock by dt_read_s (the real 4200A
%   gives one TI reading about every 80 ms).
%
%   Parameters (defaults): G_quiet_S 0.0512, G_active_S 0.0308, c_quiet 0.10,
%   c_active 0.40, sigma_quiet_A 8e-6, sigma_active_A 2.8e-4, tau_noise_s 0.3,
%   jump_hz 0.3, jump_sigma_rel 2, drift_A_per_s -4e-6, prep_V0 0.25,
%   prep_Vs 0.15, prep_Vc 1.4, prep_Vw 0.05, prep_tau0_s 5, S0 0,
%   dt_read_s 0.08, gap_cap_s 0.5, fault 'none', fault_after_s 0, seed 1,
%   rtn_rel 0, rtn_tau_s 1, rtn_V0 0, rtn_Vs 0.2, I_offset_A 0.
%   The defaults draw the same random numbers as before the telegraph and
%   offset options existed.
%
%   Methods used by the kit: readCurrent, readVoltage, conductance, applyBias,
%   evolve, reset; property W (the state S). Extra: advance(dt, V), now_s(),
%   Idet(V), resistance(V).
%
%   See also RUN_SMTJ_TEST, RUN_SMTJ, SMTJ_SELFTEST.

    properties
        P            % parameters
        Rs           % own RandStream (the global generator is not touched)
        T     = 0    % [s] simulated clock
        S     = 0    % branch state, 1 = quiet, 0 = active
        N     = 0    % standardized noise state
        D     = 0    % [A] drift of |I| (at the -1 V scale)
        Vlast = 0    % [V] last nonzero bias (fault 'stuck')
        Q     = 0    % telegraph state (rtn_rel ~= 0)
        Thv   = 0    % [s] time spent at |V| >= 0.9 V (fault 'soft_bd')
    end
    properties (Dependent)
        W
    end

    methods
        function obj = SmtjSimDevice(s)
            if nargin < 1 || isempty(s); s = struct(); end
            d = SmtjSimDevice.defaults();
            f = fieldnames(s);
            for k = 1:numel(f)
                if ~isfield(d, f{k})
                    error('SmtjSimDevice:UnknownParameter', 'Unknown simulator parameter "%s".', f{k});
                end
                d.(f{k}) = s.(f{k});
            end
            if ~any(strcmp(d.fault, {'none', 'open', 'short', 'hard_short', 'compliance', 'noswitch', 'stuck', ...
                    'soft_bd'}))
                error('SmtjSimDevice:BadFault', ...
                    'fault must be none, open, short, hard_short, compliance, noswitch, stuck or soft_bd.');
            end
            obj.P  = d;
            obj.Rs = RandStream('mt19937ar', 'Seed', d.seed);
            obj.S  = min(max(d.S0, 0), 1);
        end

        function w = get.W(obj)
            w = obj.S;
        end

        function t = now_s(obj)
            t = obj.T;
        end

        function advance(obj, dt, V)
            %ADVANCE  Hold V for dt seconds of simulated time.
            V = obj.effV(V);
            while dt > 1e-12
                h = min(dt, obj.P.gap_cap_s);
                obj.step(h, V);
                dt = dt - h;
            end
        end

        function I = Idet(obj, V)
            %IDET  Noise-free current at V in the present state.
            p  = obj.P;
            g1 = p.G_active_S + (p.G_quiet_S - p.G_active_S) * obj.S;
            c  = p.c_active + (p.c_quiet - p.c_active) * obj.S;
            I  = g1 .* V .* (1 + c .* (V.^2 - 1));
            if strcmp(p.fault, 'soft_bd') && obj.Thv >= p.fault_after_s
                I = 2.5 * I;                 % soft breakdown: R falls to 40 %
            end
        end

        function R = resistance(obj, V)
            if nargin < 2; V = -1; end
            R = obj.faultR();
            if isnan(R)
                R = V / obj.Idet(V);
            end
        end

        function [I, hit] = readCurrent(obj, V, compliance, ~)
            %READCURRENT  One reading at V (the kit's dt argument is ignored).
            if nargin < 3 || isempty(compliance); compliance = Inf; end
            V = obj.effV(V);
            obj.advance(obj.P.dt_read_s, V);
            Rf = obj.faultR();
            if ~isnan(Rf)
                I = V / Rf * (1 + 1e-4 * randn(obj.Rs)) + 1e-9 * randn(obj.Rs);
            else
                I0    = obj.Idet(V);
                ref   = abs(obj.Idet(-1));
                scale = abs(I0) / ref;
                I = sign(V) * (abs(I0) * (1 + obj.P.rtn_rel * obj.Q) + (obj.D + obj.sigmaA() * obj.N) * scale) ...
                    + 1e-9 * randn(obj.Rs);
            end
            I = I + obj.P.I_offset_A;
            hit = abs(I) >= compliance;
            if abs(I) > compliance; I = sign(I) * compliance; end
        end

        function [V, hit, Iact] = readVoltage(obj, I, vcomp, ~)
            %READVOLTAGE  Crude reading under a current source (not used by the kit tests).
            if nargin < 3 || isempty(vcomp); vcomp = Inf; end
            g1 = obj.P.G_active_S + (obj.P.G_quiet_S - obj.P.G_active_S) * obj.S;
            obj.advance(obj.P.dt_read_s, I / g1);
            Iact = I;
            V = I / g1;
            hit = abs(V) >= vcomp;
            if hit
                V = sign(V) * vcomp;
                Iact = V * g1;
            end
        end

        function G = conductance(obj)
            G = 1 / obj.resistance(0.01);
        end

        function hit = applyBias(obj, V, dt, compliance)
            if nargin < 4 || isempty(compliance); compliance = Inf; end
            obj.advance(dt, V);
            hit = abs(obj.Idet(V)) > compliance;
        end

        function evolve(obj, V, dt)
            obj.advance(dt, V);
        end

        function reset(obj, w0)
            if nargin < 2; w0 = 0; end
            obj.S = min(max(w0, 0), 1);
        end
    end

    methods (Access = private)
        function V = effV(obj, V)
            % The bias the device really sees: a lost 0 V command (fault
            % 'stuck') leaves the last nonzero bias on.
            if V ~= 0
                obj.Vlast = V;
            elseif strcmp(obj.P.fault, 'stuck') && obj.T >= obj.P.fault_after_s
                V = obj.Vlast;
            end
        end

        function R = faultR(obj)
            R = NaN;
            if any(strcmp(obj.P.fault, {'none', 'noswitch', 'stuck', 'soft_bd'})) || obj.T < obj.P.fault_after_s
                return;
            end
            switch obj.P.fault
                case 'open';       R = 1e7;
                case 'short';      R = 10;
                case 'hard_short'; R = 5;
                otherwise;         R = 0.5;
            end
        end

        function s = sigmaA(obj)
            p = obj.P;
            s = exp(log(p.sigma_active_A) + (log(p.sigma_quiet_A) - log(p.sigma_active_A)) * obj.S);
        end

        function step(obj, h, V)
            p = obj.P;
            % branch state: relaxes toward S*(V) at a strongly bias-dependent rate
            frozen = strcmp(p.fault, 'noswitch');
            ex = min((p.prep_Vc - abs(V)) / p.prep_Vw, 50);
            k  = 1 / (p.prep_tau0_s * exp(ex));
            if ~frozen && abs(V) > 0.05
                Sstar = 1 / (1 + exp(-(V - p.prep_V0) / p.prep_Vs));
                obj.S = Sstar + (obj.S - Sstar) * exp(-k * h);
            end
            % drift of |I| in the active branch, erased by a rewrite
            obj.D = obj.D * exp(-k * h) + (1 - obj.S) * p.drift_A_per_s * h;
            % standardized OU noise plus jumps (more jumps when active)
            a = exp(-h / p.tau_noise_s);
            obj.N = a * obj.N + sqrt(1 - a^2) * randn(obj.Rs);
            if rand(obj.Rs) < 1 - exp(-p.jump_hz * (1 - obj.S) * h)
                obj.N = obj.N + p.jump_sigma_rel * randn(obj.Rs);
            end
            % random telegraph state (no random draw when it is off)
            if p.rtn_rel ~= 0
                Pinf = 1 / (1 + exp(-(V - p.rtn_V0) / p.rtn_Vs));
                P1 = Pinf + (obj.Q - Pinf) * exp(-h / p.rtn_tau_s);
                obj.Q = double(rand(obj.Rs) < P1);
            end
            if abs(V) >= 0.9
                obj.Thv = obj.Thv + h;
            end
            obj.T = obj.T + h;
        end
    end

    methods (Static)
        function d = defaults()
            d = struct('G_quiet_S', 0.0512, 'G_active_S', 0.0308, 'c_quiet', 0.10, ...
                'c_active', 0.40, 'sigma_quiet_A', 8e-6, 'sigma_active_A', 2.8e-4, ...
                'tau_noise_s', 0.3, 'jump_hz', 0.3, 'jump_sigma_rel', 2, ...
                'drift_A_per_s', -4e-6, 'prep_V0', 0.25, 'prep_Vs', 0.15, ...
                'prep_Vc', 1.4, 'prep_Vw', 0.05, 'prep_tau0_s', 5, 'S0', 0, ...
                'dt_read_s', 0.08, 'gap_cap_s', 0.5, 'fault', 'none', ...
                'fault_after_s', 0, 'seed', 1, 'rtn_rel', 0, 'rtn_tau_s', 1, ...
                'rtn_V0', 0, 'rtn_Vs', 0.2, 'I_offset_A', 0);
        end
    end
end
