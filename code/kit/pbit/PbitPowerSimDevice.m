classdef PbitPowerSimDevice < handle
%PBITPOWERSIMDEVICE  Power-driven HRS / LRS switch with HRS drift, for RUN_PBIT_PTRACK_TEST in 'sim' mode.
%
%   sim = PBITPOWERSIMDEVICE(s) builds the device from the struct s (any
%   subset of the parameters below; an unknown field is an error).
%   RUN_PBIT_PTRACK_TEST puts it into inst.Sim, so the kit's MEASURE_CURRENT
%   reads it through readCurrent. PBITSIMDEVICE is not changed.
%
%   Model (State 1 = HRS, 0 = LRS; g(V, b) = (max(|V|, V_floor_V) / V_ref_V)^-b):
%       R_HRS(V) = (R_H0_Ohm + D) g(V, beta); D grows by drift_ohm_per_s
%                  while |V| >= drift_V_min (the HRS drift under bias)
%       R_LRS(V) = R_L_Ohm g(V, beta_L)
%       P_H = V^2 / R_HRS(V), P_L = V^2 / R_LRS(V)
%       HRS -> LRS rate min(r_set0_hz exp((P_H - P_set_W) / P_set_w_W), set_cap_hz)
%       LRS -> HRS rate min(r_reset0_hz exp((P_L - P_reset_W) / P_reset_w_W),
%                       reset_cap_hz); 0 with latch true (the LRS stays)
%       from overshoot_after_s on R = overshoot_R_Ohm (a jump to kOhm)
%       fault 'open' (1e9 Ohm), 'short' (short_R_Ohm) or 'compliance' (1 Ohm)
%       replaces the device once the clock reaches fault_after_s
%   beta 0.46 gives R(-0.1 V) / R(0.67 V) = 2.4 (052s R2C2: 394 / 163 Ohm).
%   Every reading advances the simulated clock by dt_read_s and carries
%   noise_rel relative noise plus 0.1 pA; a current above the compliance is
%   clamped (a hit). The switching is simulated exactly (Gillespie) in steps
%   of at most gap_cap_s.
%
%   Parameters (defaults): R_H0_Ohm 150, V_ref_V 0.70, beta 0.46, V_floor_V
%   0.02, drift_ohm_per_s 0.2, drift_V_min 0.3, R_L_Ohm 85, beta_L 0.2,
%   P_set_W 5.3e-3, P_set_w_W 0.15e-3, r_set0_hz 0.2, set_cap_hz 20,
%   P_reset_W 4.6e-3, P_reset_w_W 0.5e-3, r_reset0_hz 1, reset_cap_hz 4,
%   latch false, overshoot_after_s Inf, overshoot_R_Ohm 3000, fault 'none',
%   fault_after_s 0, short_R_Ohm 15, noise_rel 0.003, dt_read_s 0.078,
%   gap_cap_s 0.05, seed 1, state0 1.
%
%   Methods used by the kit: readCurrent, readVoltage, conductance, applyBias,
%   evolve, reset; property W (the state). Extra: advance(dt, V), now_s(),
%   resistance(V), R_hrs(V), R_lrs(V), rates(V).
%
%   See also RUN_PBIT_PTRACK_TEST, PBIT_PTRACK_SELFTEST, PBITSIMDEVICE.

    properties
        P            % parameters
        Rs           % own RandStream (the global generator is not touched)
        T      = 0   % [s] simulated clock
        State  = 1   % 1 = HRS, 0 = LRS
        D      = 0   % [Ohm] HRS drift so far (at V_ref_V)
        Vlast  = 0   % [V] last bias
        NSet   = 0   % HRS -> LRS events so far
        NReset = 0   % LRS -> HRS events so far
    end
    properties (Dependent)
        W
    end

    methods
        function obj = PbitPowerSimDevice(s)
            if nargin < 1 || isempty(s); s = struct(); end
            d = PbitPowerSimDevice.defaults();
            f = fieldnames(s);
            for k = 1:numel(f)
                if ~isfield(d, f{k})
                    error('PbitPowerSimDevice:UnknownParameter', 'Unknown simulator parameter "%s".', f{k});
                end
                d.(f{k}) = s.(f{k});
            end
            if ~any(strcmp(d.fault, {'none', 'open', 'short', 'compliance'}))
                error('PbitPowerSimDevice:BadFault', 'fault must be none, open, short or compliance.');
            end
            pos = [d.R_H0_Ohm, d.R_L_Ohm, d.V_ref_V, d.V_floor_V, d.P_set_w_W, d.P_reset_w_W, ...
                   d.dt_read_s, d.gap_cap_s, d.short_R_Ohm, d.overshoot_R_Ohm];
            if ~(all(pos > 0) && d.drift_ohm_per_s >= 0 && d.r_set0_hz >= 0 && d.r_reset0_hz >= 0)
                error('PbitPowerSimDevice:BadParameter', ...
                      'Resistances, widths and times must be > 0; drift and rates >= 0.');
            end
            obj.P     = d;
            obj.Rs    = RandStream('mt19937ar', 'Seed', d.seed);
            obj.State = double(d.state0 >= 0.5);
        end

        function w = get.W(obj)
            w = obj.State;
        end

        function t = now_s(obj)
            t = obj.T;
        end

        function advance(obj, dt, V)
            %ADVANCE  Hold V for dt seconds of simulated time.
            obj.Vlast = V;
            while dt > 1e-15
                h = min(dt, obj.P.gap_cap_s);
                obj.step(h, V);
                dt = dt - h;
            end
        end

        function R = R_hrs(obj, V)
            %R_HRS  HRS resistance at the bias V (with the drift so far).
            R = (obj.P.R_H0_Ohm + obj.D) * obj.gain(V, obj.P.beta);
        end

        function R = R_lrs(obj, V)
            %R_LRS  LRS resistance at the bias V.
            R = obj.P.R_L_Ohm * obj.gain(V, obj.P.beta_L);
        end

        function R = resistance(obj, V)
            %RESISTANCE  Present resistance at the bias V (default: the last bias).
            if nargin < 2; V = obj.Vlast; end
            p = obj.P;
            if ~strcmp(p.fault, 'none') && obj.T >= p.fault_after_s
                switch p.fault
                    case 'open';  R = 1e9;
                    case 'short'; R = p.short_R_Ohm;
                    otherwise;    R = 1;
                end
            elseif obj.T >= p.overshoot_after_s
                R = p.overshoot_R_Ohm;
            elseif obj.State == 1
                R = obj.R_hrs(V);
            else
                R = obj.R_lrs(V);
            end
        end

        function [rSet, rReset] = rates(obj, V)
            %RATES  HRS -> LRS and LRS -> HRS rates [Hz] at the bias V.
            p = obj.P;
            PH = V^2 / obj.R_hrs(V);
            PL = V^2 / obj.R_lrs(V);
            rSet = min(p.r_set0_hz * exp(min((PH - p.P_set_W) / p.P_set_w_W, 50)), p.set_cap_hz);
            rReset = min(p.r_reset0_hz * exp(min((PL - p.P_reset_W) / p.P_reset_w_W, 50)), p.reset_cap_hz);
            if p.latch; rReset = 0; end
        end

        function [I, hit] = readCurrent(obj, V, compliance, ~)
            %READCURRENT  One reading at V (the kit's dt argument is ignored).
            if nargin < 3 || isempty(compliance); compliance = Inf; end
            obj.advance(obj.P.dt_read_s, V);
            I = V / obj.resistance(V) * (1 + obj.P.noise_rel * randn(obj.Rs)) + 1e-13 * randn(obj.Rs);
            hit = abs(I) > compliance;
            if hit; I = sign(I) * compliance; end
        end

        function [V, hit, Iact] = readVoltage(obj, I, vcomp, ~)
            %READVOLTAGE  One reading under a current source I (interface only;
            %   V = I R at the last bias, clamped at vcomp).
            if nargin < 3 || isempty(vcomp); vcomp = Inf; end
            R = obj.resistance(obj.Vlast);
            V = I * R * (1 + obj.P.noise_rel * randn(obj.Rs)) + 1e-5 * randn(obj.Rs);
            hit = abs(V) >= vcomp;
            if hit; V = sign(V) * vcomp; end
            Iact = V / R;
            obj.advance(obj.P.dt_read_s, V);
        end

        function G = conductance(obj)
            G = 1 / obj.resistance(obj.Vlast);
        end

        function hit = applyBias(obj, V, dt, compliance)
            if nargin < 4 || isempty(compliance); compliance = Inf; end
            obj.advance(dt, V);
            hit = abs(V / obj.resistance(V)) > compliance;
        end

        function evolve(obj, V, dt)
            obj.advance(dt, V);
        end

        function reset(obj, w0)
            if nargin < 2; w0 = 1; end
            obj.State = double(w0 >= 0.5);
        end
    end

    methods (Access = private)
        function step(obj, h, V)
            [rSet, rReset] = obj.rates(V);
            t = 0;
            while true
                if obj.State == 1; r = rSet; else; r = rReset; end
                if ~(r > 0); break; end
                tau = -log(rand(obj.Rs)) / r;
                if t + tau > h; break; end
                t = t + tau;
                if obj.State == 1
                    obj.NSet = obj.NSet + 1;
                else
                    obj.NReset = obj.NReset + 1;
                end
                obj.State = 1 - obj.State;
            end
            if abs(V) >= obj.P.drift_V_min
                obj.D = obj.D + obj.P.drift_ohm_per_s * h;
            end
            obj.T = obj.T + h;
        end

        function y = gain(obj, V, b)
            y = (max(abs(V), obj.P.V_floor_V) / obj.P.V_ref_V) ^ (-b);
        end
    end

    methods (Static)
        function d = defaults()
            d = struct('R_H0_Ohm', 150, 'V_ref_V', 0.70, 'beta', 0.46, 'V_floor_V', 0.02, ...
                'drift_ohm_per_s', 0.2, 'drift_V_min', 0.3, 'R_L_Ohm', 85, 'beta_L', 0.2, ...
                'P_set_W', 5.3e-3, 'P_set_w_W', 0.15e-3, 'r_set0_hz', 0.2, 'set_cap_hz', 20, ...
                'P_reset_W', 4.6e-3, 'P_reset_w_W', 0.5e-3, 'r_reset0_hz', 1, 'reset_cap_hz', 4, ...
                'latch', false, 'overshoot_after_s', Inf, 'overshoot_R_Ohm', 3000, 'fault', 'none', ...
                'fault_after_s', 0, 'short_R_Ohm', 15, 'noise_rel', 0.003, 'dt_read_s', 0.078, ...
                'gap_cap_s', 0.05, 'seed', 1, 'state0', 1);
        end
    end
end
