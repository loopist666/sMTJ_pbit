classdef PbitSimDevice < handle
%PBITSIMDEVICE  Two-state telegraph (p-bit MTJ) stand-in for RUN_PBIT_TEST in 'sim' mode.
%
%   sim = PBITSIMDEVICE(s) builds the device from the struct s (any subset of
%   the parameters below; an unknown field is an error). RUN_PBIT_TEST puts it
%   into inst.Sim, so the kit's MEASURE_CURRENT reads it through readCurrent.
%
%   Model:
%       state 0 = low resistance Rb, state 1 = high resistance Rb * ratio
%       x = (V - V50) / (2 W);  g = 1 / (1 + exp(-(V - (V50 - freeze_dV)) / freeze_w))
%       r_LH = min(r0 e^x, cap) g,  r_HL = min(r0 e^-x, cap) g
%       -> P_high = 1 / (1 + exp(-(V - V50) / W)) while neither rate is capped;
%          far below V50 the telegraph freezes (g -> 0)
%       slow dynamics per step h: V50 random walk (walk_V_per_rts sqrt(h))
%       plus a steady drift (V50_drift_V_per_s h);
%       above V50 + jump_dV a jump with rate jump_hz multiplies Rb by
%       jump_R_factor and shifts V50 by jump_V50_shift; below -set_V, Rb relaxes
%       toward R_min_Ohm at set_rate (|V| - set_V) per s and the high state
%       falls to the low one at the rate set_state_hz (0 = never); above
%       drift_V, Rb grows by exp(drift_rate (V - drift_V) h)
%       polarity -1 mirrors these dynamics (they see -V): a bipolar cell that
%       goes to high R at negative bias (RESET) and to low R at positive bias
%       (SET), as 018S R4C5; the readings still use the applied V
%       fault 'open' (1e9 Ohm), 'short' (15 Ohm) or 'compliance' (1 Ohm) replaces
%       the device once the simulated clock reaches fault_after_s
%   Every reading advances the simulated clock by dt_read_s (the real 4200A
%   gives one TI reading about every 78 ms). The clock is now_s(); the
%   telegraph is simulated exactly (Gillespie) in steps of at most gap_cap_s.
%
%   Current source (RUN_PBIT_CC_TEST, kit SET_CURRENT): readVoltage(I, vcomp)
%   drives the telegraph at the bias drive_V(I) = cc_gain I cc_ref_Ohm
%   (cc_ref_Ohm 0 = R_low_Ohm; a drift of Rb does not change the drive), the
%   device carries cc_gain I (cc_gain -1: reversed source, 0: the DI command
%   is ignored) and V = cc_gain I R (noise_rel, plus 10 uV), clamped at vcomp
%   (a hit; the current then falls to vcomp / R).
%
%   Parameters (defaults): R_low_Ohm 50, ratio 1.6, V50_V 0.655, W_V 0.003,
%   r0_hz 1, rate_cap_hz 50, freeze_dV 0.03, freeze_w_V 0.004, walk_V_per_rts
%   2e-4, V50_drift_V_per_s 0, jump_dV 0.012, jump_hz 0.02, jump_R_factor 3,
%   jump_V50_shift 0.03, set_V 0.45, set_rate 0.05, set_state_hz 0, R_min_Ohm
%   20, drift_V 0.55, drift_rate 5e-4, noise_rel 0.003, dt_read_s 0.078,
%   gap_cap_s 1, fault 'none', fault_after_s 0, seed 1, state0 0, cc_ref_Ohm 0,
%   cc_gain 1, polarity 1 (1 or -1).
%
%   Methods used by the kit: readCurrent, readVoltage, conductance, applyBias,
%   evolve, reset; property W (the state). Extra: advance(dt, V),
%   advance_current(dt, I), drive_V(I), now_s(), resistance().
%
%   See also RUN_PBIT_TEST, RUN_PBIT_CC_TEST, PBIT_SELFTEST, PBIT_CC_SELFTEST.

    properties
        P            % parameters
        Rs           % own RandStream (the global generator is not touched)
        T     = 0    % [s] simulated clock
        State = 0    % 0 = low R, 1 = high R
        V50   = NaN  % [V] present V50
        Rb    = NaN  % [Ohm] present low-state resistance
        Jumps = 0    % number of jumps so far
    end
    properties (Dependent)
        W
    end

    methods
        function obj = PbitSimDevice(s)
            if nargin < 1 || isempty(s); s = struct(); end
            d = PbitSimDevice.defaults();
            f = fieldnames(s);
            for k = 1:numel(f)
                if ~isfield(d, f{k})
                    error('PbitSimDevice:UnknownParameter', 'Unknown simulator parameter "%s".', f{k});
                end
                d.(f{k}) = s.(f{k});
            end
            if ~any(strcmp(d.fault, {'none', 'open', 'short', 'compliance'}))
                error('PbitSimDevice:BadFault', 'fault must be none, open, short or compliance.');
            end
            if ~(isequal(d.polarity, 1) || isequal(d.polarity, -1))
                error('PbitSimDevice:BadPolarity', 'polarity must be 1 or -1.');
            end
            obj.P     = d;
            obj.Rs    = RandStream('mt19937ar', 'Seed', d.seed);
            obj.State = double(d.state0 >= 0.5);
            obj.V50   = d.V50_V;
            obj.Rb    = d.R_low_Ohm;
        end

        function w = get.W(obj)
            w = obj.State;
        end

        function t = now_s(obj)
            t = obj.T;
        end

        function advance(obj, dt, V)
            %ADVANCE  Hold V for dt seconds of simulated time.
            while dt > 1e-15
                h = min(dt, obj.P.gap_cap_s);
                obj.step(h, V);
                dt = dt - h;
            end
        end

        function R = resistance(obj)
            if ~strcmp(obj.P.fault, 'none') && obj.T >= obj.P.fault_after_s
                switch obj.P.fault
                    case 'open';       R = 1e9;
                    case 'short';      R = 15;
                    otherwise;         R = 1;
                end
            else
                R = obj.Rb * (1 + (obj.P.ratio - 1) * obj.State);
            end
        end

        function [I, hit] = readCurrent(obj, V, compliance, ~)
            %READCURRENT  One reading at V (the kit's dt argument is ignored).
            if nargin < 3 || isempty(compliance); compliance = Inf; end
            obj.advance(obj.P.dt_read_s, V);
            I = V / obj.resistance() * (1 + obj.P.noise_rel * randn(obj.Rs)) + 1e-13 * randn(obj.Rs);
            hit = abs(I) > compliance;
            if hit; I = sign(I) * compliance; end
        end

        function [V, hit, Iact] = readVoltage(obj, I, vcomp, ~)
            %READVOLTAGE  One reading under a current source I (the kit's dt is ignored).
            %   The device carries cc_gain * I (gain -1: reversed source, 0: the
            %   command is ignored); V follows it and is clamped at vcomp.
            if nargin < 3 || isempty(vcomp); vcomp = Inf; end
            obj.advance(obj.P.dt_read_s, obj.drive_V(I));
            R = obj.resistance();
            Iact = obj.P.cc_gain * I;
            V = Iact * R * (1 + obj.P.noise_rel * randn(obj.Rs)) + 1e-5 * randn(obj.Rs);
            hit = abs(V) >= vcomp;
            if hit
                V = sign(V) * vcomp;
                Iact = V / R;
            end
        end

        function advance_current(obj, dt, I)
            %ADVANCE_CURRENT  Hold the current I for dt seconds of simulated time.
            obj.advance(dt, obj.drive_V(I));
        end

        function Vd = drive_V(obj, I)
            %DRIVE_V  Bias that drives the telegraph under the current I:
            %   cc_gain * I * cc_ref_Ohm (cc_ref_Ohm 0 = R_low_Ohm), so the drive
            %   does not follow a drift of Rb.
            ref = obj.P.cc_ref_Ohm;
            if ~(ref > 0); ref = obj.P.R_low_Ohm; end
            Vd = obj.P.cc_gain * I * ref;
        end

        function G = conductance(obj)
            G = 1 / obj.resistance();
        end

        function hit = applyBias(obj, V, dt, compliance)
            if nargin < 4 || isempty(compliance); compliance = Inf; end
            obj.advance(dt, V);
            hit = abs(V / obj.resistance()) > compliance;
        end

        function evolve(obj, V, dt)
            obj.advance(dt, V);
        end

        function reset(obj, w0)
            if nargin < 2; w0 = 0; end
            obj.State = double(w0 >= 0.5);
        end
    end

    methods (Access = private)
        function step(obj, h, V)
            p = obj.P;
            V = p.polarity * V;    % -1: the dynamics see the mirrored bias
            [rLH, rHL] = obj.rates(V);
            t = 0;
            while true
                if obj.State == 0; r = rLH; else; r = rHL; end
                if ~(r > 0); break; end
                tau = -log(rand(obj.Rs)) / r;
                if t + tau > h; break; end
                t = t + tau;
                obj.State = 1 - obj.State;
            end
            obj.V50 = obj.V50 + p.walk_V_per_rts * sqrt(h) * randn(obj.Rs) + p.V50_drift_V_per_s * h;
            if V > obj.V50 + p.jump_dV && rand(obj.Rs) < 1 - exp(-p.jump_hz * h)
                obj.Rb    = obj.Rb * p.jump_R_factor;
                obj.V50   = obj.V50 + p.jump_V50_shift;
                obj.Jumps = obj.Jumps + 1;
            end
            if V < -p.set_V
                obj.Rb = p.R_min_Ohm + (obj.Rb - p.R_min_Ohm) * exp(-p.set_rate * (abs(V) - p.set_V) * h);
                if obj.State == 1 && p.set_state_hz > 0 && rand(obj.Rs) < 1 - exp(-p.set_state_hz * h)
                    obj.State = 0;
                end
            end
            if V > p.drift_V
                obj.Rb = obj.Rb * exp(p.drift_rate * (V - p.drift_V) * h);
            end
            obj.T = obj.T + h;
        end

        function [rLH, rHL] = rates(obj, V)
            p = obj.P;
            x = (V - obj.V50) / (2 * p.W_V);
            g = 1 / (1 + exp(-(V - (obj.V50 - p.freeze_dV)) / p.freeze_w_V));
            rLH = min(p.r0_hz * exp(x),  p.rate_cap_hz) * g;
            rHL = min(p.r0_hz * exp(-x), p.rate_cap_hz) * g;
        end
    end

    methods (Static)
        function d = defaults()
            d = struct('R_low_Ohm', 50, 'ratio', 1.6, 'V50_V', 0.655, 'W_V', 0.003, ...
                'r0_hz', 1, 'rate_cap_hz', 50, 'freeze_dV', 0.03, 'freeze_w_V', 0.004, ...
                'walk_V_per_rts', 2e-4, 'V50_drift_V_per_s', 0, 'jump_dV', 0.012, 'jump_hz', 0.02, ...
                'jump_R_factor', 3, 'jump_V50_shift', 0.03, 'set_V', 0.45, ...
                'set_rate', 0.05, 'set_state_hz', 0, 'R_min_Ohm', 20, 'drift_V', 0.55, ...
                'drift_rate', 5e-4, 'noise_rel', 0.003, 'dt_read_s', 0.078, 'gap_cap_s', 1, ...
                'fault', 'none', 'fault_after_s', 0, 'seed', 1, 'state0', 0, 'cc_ref_Ohm', 0, ...
                'cc_gain', 1, 'polarity', 1);
        end
    end
end
