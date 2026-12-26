classdef VanSimDevice < handle
%VANSIMDEVICE  BTO-NiFe VAN stand-in for RUN_VAN_MULTISTATE_TEST ('sim' only).
%
%   sim = VANSIMDEVICE(opts) models the four resistance regimes observed on
%   018S R4C4 and mapped to the BTO-NiFe vertically aligned nanocomposite
%   (SI HAADF 340 kx combine.tif):
%       - 'trapped_hrs'       deep trapped HRS (~5e9 Ohm) until |V| >= wake_V
%       - 'active_multistate' 3-state continuous-time Markov switching across
%                             discrete resistance levels R_levels (e.g.,
%                             [210, 295, 410] Ohm) with bias-modulated P_k(V)
%       - optional mid-run re-trap into trapped_hrs after retrap_after_s
%         of active switching to exercise automatic < 2 V recovery.
%       - optional high-current excursion when |V| >= high_i_trigger_V
%         (drops to high_i_ohm, relaxing spontaneously after high_i_relax_s
%         or upon 0 V cooldown when high_i_relax_s = Inf).
%       - optional force_short_ohm to verify < 8 Ohm hard-short safety abort.
%
%   Compatible with InstrumentSession.Sim (readCurrent, advance, conductance,
%   now_s, applyBias, evolve, reset). Used only when simulate_instrument=true.

    properties
        P
        Rs
        T             = 0
        Regime        = 'trapped_hrs'
        StateIdx      = 2
        ActiveTime    = 0
        RetrapDone    = false
        HighIActive   = false
        HighITime     = 0
        HighIRecovered = false
        N             = 0
    end

    methods
        function obj = VanSimDevice(opts)
            if nargin < 1 || isempty(opts); opts = struct(); end
            d = VanSimDevice.defaults();
            f = fieldnames(opts);
            for k = 1:numel(f)
                assert(isfield(d, f{k}), 'VanSimDevice:UnknownParam', ...
                    'Unknown simulator parameter "%s".', f{k});
                d.(f{k}) = opts.(f{k});
            end
            obj.P      = d;
            obj.Rs     = RandStream('mt19937ar', 'Seed', d.seed);
            obj.Regime = char(d.initial_regime);
            obj.StateIdx = max(1, min(numel(d.R_levels), round(d.initial_state)));
        end

        function t = now_s(obj)
            t = obj.T;
        end

        function advance(obj, dt, V)
            while dt > 1e-12
                h = min(dt, 0.25);
                obj.step(h, V);
                dt = dt - h;
            end
        end

        function [I, hit] = readCurrent(obj, V, compliance, ~)
            if nargin < 3 || isempty(compliance); compliance = Inf; end
            obj.advance(obj.P.dt_read_s, V);
            R = obj.currentR(V);
            noiseRel = obj.P.noise_rel;
            if strcmp(obj.Regime, 'trapped_hrs') && ~isfinite(obj.P.force_short_ohm)
                I = V / R + 2e-12 * randn(obj.Rs);
            else
                I = (V / R) * (1 + noiseRel * obj.N + 0.002 * randn(obj.Rs));
            end
            hit = abs(I) >= compliance;
            if abs(I) > compliance
                I = sign(I) * compliance;
            end
        end

        function [V, hit, Iact] = readVoltage(obj, I, vcomp, ~)
            if nargin < 3 || isempty(vcomp); vcomp = Inf; end
            R = obj.currentR(0.05);
            obj.advance(obj.P.dt_read_s, I * R);
            V = I * R;
            Iact = I;
            hit = abs(V) >= vcomp;
            if hit
                V = sign(V) * vcomp;
                Iact = V / R;
            end
        end

        function G = conductance(obj)
            G = 1 / obj.currentR(-0.10);
        end

        function hit = applyBias(obj, V, dt, compliance)
            if nargin < 4 || isempty(compliance); compliance = Inf; end
            obj.advance(dt, V);
            hit = abs(V / obj.currentR(V)) >= compliance;
        end

        function evolve(obj, V, dt)
            obj.advance(dt, V);
        end

        function reset(obj, ~)
            obj.Regime         = char(obj.P.initial_regime);
            obj.StateIdx       = max(1, min(numel(obj.P.R_levels), round(obj.P.initial_state)));
            obj.ActiveTime     = 0;
            obj.RetrapDone     = false;
            obj.HighIActive    = false;
            obj.HighITime      = 0;
            obj.HighIRecovered = false;
        end
    end

    methods (Access = private)
        function R = currentR(obj, V)
            if isfinite(obj.P.force_short_ohm)
                R = obj.P.force_short_ohm;
            elseif obj.HighIActive
                R = obj.P.high_i_ohm;
            elseif strcmp(obj.Regime, 'trapped_hrs')
                R = obj.P.R_hrs_ohm;
            else
                R0 = obj.P.R_levels(obj.StateIdx);
                % Gentle tunneling/thermal nonlinearity
                R = R0 / (1 + 0.05 * min(abs(V), 2)^2);
            end
        end

        function step(obj, h, V)
            p = obj.P;
            a = exp(-h / 0.25);
            obj.N = a * obj.N + sqrt(1 - a^2) * randn(obj.Rs);

            if isfinite(p.force_short_ohm)
                obj.T = obj.T + h;
                return;
            end

            if abs(V) < 0.05
                obj.HighIRecovered = false;
                if obj.HighIActive
                    obj.HighITime = obj.HighITime + h;
                    if obj.HighITime >= 0.4
                        obj.HighIActive = false;
                        obj.HighITime   = 0;
                    end
                end
            end

            if strcmp(obj.Regime, 'trapped_hrs')
                if (p.wake_polarity >= 0 && V >= p.wake_V) || ...
                   (p.wake_polarity < 0 && V <= -p.wake_V)
                    obj.Regime = 'active_multistate';
                    obj.StateIdx = min(2, numel(p.R_levels));
                end
            else
                obj.ActiveTime = obj.ActiveTime + h;
                if isfinite(p.high_i_trigger_V) && abs(V) >= p.high_i_trigger_V && ...
                        ~obj.HighIActive && ~obj.HighIRecovered
                    obj.HighIActive = true;
                    obj.HighITime   = 0;
                end

                if obj.HighIActive && abs(V) >= 0.05
                    obj.HighITime = obj.HighITime + h;
                    if isfinite(p.high_i_relax_s) && obj.HighITime >= p.high_i_relax_s
                        obj.HighIActive    = false;
                        obj.HighITime      = 0;
                        obj.HighIRecovered = true;
                    end
                end

                if isfinite(p.retrap_after_s) && ~obj.RetrapDone && ...
                        obj.ActiveTime >= p.retrap_after_s && abs(V) >= 0.15
                    obj.Regime = 'trapped_hrs';
                    obj.RetrapDone = true;
                    obj.HighIActive = false;
                    obj.T = obj.T + h;
                    return;
                end

                % Bias-modulated 3-state Markov transitions (strongest around V_center)
                K = numel(p.R_levels);
                if K >= 2 && ~obj.HighIActive
                    dist = abs(V - p.V_center);
                    act = exp(-0.5 * (dist / max(p.V_width, 0.05))^2);
                    if abs(V) < 0.15; act = 0.02; end
                    rateBase = p.rate_hz * act;
                    % Bias tilt pushes occupancy toward higher R at more negative V-V_center
                    tilt = max(-2.5, min(2.5, (p.V_center - V) / max(p.V_tilt, 0.02)));
                    cur = obj.StateIdx;
                    pUp = 0;
                    pDn = 0;
                    if cur < K
                        pUp = 1 - exp(-rateBase * exp(0.5 * tilt) * h);
                    end
                    if cur > 1
                        pDn = 1 - exp(-rateBase * exp(-0.5 * tilt) * h);
                    end
                    u = rand(obj.Rs);
                    if u < pUp
                        obj.StateIdx = cur + 1;
                    elseif u < pUp + pDn
                        obj.StateIdx = cur - 1;
                    end
                end
            end
            obj.T = obj.T + h;
        end
    end

    methods (Static)
        function d = defaults()
            d = struct( ...
                'initial_regime',  'trapped_hrs', ...
                'initial_state',   2, ...
                'R_hrs_ohm',       5e9, ...
                'R_levels',        [210, 295, 410], ...
                'wake_V',          1.20, ...
                'wake_polarity',   1, ...
                'V_center',        -0.40, ...
                'V_width',         0.22, ...
                'V_tilt',          0.08, ...
                'rate_hz',         1.4, ...
                'noise_rel',       0.015, ...
                'dt_read_s',       0.08, ...
                'retrap_after_s',  Inf, ...
                'high_i_trigger_V', Inf, ...
                'high_i_ohm',      15, ...
                'high_i_relax_s',  Inf, ...
                'force_short_ohm', NaN, ...
                'seed',            20261225);
        end
    end
end
