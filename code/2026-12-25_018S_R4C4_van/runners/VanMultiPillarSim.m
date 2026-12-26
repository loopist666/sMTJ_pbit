classdef VanMultiPillarSim < handle
%VANMULTIPILLARSIM  Parallel multi-nanopillar BTO-NiFe VAN simulator ('sim' only).
%
%   sim = VANMULTIPILLARSIM(opts) models parallel Ni-Fe nanopillars embedded
%   in a ferroelectric BTO matrix (SI HAADF 340 kx combine.tif):
%       G(t) = G_bg + sum_{m=1}^{N} s_m(t) * g_pillars(m)
%   producing combinatorial multi-state conductance levels (K = 3..8),
%   asymmetric multi-pillar opening/closing cascades, short transient
%   dwells, optional deep trapped HRS ('trapped_hrs' woken at wake_V),
%   optional high-current excursions (high_i_trigger_V / high_i_relax_s),
%   and optional hard short (force_short_ohm).
%
%   Compatible with InstrumentSession.Sim. Pure base MATLAB.

    properties
        P
        Rs
        T              = 0
        Regime         = 'active_multipillar'
        PillarState    = logical([1 1 1 0])
        HighIActive    = false
        HighITime      = 0
        HighIRecovered = false
        N              = 0
    end

    methods
        function obj = VanMultiPillarSim(opts)
            if nargin < 1 || isempty(opts); opts = struct(); end
            d = VanMultiPillarSim.defaults();
            f = fieldnames(opts);
            for k = 1:numel(f)
                assert(isfield(d, f{k}), 'VanMultiPillarSim:UnknownParam', ...
                    'Unknown simulator parameter "%s".', f{k});
                d.(f{k}) = opts.(f{k});
            end
            obj.P      = d;
            obj.Rs     = RandStream('mt19937ar', 'Seed', d.seed);
            obj.Regime = char(d.initial_regime);
            nP         = numel(d.g_pillars);
            if numel(d.init_pillars) == nP
                obj.PillarState = logical(d.init_pillars(:)');
            else
                obj.PillarState = true(1, nP);
                if nP >= 4; obj.PillarState(end) = false; end
            end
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
            if strcmp(obj.Regime, 'trapped_hrs') && ~isfinite(obj.P.force_short_ohm)
                I = V / R + 2e-12 * randn(obj.Rs);
            else
                I = (V / R) * (1 + obj.P.noise_rel * obj.N + 0.002 * randn(obj.Rs));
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
            obj.PillarState    = logical(obj.P.init_pillars(:)');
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
                G = obj.P.G_bg + sum(obj.P.g_pillars(obj.PillarState));
                G = max(G, 1e-12) * (1 + 0.04 * min(abs(V), 2)^2);
                R = 1 / G;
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
                    obj.Regime      = 'active_multipillar';
                    obj.PillarState = logical(p.init_pillars(:)');
                end
                obj.T = obj.T + h;
                return;
            end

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
                obj.T = obj.T + h;
                return;
            end

            % Parallel nanopillars switch independently with pillar-specific thresholds
            nP = numel(p.g_pillars);
            if abs(V) >= 0.15
                for m = 1:nP
                    vTh = p.v_th(m);
                    % Near |V - vTh|, pillar fluctuates actively; asymmetric turn-off under neg V
                    wAct = exp(-0.5 * ((abs(V) - abs(vTh)) / p.v_width)^2);
                    if V < 0
                        % Negative bias tilts toward opening pillars above threshold, with back-hops
                        driveOff = 1 / (1 + exp(-8 * (abs(V) - abs(vTh))));
                        rOff = p.base_rate_hz * (0.25 + 1.4 * wAct) * (0.35 + 1.6 * driveOff);
                        rOn  = p.base_rate_hz * (0.25 + 1.4 * wAct) * (1.25 - 0.85 * driveOff);
                    else
                        % Positive bias promotes closing pillars
                        driveOn = 1 / (1 + exp(-6 * (V - 0.30)));
                        rOn  = p.base_rate_hz * (0.3 + wAct) * (0.5 + 1.5 * driveOn);
                        rOff = p.base_rate_hz * (0.15 + 0.5 * wAct) * (0.6 - 0.4 * driveOn);
                    end
                    if obj.PillarState(m)
                        if rand(obj.Rs) < (1 - exp(-max(rOff, 0) * h))
                            obj.PillarState(m) = false;
                        end
                    else
                        if rand(obj.Rs) < (1 - exp(-max(rOn, 0) * h))
                            obj.PillarState(m) = true;
                        end
                    end
                end
            end
            obj.T = obj.T + h;
        end
    end

    methods (Static)
        function d = defaults()
            d = struct( ...
                'initial_regime',   'active_multipillar', ...
                'R_hrs_ohm',        5e9, ...
                'G_bg',             1.5e-4, ...
                'g_pillars',        [1.2e-4, 2.2e-4, 3.6e-4, 5.5e-4], ...
                'init_pillars',     [1, 1, 1, 0], ...
                'v_th',             [-0.35, -0.50, -0.65, -0.80], ...
                'v_width',          0.22, ...
                'base_rate_hz',     0.55, ...
                'wake_V',           1.85, ...
                'wake_polarity',    1, ...
                'noise_rel',        0.004, ...
                'dt_read_s',        0.08, ...
                'high_i_trigger_V', Inf, ...
                'high_i_ohm',       15, ...
                'high_i_relax_s',   Inf, ...
                'force_short_ohm',  NaN, ...
                'seed',             20261225);
        end
    end
end
