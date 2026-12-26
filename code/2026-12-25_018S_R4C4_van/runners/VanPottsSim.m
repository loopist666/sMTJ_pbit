classdef VanPottsSim < handle
%VANPOTTSSIM  Adaptive K-state multi-nanopillar Potts simulator ('sim' only).
%
%   Models 018S R4C4 repeatable low-R entry bridging (V >= +set_th_V -> ~37.5 Ohm)
%   and K ordered multi-nanopillar opening levels under negative bias V <= -0.15 V.
%   Default (grounded in 2026-12-25_230926 real data) models K = 4 levels:
%     s = 1 (~39 Ohm), s = 2 (~50 Ohm), s = 3 (~142 Ohm), s = 4 (~215 Ohm)
%   Supports any K >= 2 override via simOpts (R_states_ohm, V_th_V, w_th_V).
%   Includes optional force_short_ohm for safety-abort verification.

    properties
        P
        Rs
        T       = 0
        IsOpen  = false
        CurR    = 37.5
        LastNeg = false
    end

    methods
        function obj = VanPottsSim(opts)
            if nargin < 1 || isempty(opts); opts = struct(); end
            d = VanPottsSim.defaults();
            f = fieldnames(opts);
            for k = 1:numel(f)
                assert(isfield(d, f{k}), 'VanPottsSim:UnknownParam', 'Unknown "%s".', f{k});
                d.(f{k}) = opts.(f{k});
            end
            K = numel(d.R_states_ohm);
            assert(K >= 2 && numel(d.V_th_V) == (K - 1) && numel(d.w_th_V) == (K - 1), ...
                'VanPottsSim:BadStates', 'R_states_ohm (len K) must match V_th_V/w_th_V (len K-1).');
            obj.P  = d;
            obj.Rs = RandStream('mt19937ar', 'Seed', d.seed);
            if d.initial_hrs
                obj.IsOpen = true;
                obj.CurR   = 5e9;
            else
                obj.IsOpen = false;
                obj.CurR   = d.R_low_ohm;
            end
        end

        function t = now_s(obj)
            t = obj.T;
        end

        function advance(obj, dt, V)
            obj.step(dt, V);
        end

        function [I, hit] = readCurrent(obj, V, compliance, ~)
            if nargin < 3 || isempty(compliance); compliance = Inf; end
            obj.step(obj.P.dt_read_s, V);
            R = obj.currentR();
            I = (V / R) * (1 + obj.P.noise_rel * randn(obj.Rs));
            hit = abs(I) >= compliance;
            if abs(I) > compliance; I = sign(I) * compliance; end
        end

        function [V, hit, Iact] = readVoltage(obj, I, vcomp, ~)
            if nargin < 3 || isempty(vcomp); vcomp = Inf; end
            obj.step(obj.P.dt_read_s, 0.05);
            R = obj.currentR();
            V = I * R; Iact = I;
            hit = abs(V) >= vcomp;
            if hit; V = sign(V) * vcomp; Iact = V / R; end
        end

        function G = conductance(obj)
            G = 1 / obj.currentR();
        end

        function hit = applyBias(obj, V, dt, compliance)
            if nargin < 4 || isempty(compliance); compliance = Inf; end
            obj.step(dt, V);
            hit = abs(V / obj.currentR()) >= compliance;
        end

        function evolve(obj, V, dt)
            obj.step(dt, V);
        end

        function reset(obj, ~)
            obj.IsOpen = obj.P.initial_hrs;
            if obj.IsOpen; obj.CurR = 5e9; else; obj.CurR = obj.P.R_low_ohm; end
            obj.LastNeg = false;
        end
    end

    methods (Access = private)
        function R = currentR(obj)
            if isfinite(obj.P.force_short_ohm)
                R = obj.P.force_short_ohm;
            else
                R = obj.CurR;
            end
        end

        function step(obj, dt, V)
            p = obj.P;
            if isfinite(p.force_short_ohm)
                obj.T = obj.T + dt;
                return;
            end
            if V >= p.set_th_V
                obj.IsOpen  = false;
                obj.LastNeg = false;
                obj.CurR    = max(15.0, p.R_low_ohm * (1 + 0.020 * randn(obj.Rs)));
            elseif V <= -0.15
                if ~obj.LastNeg
                    obj.LastNeg = true;
                    av = abs(V);
                    K  = numel(p.R_states_ohm);
                    pGt = 1 ./ (1 + exp(-(av - p.V_th_V(:)') ./ p.w_th_V(:)'));
                    for k = 2:numel(pGt); pGt(k) = min(pGt(k), pGt(k - 1)); end
                    pr = zeros(1, K);
                    pr(1) = max(0, 1 - pGt(1));
                    for k = 2:(K - 1)
                        pr(k) = max(0, pGt(k - 1) - pGt(k));
                    end
                    pr(K) = max(0, pGt(K - 1));
                    if sum(pr) <= 0; pr = ones(1, K) / K; else; pr = pr / sum(pr); end
                    cdf = cumsum(pr);
                    u   = rand(obj.Rs);
                    sId = find(u <= cdf, 1, 'first');
                    if isempty(sId); sId = K; end
                    rMean = p.R_states_ohm(sId);
                    obj.IsOpen = (rMean > 1.2 * p.R_low_ohm);
                    obj.CurR   = max(20.0, rMean * (1 + p.band_jitter * randn(obj.Rs)));
                end
            else
                obj.LastNeg = false;
            end
            obj.T = obj.T + dt;
        end
    end

    methods (Static)
        function d = defaults()
            d = struct( ...
                'initial_hrs',     false, ...
                'R_low_ohm',       37.5, ...
                'R_states_ohm',    [39.0, 50.0, 142.0, 215.0], ...
                'V_th_V',          [0.195, 0.255, 0.385], ...
                'w_th_V',          [0.008, 0.015, 0.025], ...
                'set_th_V',        0.30, ...
                'band_jitter',     0.03, ...
                'noise_rel',       0.008, ...
                'dt_read_s',       0.06, ...
                'force_short_ohm', NaN, ...
                'seed',            20261226);
        end
    end
end
