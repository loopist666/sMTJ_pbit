classdef VanIsingSim < handle
%VANISINGSIM  Simulator for closed-loop repeatable-entry HITL Ising Machine ('sim' only).
%
%   Models 018S R4C4 repeatable low-R entry bridging (V >= +0.30 V -> ~34 Ohm)
%   and stochastic negative-bias nanogap opening (V < -0.15 V -> ~220..600 Ohm
%   with probability P(open | |V|) = 1 / (1 + exp(-(|V| - V50)/w_V))).
%   Includes optional force_short_ohm for safety-abort verification.

    properties
        P
        Rs
        T       = 0
        IsOpen  = false
        CurR    = 34.0
        LastNeg = false
    end

    methods
        function obj = VanIsingSim(opts)
            if nargin < 1 || isempty(opts); opts = struct(); end
            d = VanIsingSim.defaults();
            f = fieldnames(opts);
            for k = 1:numel(f)
                assert(isfield(d, f{k}), 'VanIsingSim:UnknownParam', 'Unknown "%s".', f{k});
                d.(f{k}) = opts.(f{k});
            end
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
                obj.CurR    = p.R_low_ohm * (1 + 0.03 * randn(obj.Rs));
            elseif V <= -0.15
                if ~obj.LastNeg
                    obj.LastNeg = true;
                    pOpen = 1 / (1 + exp(-(abs(V) - p.V50_V) / p.w_V));
                    if rand(obj.Rs) < pOpen
                        obj.IsOpen = true;
                        b = p.R_high_bands(randi(obj.Rs, numel(p.R_high_bands)));
                        obj.CurR = b * (1 + 0.05 * randn(obj.Rs));
                    else
                        obj.IsOpen = false;
                        obj.CurR = p.R_low_ohm * (1 + 0.05 * abs(randn(obj.Rs)));
                    end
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
                'R_low_ohm',       34.0, ...
                'R_high_bands',    [220, 380, 620], ...
                'set_th_V',        0.30, ...
                'V50_V',           0.35, ...
                'w_V',             0.055, ...
                'noise_rel',       0.008, ...
                'dt_read_s',       0.06, ...
                'force_short_ohm', NaN, ...
                'seed',            20261225);
        end
    end
end
