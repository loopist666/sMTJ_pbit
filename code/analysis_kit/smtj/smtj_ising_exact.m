function [P, m, E] = smtj_ising_exact(J, h, beta)
%SMTJ_ISING_EXACT  Boltzmann distribution of a small Ising problem (n <= 12 spins).
%
%   [P, m, E] = SMTJ_ISING_EXACT(J, h, beta) with
%       E(m) = -sum_{i<j} J_ij m_i m_j - sum_i h_i m_i,   P(m) ~ exp(-beta E(m))
%   which is the stationary law of p-bits updated with
%       P(m_i = +1) = 1 / (1 + exp(-2 beta I_i)),   I_i = h_i + sum_j J_ij m_j.
%   Row k of P, m and E is the state with code k - 1, where
%       code = sum((m + 1) / 2 .* 2.^(0:n-1))   (spin 1 is the lowest bit).
%
%   See also SMTJ_ANALYZE, RUN_SMTJ_TEST.

h = h(:);
n = numel(h);
if n < 1 || n > 12 || ~isequal(size(J), [n n])
    error('smtj_ising_exact:BadSize', 'J must be n x n and h of length n (1 <= n <= 12).');
end
codes = (0:2^n - 1)';
m = 2 * double(bitget(repmat(codes, 1, n), repmat(1:n, numel(codes), 1))) - 1;
E = -0.5 * sum((m * J) .* m, 2) - m * h;
P = exp(-beta * (E - min(E)));
P = P / sum(P);
end
