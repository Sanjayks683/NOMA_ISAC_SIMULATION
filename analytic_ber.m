function ab = analytic_ber(cfg, EbNo_dB)
% ANALYTIC_BER Exact average uncoded BER of the four links in Rician fading.
%
%   ab = analytic_ber(cfg, EbNo_dB) returns column vectors noma_u1,
%   noma_u2, oma_u1, oma_u2 over EbNo_dB for the simulated receivers with
%   perfect CSI (the LS estimate over 114 pilots is within 0.05 dB of it):
%
%   Each dimension carries one Gray-coded bit per QPSK layer. With equalised
%   noise sigma^2 = noise/(2g) per dimension (g = |h|^2) and per-dimension
%   amplitudes A = sqrt(alpha2/2), B = sqrt(alpha1/2):
%     NOMA weak user (sign of A +- B + n):
%         P = [Q((A-B)/sigma) + Q((A+B)/sigma)] / 2
%     NOMA strong user: symbol-level SIC decides the weak bit, subtracts +-A
%         and adds the imperfect-SIC residual r ~ N(0, xi*alpha2/2), then
%         decides its own bit. For s1 = +B (s2 = +A by symmetry)
%         P(+B) = P(n > -(A+B), n+r < -B) + P(n < -(A+B), n+r < -(2A+B))
%         P(-B) = P(n > B-A,    n+r >  B) + P(n < B-A,    n+r >  B-2A)
%         each term an integral of phi(n) Phi(.) over the branch's interval
%         (with xi = 0 it reduces to the known Q-function sum, e.g. Kara &
%         Kaya, IEEE Commun. Lett. 2018).
%     OMA users: Gray 16-QAM, i.e. two 4-PAM bits per dimension, exact by
%         summing the Gaussian mass of every wrong-label decision region.
%   The conditional BER is averaged over the unit-mean Rician density of g
%   (K per user), on a logarithmic grid from 1e-9 that resolves the deep
%   fades dominating at high SNR. The time correlation of the fading does
%   not change an average.

    EbNo_dB = EbNo_dB(:);
    [noise_strong, noise_weak] = link_noise_power(cfg, EbNo_dB);
    A = sqrt(cfg.alpha2 * cfg.P_total / 2);
    B = sqrt(cfg.alpha1 * cfg.P_total / 2);
    sr = sqrt(cfg.xi * cfg.alpha2 * cfg.P_total / 2);

    g = logspace(-9, log10(30), 800).';
    dlng = log(g(2) / g(1));
    w_strong = rician_pdf(g, cfg.K_factor_dB_strong) .* g * dlng;
    w_weak = rician_pdf(g, cfg.K_factor_dB_weak) .* g * dlng;

    n = numel(EbNo_dB);
    ab.noma_u1 = zeros(n, 1);
    ab.noma_u2 = zeros(n, 1);
    ab.oma_u1 = zeros(n, 1);
    ab.oma_u2 = zeros(n, 1);
    Qf = @(x) 0.5 * erfc(x / sqrt(2));
    for i = 1:n
        s_w = sqrt(noise_weak(i) ./ (2 * g));
        s_s = sqrt(noise_strong(i) ./ (2 * g));
        ab.noma_u2(i) = sum(w_weak .* 0.5 .* (Qf((A - B) ./ s_w) + Qf((A + B) ./ s_w)));
        ab.noma_u1(i) = sum(w_strong .* strong_ber(s_s, A, B, sr));
        ab.oma_u1(i) = sum(w_strong .* pam4_gray_ber(s_s));
        ab.oma_u2(i) = sum(w_weak .* pam4_gray_ber(s_w));
    end
end

function p = strong_ber(s, A, B, sr)
% Conditional BER of the SIC receiver's own bit, per noise std s (vector).
    p = 0.5 * (branch(s, sr, -(A+B), Inf, -B, true) + branch(s, sr, -Inf, -(A+B), -(2*A+B), true) + ...
               branch(s, sr, B-A, Inf, B, false) + branch(s, sr, -Inf, B-A, B-2*A, false));
end

function P = branch(s, sr, a, b, c, below)
% P(a < n < b, n + r < c) (below) or P(a < n < b, n + r > c), n ~ N(0, s^2),
%   r ~ N(0, sr^2) independent; vector over s.
    Phi = @(x) 0.5 * erfc(-x / sqrt(2));
    if sr == 0
        if below
            P = max(Phi(min(b, c) ./ s) - Phi(a ./ s), 0);
        else
            P = max(Phi(b ./ s) - Phi(max(a, c) ./ s), 0);
        end
        return;
    end
    if below
        f = @(x) exp(-x.^2 ./ (2 * s.^2)) ./ (sqrt(2*pi) * s) .* Phi((c - x) / sr);
    else
        f = @(x) exp(-x.^2 ./ (2 * s.^2)) ./ (sqrt(2*pi) * s) .* Phi((x - c) / sr);
    end
    % The noise density can be far narrower than the interval; waypoints
    % around its centre and at the residual's step keep the adaptive
    % quadrature from stepping over either.
    way = [c, 0, reshape([-1; 1] * [1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3], 1, [])];
    way = unique(way(isfinite(way) & way > a & way < b));
    P = integral(f, a, b, 'ArrayValued', true, 'Waypoints', way, 'RelTol', 1e-9, 'AbsTol', 1e-16);
end

function p = pam4_gray_ber(s)
% Exact BER of Gray 4-PAM (one dimension of unit-power 16-QAM), vector over s.
    lev = [-3 -1 1 3] / sqrt(10);
    edges = [-Inf, -2, 0, 2, Inf] / sqrt(10);
    labels = [0 0; 0 1; 1 1; 1 0];
    Phi = @(x) 0.5 * erfc(-x / sqrt(2));
    p = zeros(size(s));
    for l = 1:4
        for j = 1:4
            wrong = sum(labels(j, :) ~= labels(l, :));
            if wrong
                p = p + wrong * (Phi((edges(j+1) - lev(l)) ./ s) - Phi((edges(j) - lev(l)) ./ s));
            end
        end
    end
    p = p / (4 * 2);
end

function f = rician_pdf(y, K_dB)
% Density of |h|^2 for a unit-mean Rician channel with factor K.
    K = 10^(K_dB / 10);
    c = 2 * sqrt(K * (K + 1));
    f = (K + 1) .* exp(-K - (K + 1) .* y + c .* sqrt(y)) .* besseli(0, c .* sqrt(y), 1);
end
