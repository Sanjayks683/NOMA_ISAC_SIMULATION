function out = link_outage(cfg, EbNo_dB)
% LINK_OUTAGE Exact outage probability of each user under NOMA and OMA.
%
%   out = link_outage(cfg, EbNo_dB) returns column vectors noma_u1, noma_u2,
%   oma_u1, oma_u2 over EbNo_dB, plus the target rate R (bit/s/Hz).
%
%   An outage is a codeword (one OFDM symbol, flat fading) whose channel
%   cannot support the transmitted information rate
%   R = cfg.code_info_bits / cfg.num_data_sc bit per subcarrier of the band
%   (the same for both schemes, by the equal-payload design). With g the
%   per-subcarrier SNR of the symbol, |h|^2 / noise:
%     OMA user:      0.5*log2(1 + g) < R        (half the band each)
%     NOMA weak:     log2(1 + a2 g/(a1 g + 1)) < R
%     NOMA strong:   the weak user's layer cannot be decoded for SIC,
%                    OR log2(1 + a1 g/(xi a2 g + 1)) < R
%   Each is a threshold on |h|^2, whose unit-mean Rician CDF is evaluated by
%   numerical integration of its density (no Marcum-Q toolbox function), so
%   the curves carry no Monte Carlo noise at any probability. For long codes,
%   outage is the best block error rate any code can reach; a real code's
%   BLER runs parallel to it, a few dB to the right.

    EbNo_dB = EbNo_dB(:);
    R = cfg.code_info_bits / cfg.num_data_sc;
    a1 = cfg.alpha1 * cfg.P_total;
    a2 = cfg.alpha2 * cfg.P_total;
    t = 2^R - 1;

    theta_weak = positive_ratio(t, a2 - t * a1);          % NOMA weak layer, g threshold
    theta_strong = positive_ratio(t, a1 - t * cfg.xi * a2);  % NOMA strong layer after SIC
    theta_oma = 2^(2 * R) - 1;

    [noise_strong, noise_weak] = link_noise_power(cfg, EbNo_dB);
    out.R = R;
    out.noma_u1 = rician_cdf(max(theta_strong, theta_weak) * noise_strong, cfg.K_factor_dB_strong);
    out.noma_u2 = rician_cdf(theta_weak * noise_weak, cfg.K_factor_dB_weak);
    out.oma_u1 = rician_cdf(theta_oma * noise_strong, cfg.K_factor_dB_strong);
    out.oma_u2 = rician_cdf(theta_oma * noise_weak, cfg.K_factor_dB_weak);
end

function r = positive_ratio(num, den)
% Threshold num/den, or Inf when the layer can never reach the rate.
    if den <= 0
        r = Inf;
    else
        r = num / den;
    end
end

function F = rician_cdf(x, K_dB)
% CDF of |h|^2 for a unit-mean Rician channel with factor K, at each x.
    K = 10^(K_dB / 10);
    c = 2 * sqrt(K * (K + 1));
    % besseli(0, z, 1) = I0(z) exp(-z) keeps the density finite for large z.
    pdf = @(y) (K + 1) .* exp(-K - (K + 1) .* y + c .* sqrt(y)) .* besseli(0, c .* sqrt(y), 1);
    F = ones(size(x));
    for k = 1:numel(x)
        if isfinite(x(k))
            F(k) = min(1, integral(pdf, 0, x(k), 'RelTol', 1e-10, 'AbsTol', 1e-14));
        end
    end
end
