function [crb_range, crb_vel, snr_int_dB, crb_u, crb_pos] = sensing_crb(cfg, snr_re, targets)
% SENSING_CRB Cramer-Rao bound on range, radial-velocity, angle and ground-position RMSE.
%
%   [crb_range, crb_vel, snr_int_dB, crb_u, crb_pos] = sensing_crb(cfg, snr_re, targets)
%   snr_re is the echo SNR per resource element on ONE receive element (see
%   radar_snr), any shape; the outputs have the same shape: CRB standard
%   deviations in metres, m/s and direction cosine, and the coherently
%   integrated SNR in dB over all elements. crb_pos (m) needs targets (struct
%   array with target_range and u, broadcast against snr_re); without it, or
%   for a single receive element, crb_u and crb_pos are NaN.
%
%   Model: Y(k,m,n) = a*X(k,m)*exp(-j2*pi*f_k*tau)*exp(j2*pi*fD*t_m)*exp(j*2*pi*d*n*u)
%   + W(k,m,n) with known symbols X of unit average power on every active
%   subcarrier, an unknown complex amplitude a, white noise, snr_re =
%   |a|^2/sigma^2, and N = cfg.num_rx elements at centred positions n*d.
%   With the phase unknown and centred axes, delay, Doppler and angle
%   decouple:
%       var(tau) >= 1 / (2 snr_re (2pi)^2 N M sum_k (f_k - fbar)^2)
%       var(fD)  >= 1 / (2 snr_re (2pi)^2 N K sum_m (t_m - tbar)^2)
%       var(u)   >= 1 / (2 snr_re (2pi d/lambda)^2 K M sum_n (n - nbar)^2)
%   For K uniformly spaced samples these reduce to the familiar
%   6/((2*pi*df)^2 * SNR * M * K*(K^2-1)).
%   Ground position (x along boresight, y along the array axis, altitude
%   known): y = R*u and x = sqrt(R^2 - h^2 - y^2), so with independent R and u
%   errors var(y) = u^2 var(R) + R^2 var(u) and var(x) = (R(1-u^2)/x)^2 var(R)
%   + (R^2 u/x)^2 var(u), and crb_pos = sqrt(var(x) + var(y)).
%
%   The bound is window-free. A 60 dB Chebyshev-windowed FFT with parabolic
%   peak interpolation is expected to sit at roughly twice it; any claimed
%   RMSE below it is an error, not an achievement.

    active = sort([cfg.data_indices(:); cfg.pilot_indices(:)]);
    f_k = (active - cfg.N_fft/2 - 1) * cfg.delta_f;   % centred grid frequencies
    K = numel(active);
    M = cfg.num_symbols;
    N = cfg.num_rx;
    t_m = (0:M-1).' * cfg.T_ofdm;
    Sf = sum((f_k - mean(f_k)).^2);
    St = sum((t_m - mean(t_m)).^2);
    Sn = N * (N^2 - 1) / 12 * cfg.rx_spacing_wl^2;   % sum (n d/lambda - mean)^2

    var_tau = 1 ./ (2 * snr_re * N * (2*pi)^2 * M * Sf);
    var_fd = 1 ./ (2 * snr_re * N * (2*pi)^2 * K * St);
    crb_range = cfg.c / 2 * sqrt(var_tau);
    crb_vel = cfg.lambda / 2 * sqrt(var_fd);
    snr_int_dB = 10*log10(snr_re * N * K * M);

    if N > 1
        var_u = 1 ./ (2 * snr_re * (2*pi)^2 * K * M * Sn);
        crb_u = sqrt(var_u);
    else
        var_u = NaN(size(snr_re));
        crb_u = var_u;
    end
    if nargin < 3 || N == 1
        crb_pos = NaN(size(snr_re));
        return;
    end
    R = reshape([targets.target_range], size(targets));
    u = reshape([targets.u], size(targets));
    h = cfg.uav_pos(3);
    y = R .* u;
    x = sqrt(max(R.^2 - h^2 - y.^2, eps));
    var_R = crb_range.^2;
    var_y = u.^2 .* var_R + R.^2 .* var_u;
    var_x = (R .* (1 - u.^2) ./ x).^2 .* var_R + (R.^2 .* u ./ x).^2 .* var_u;
    crb_pos = sqrt(var_x + var_y);
end
