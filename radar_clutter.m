function [clut, patches] = radar_clutter(tx_sig, cfg, P_tx_dBm, pn)
% RADAR_CLUTTER Ground-clutter echo on every receive channel.
%
%   [clut, patches] = radar_clutter(tx_sig, cfg, P_tx_dBm, pn)
%     tx_sig  - transmitted time signal [num_samples x 1] (after pa_model)
%     pn      - optional UAV oscillator phase [cfg.num_rx_samples x 1]
%     clut    - [cfg.num_rx_samples x cfg.num_rx], same scaling as radar_echo
%               (unit receiver noise per sample)
%     patches - the clutter model: per range sample d (rows) and azimuth
%               (columns): range_m, az_deg, snr (per RE, per element), fd, u
%
%   Model. The flat ground below the UAV is cut into patches one range sample
%   (c/2fs = 1.5 m slant) deep and cfg.clutter_az_step_deg wide, over the
%   whole ring from the altitude out to the processed range. A patch at slant
%   range R and grazing angle psi has RCS gamma*sin(psi) times its area
%   R*dr*dphi (the ground-range depth dr*R/rho times the arc rho*dphi), and
%   echoes through the two-way pattern of the transmit sector and a receive
%   element (sector_gain). Its complex amplitude is Rayleigh, independent per
%   patch and per frame; its Doppler is that of its direction relative to the
%   UAV velocity, and it arrives on the array with its own steering vector.
%   Because the targets are stationary, each one shares its range, Doppler
%   and direction with the clutter around it: only a smaller resolution cell
%   raises the signal-to-clutter ratio.
%
%   Generation. All patches at the same range sample share one delay, so the
%   clutter is a time-varying tapped delay line with one tap per sample
%   delay: tap d on channel n is sum over patches of amp*a_n(u)*exp(j2 pi fd t).
%   Each tap is evaluated at every symbol boundary and interpolated linearly
%   within a symbol (phase error < 1e-3 at the 2.8 kHz clutter Doppler), and
%   the delay line is applied block by block with overlap-save FFTs.
%   Sample-spaced taps represent diffuse clutter exactly in a band-limited
%   system; sub-sample positions only matter for point targets, which
%   radar_echo delays fractionally.

    if nargin < 4
        pn = [];
    end
    dr = cfg.c / (2 * cfg.fs);
    h = cfg.uav_pos(3);
    d_min = floor(h / dr) + 1;
    d_max = cfg.num_range_gates * cfg.N_cp;
    d = (d_min:d_max).';
    R = d * dr;
    az = -180:cfg.clutter_az_step_deg:180 - cfg.clutter_az_step_deg;
    rho = sqrt(R.^2 - h^2);
    dep = asind(h ./ R);
    sigma = 10^(cfg.clutter_gamma_dB / 10) * (h ./ R) .* (R * dr * deg2rad(cfg.clutter_az_step_deg));
    snr = radar_snr(cfg, R, sigma, P_tx_dBm) .* sector_gain(cfg, az, dep, 'tx') .* sector_gain(cfg, az, dep, 'rx');
    los = cat(3, rho .* cosd(az), rho .* sind(az), -h * ones(numel(R), numel(az))) ./ R;   % [D x Az x 3]
    v = reshape(cfg.uav_velocity, 1, 1, 3);
    fd = 2 * sum(los .* v, 3) / cfg.lambda;
    u = sum(los .* reshape(cfg.array_axis, 1, 1, 3), 3);
    patches = struct('range_m', R, 'az_deg', az, 'snr', snr, 'fd', fd, 'u', u);

    M = cfg.num_symbols;
    Lb = cfg.N_fft + cfg.N_cp;
    Nrx = cfg.num_rx_samples;
    nblk = ceil(Nrx / Lb);
    tk = (0:nblk).' * Lb / cfg.fs;    % tap evaluation times: block boundaries
    num_ch = cfg.num_rx;
    keep = snr > 1e-7 * max(snr(:));  % drop patches > 70 dB below the strongest

    H = zeros(d_max + 1, nblk + 1, num_ch);
    for i = 1:numel(d)
        k = keep(i, :);
        if ~any(k)
            continue;
        end
        a = sqrt(snr(i, k) / 2) .* (randn(1, nnz(k)) + 1i * randn(1, nnz(k)));
        E = exp(1i * 2 * pi * fd(i, k).' * tk.');                  % [P x (nblk+1)]
        H(d(i) + 1, :, :) = reshape(((array_steering(cfg, u(i, k)) .* a) * E).', 1, nblk + 1, num_ch);
    end

    x = tx_sig(:);
    num_samples = numel(x);
    if num_samples ~= M * Lb
        error('radar_clutter:Length', 'tx_sig must hold exactly one frame.');
    end
    if ~isempty(pn)
        x = x .* exp(1i * pn(1:num_samples));
    end
    Nf = 2^nextpow2(Lb + d_max);
    xpad = [zeros(d_max, 1); x; zeros(nblk * Lb - num_samples, 1)];
    Xs = fft(xpad((1:Lb + d_max).' + (0:nblk-1) * Lb), Nf);       % [Nf x nblk]
    Hf = fft(H, Nf, 1);                                             % [Nf x nblk+1 x ch]
    y0 = ifft(Xs .* Hf(:, 1:nblk, :));
    y1 = ifft(Xs .* Hf(:, 2:nblk+1, :));
    w = (0:Lb-1).' / Lb;
    y = (1 - w) .* y0(d_max + (1:Lb), :, :) + w .* y1(d_max + (1:Lb), :, :);
    clut = reshape(y, Lb * nblk, num_ch);
    clut = clut(1:Nrx, :);
    if ~isempty(pn)
        clut = clut .* exp(-1i * pn);
    end
end
