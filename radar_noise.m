function w = radar_noise(cfg)
% RADAR_NOISE Unit-variance complex receiver noise for every radar channel,
%   [cfg.num_rx_samples x cfg.num_rx]. Echo, clutter and self-interference
%   amplitudes are all scaled against it (radar_snr).
    w = (randn(cfg.num_rx_samples, cfg.num_rx) + 1i * randn(cfg.num_rx_samples, cfg.num_rx)) / sqrt(2);
end
