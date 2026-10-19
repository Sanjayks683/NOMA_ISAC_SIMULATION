function a = array_steering(cfg, u)
% ARRAY_STEERING Steering vectors of the receive ULA, [num_rx x numel(u)].
%
%   a = array_steering(cfg, u), u = direction cosine(s) along cfg.array_axis.
%   Element positions are centred on the array, so a has no common phase and
%   the angle estimate decouples from the range and Doppler estimates.
    n = (0:cfg.num_rx-1).' - (cfg.num_rx - 1) / 2;
    a = exp(1i * 2 * pi * cfg.rx_spacing_wl * n * u(:).');
end
