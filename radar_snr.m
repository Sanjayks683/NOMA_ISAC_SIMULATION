function snr_re = radar_snr(cfg, target_range, rcs, P_tx_dBm)
% RADAR_SNR Echo SNR per resource element (one subcarrier in one OFDM symbol).
%
%   snr_re = radar_snr(cfg, target_range, rcs, P_tx_dBm)
%   Inputs broadcast against each other (implicit expansion).
%
%   Radar equation, monostatic, free space:
%       P_rx = P_t * G_t * G_r * lambda^2 * rcs / ((4*pi)^3 * R^4 * L_sys)
%   Thermal noise per sample over the sampling bandwidth: N = k*T0*F*fs.
%
%   The simulation's waveform has unit average power on every active
%   subcarrier, i.e. P_x = (num_data_sc + num_pilot_sc)/N_fft per time sample,
%   and its FFT is unitary. With radar noise normalised to unit variance per
%   sample, an echo scaled by sqrt(snr_re) then has per-sample SNR P_rx/N:
%       snr_re = (P_rx / N) / P_x
%   This is also the per-resource-element SNR that sensing_crb takes.

    P_t = 10.^((P_tx_dBm - 30) / 10);                          % W
    G = 10^((cfg.G_tx_dBi + cfg.G_rx_dBi) / 10);
    L = 10^(cfg.L_sys_dB / 10);
    P_rx = P_t .* G .* cfg.lambda^2 .* rcs ./ ((4*pi)^3 .* target_range.^4 .* L);

    N = cfg.k_B * cfg.T0 * 10^(cfg.NF_radar_dB / 10) * cfg.fs; % W per sample
    P_x = (cfg.num_data_sc + cfg.num_pilot_sc) / cfg.N_fft;

    snr_re = P_rx ./ N ./ P_x;
end
