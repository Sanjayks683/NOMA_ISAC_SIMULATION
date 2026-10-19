function [data_eq, h_ls, grid_eq] = ofdm_demod_ls(rx_sig, cfg)
% OFDM_DEMOD_LS OFDM demodulation with LS channel estimation and ZF equalization.
%
%   [data_eq, h_ls, grid_eq] = ofdm_demod_ls(rx_sig, cfg)
%
%   Shared by Phase III (BER decoding) and main_simulation (constellation/EVM)
%   so that both measure the same receiver: the plotted constellation uses the
%   same LS estimate as the reported BER, not the true channel.
%
%   Inputs:
%     rx_sig - received time-domain signal, length (N_fft+N_cp)*num_symbols
%     cfg    - configuration struct from parameters_config()
%
%   Outputs:
%     data_eq - equalized data subcarriers [num_data_sc x num_symbols]
%     h_ls    - LS channel estimate: [1 x num_symbols] for flat fading,
%               [N_fft x num_symbols] with multipath (cfg.ce_taps > 1)
%     grid_eq - full equalized frequency grid [N_fft x num_symbols]

    % 1. Reshape into matrix [N_fft+N_cp x num_symbols]
    rx_mat = reshape(rx_sig, cfg.N_fft + cfg.N_cp, cfg.num_symbols);

    % 2. Remove cyclic prefix (take rows N_cp+1 to end)
    rx_no_cp = rx_mat(cfg.N_cp + 1 : end, :);

    % 3. Apply FFT (scaled by 1/sqrt(N_fft)) to each column
    % fftshift returns the raw fft output to the CENTRED grid ordering that
    % cfg.pilot_indices / cfg.data_indices are defined against.
    rx_fft = fftshift(fft(rx_no_cp, cfg.N_fft, 1), 1) / sqrt(cfg.N_fft);

    % 4. LS channel estimation on the pilot comb.
    % Flat fading (cfg.ce_taps = 1): the channel is one scalar per symbol, so
    % the 114 pilot estimates are averaged, which puts the estimation error
    % 10*log10(114) = 20.6 dB below the noise: close to perfect CSI. Papers
    % that model a channel-estimation error variance (e.g. 0.3) are not
    % directly comparable; imperfect SIC is represented separately by cfg.xi
    % in phase3. The per-symbol estimate also absorbs each symbol's common
    % phase error from oscillator phase noise.
    % Multipath: the pilot estimates are projected onto the channel's
    % cfg.ce_taps delay taps (least squares, cfg.ce_proj) and evaluated on
    % every subcarrier, a noise reduction of 114/ce_taps over plain
    % interpolation.
    rx_pilots = rx_fft(cfg.pilot_indices, :);
    tx_pilots = cfg.pilot_sequence;
    if cfg.ce_taps == 1
        h_ls = mean(rx_pilots ./ tx_pilots, 1);
    else
        h_ls = cfg.ce_proj * (rx_pilots ./ tx_pilots);
    end

    % 5. Zero-Forcing equalization (vectorized across symbols)
    grid_eq = rx_fft ./ h_ls;
    data_eq = grid_eq(cfg.data_indices, :);
end
