function [tx_time_signal, tx_grid, bits_u1, bits_u2, s1_symbols, s2_symbols] = phase1_waveform(cfg, bits_u1, bits_u2)
% PHASE1_WAVEFORM Implements Phase I: Power-Domain NOMA Superposition and OFDM Generation.
% Inputs:
%   cfg: Configuration struct from parameters_config()
%   bits_u1, bits_u2 (optional): bit streams to transmit, e.g. coded bits
%     from channel_encode laid out one OFDM symbol after another; random
%     bits are drawn when omitted
% Outputs:
%   tx_time_signal: Serialized time-domain transmit signal
%   tx_grid: Full frequency-domain OFDM grid [N_fft x num_symbols]
%   bits_u1, bits_u2: Transmitted bit streams for User 1 and User 2
%   s1_symbols, s2_symbols: Modulated symbols before NOMA superposition

    % 1. Bit streams: supplied, or independent random bits
    if nargin < 3
        total_data_symbols = cfg.num_data_sc * cfg.num_symbols;
        bits_u1 = randi([0 1], total_data_symbols * log2(cfg.mod_order_user1), 1);
        bits_u2 = randi([0 1], total_data_symbols * log2(cfg.mod_order_user2), 1);
    end
    bits_u1 = bits_u1(:);
    bits_u2 = bits_u2(:);

    % 2. Modulate
    s1_symbols = qam_modulate(bits_u1, cfg.mod_order_user1);
    s2_symbols = qam_modulate(bits_u2, cfg.mod_order_user2);
    
    % 3. Power-domain NOMA superposition
    % NOMA superposition equation: x = sqrt(alpha2*P)*s2 + sqrt(alpha1*P)*s1
    % Weak user gets more power (alpha2 > alpha1)
    x_noma = sqrt(cfg.alpha2 * cfg.P_total) * s2_symbols + sqrt(cfg.alpha1 * cfg.P_total) * s1_symbols;
    
    % 4. Reshape into data_grid; OTFS / AFDM spread the superposed symbols
    % over the resource elements (waveform_precode, identity for OFDM)
    data_grid = waveform_precode(cfg, reshape(x_noma, cfg.num_data_sc, cfg.num_symbols));
    
    % 5. Construct pilot_grid
    pilot_grid = cfg.pilot_sequence;   % one sequence per symbol
    
    % 6. Build full OFDM frequency-domain grid
    tx_grid = zeros(cfg.N_fft, cfg.num_symbols);
    tx_grid(cfg.data_indices, :) = data_grid;
    tx_grid(cfg.pilot_indices, :) = pilot_grid;
    % Guard bands and DC remain zero inherently by initialization
    
    % 7. OFDM modulation: IFFT and Cyclic Prefix
    % IFFT scaled by sqrt(N_fft) to maintain power
    % ifftshift maps the CENTRED grid (DC at row N_fft/2+1, guards at the band
    % edges) onto the raw ifft's frequency ordering. Without it the intended
    % band-edge guards land around DC and the DC null lands at Nyquist, so the
    % occupied band comes out as two lobes with a hole in the middle.
    ifft_out = sqrt(cfg.N_fft) * ifft(ifftshift(tx_grid, 1), cfg.N_fft, 1);
    
    % Prepend cyclic prefix
    cp_part = ifft_out(end - cfg.N_cp + 1 : end, :);
    ofdm_symbols_time = [cp_part; ifft_out];
    
    % 8. Serialize the time-domain matrix into a single column vector
    tx_time_signal = ofdm_symbols_time(:);

end
