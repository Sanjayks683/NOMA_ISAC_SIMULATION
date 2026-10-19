function [ber_u1, ber_u2, bits_u1_hat, bits_u2_hat] = phase3_sic_decoder(rx_user1, rx_user2, bits_u1_true, bits_u2_true, cfg)
% PHASE3_SIC_DECODER Implements Phase III: Receiver-Side SIC Decoding with Imperfect SIC
%
%   [ber_u1, ber_u2, bits_u1_hat, bits_u2_hat] = phase3_sic_decoder(rx_user1, rx_user2, bits_u1_true, bits_u2_true, cfg)
%
%   User 2 (Weak User) treats User 1's signal as interference and directly decodes.
%   User 1 (Strong User) performs Successive Interference Cancellation (SIC)
%   by first decoding User 2's signal, reconstructing it, and subtracting it.
%   This implementation includes Imperfect SIC, where a residual fraction of
%   User 2's power remains in the cleaned signal, impacting User 1's SINR.
%
%   Both receivers estimate the channel from the pilot comb (see ofdm_demod_ls);
%   no perfect CSI is assumed.

    %% User 2 (Weak User) Decoding - Direct Demodulation
    % 1. OFDM demodulation + LS channel estimation + ZF equalization
    y2_eq = ofdm_demod_ls(rx_user2, cfg);

    % 2-4. Scale signal by 1/sqrt(alpha2*P_total) before demodulation
    % The equalized signal is approximately: sqrt(alpha2*P)*s2 + sqrt(alpha1*P)*s1 + noise
    y2_scaled = y2_eq / sqrt(cfg.alpha2 * cfg.P_total);

    % 5. Demodulate (qam_demodulate), treating User 1's signal as noise
    bits_u2_hat = qam_demodulate(y2_scaled(:), cfg.mod_order_user2);

    % 6. Compute BER for User 2
    ber_u2 = mean(bits_u2_true(:) ~= bits_u2_hat(:));


    %% User 1 (Strong User) SIC Decoding
    % 1. OFDM demodulation + LS channel estimation + ZF equalization
    y1_eq = ofdm_demod_ls(rx_user1, cfg);

    % Step A: First decode User 2's signal (higher power) from User 1's received signal
    % Scale by 1/sqrt(alpha2*P_total) to properly demodulate User 2
    y1_u2_scaled = y1_eq / sqrt(cfg.alpha2 * cfg.P_total);
    bits_u2_hat_at_u1 = qam_demodulate(y1_u2_scaled(:), cfg.mod_order_user2);

    % RE-modulate to get s2_hat symbols
    s2_hat = qam_modulate(bits_u2_hat_at_u1, cfg.mod_order_user2);
    s2_hat = reshape(s2_hat, size(y1_eq)); % Reshape to [num_data_sc x num_symbols]

    % Step B: Reconstruct User 2's contribution and subtract WITH IMPERFECT SIC
    % Perfect reconstruction would exactly remove User 2's interference:
    recon = sqrt(cfg.alpha2 * cfg.P_total) * s2_hat;

    % Due to imperfect SIC (e.g. channel estimation errors, hardware impairments),
    % a fraction xi of User 2's power survives cancellation. It is modelled as a
    % random complex error on each reconstructed symbol, e .* s2_hat with
    % e ~ CN(0, xi) drawn per resource element -- the form a reconstruction
    % error from an imperfect channel estimate takes. Because QPSK is constant
    % modulus, the residual is Gaussian with power exactly xi*alpha2*P_total,
    % which is the interference term the rate formula in Phase V assumes.
    e = sqrt(cfg.xi / 2) * (randn(size(s2_hat)) + 1i * randn(size(s2_hat)));
    residual = sqrt(cfg.alpha2 * cfg.P_total) * e .* s2_hat;

    % Cleaned signal: y_clean = equalized_signal - recon + residual
    y1_clean = y1_eq - recon + residual;

    % Step C: Decode User 1's own signal from the cleaned signal
    % Scale by 1/sqrt(alpha1*P_total) for demodulation
    y1_clean_scaled = y1_clean / sqrt(cfg.alpha1 * cfg.P_total);
    bits_u1_hat = qam_demodulate(y1_clean_scaled(:), cfg.mod_order_user1);

    % Compute BER for User 1
    ber_u1 = mean(bits_u1_true(:) ~= bits_u1_hat(:));

end
