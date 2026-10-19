function [noise_strong, noise_weak, snr_dB] = link_noise_power(cfg, EbNo_dB)
% LINK_NOISE_POWER Receiver noise power per time-domain sample for a given Eb/No.
%
%   [noise_strong, noise_weak, snr_dB] = link_noise_power(cfg, EbNo_dB)
%
%   Shared by Phase II (both comm receivers), Phase V (ergodic rates) and
%   comm_operating_point, so every comm quantity sits on the same x-axis.
%   The radar receiver does not use it: its noise is thermal, kT0*F*fs, and
%   its SNR follows the link budget (radar_snr).
%
%   Noise is referenced to the TRANSMITTED power, never measured from the
%   received signal. awgn(...,'measured') applied after fading normalises the
%   noise to the realised channel gain: with block fading it would cancel the
%   fade completely, and even here it tied the noise level to each frame's
%   average |h|^2.
%
%   Eb/No convention: bits_per_sym counts one user's bits per data subcarrier
%   (2 for QPSK). Each superposed NOMA symbol carries both users' bits (4 in
%   total), so the aggregate Eb/No is 10*log10(2) = 3.01 dB below this axis.
%   NOMA and OMA carry the same payload and use the same conversion, so the
%   comparison between them is unaffected; only absolute positions against
%   other papers shift. Pilot energy is charged to the data bits through the
%   num_data_sc/N_fft term.
%
%   Outputs:
%     noise_strong - noise variance per sample at the strong user
%     noise_weak   - the same plus the weak user's extra path loss
%     snr_dB       - time-domain SNR relative to the expected transmit power

    bits_per_sym = (log2(cfg.mod_order_user1) + log2(cfg.mod_order_user2)) / 2;
    snr_dB = EbNo_dB + 10*log10(bits_per_sym) + 10*log10(cfg.num_data_sc / cfg.N_fft);

    % Expected transmit power per sample: every active subcarrier (data and
    % pilot) has unit average power, and the IFFT is unitary.
    P_tx = (cfg.num_data_sc + cfg.num_pilot_sc) / cfg.N_fft;

    noise_strong = P_tx ./ 10.^(snr_dB / 10);
    noise_weak = noise_strong .* 10^(cfg.weak_user_penalty_dB / 10);
end
