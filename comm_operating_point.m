function op = comm_operating_point(cfg, P_tx_dBm)
% COMM_OPERATING_POINT Where a given UAV transmit power puts the comm users on the Eb/No axis.
%
%   op = comm_operating_point(cfg, P_tx_dBm) returns a struct:
%     EbNo_dB     - position on the simulation's Eb/No axis (the strong user's)
%     snr_u1_dB   - strong user's mean per-sample SNR (Rescue Team)
%     snr_u2_dB   - weak user's, i.e. snr_u1_dB - weak_user_penalty_dB
%     P_rx_u1_dBm - strong user's mean received power
%     fspl_dB     - free-space path loss to the strong user
%
%   The BER and rate curves are swept over Eb/No; this marks where a real
%   transmitter would operate on them. Strong user: free-space LoS path loss
%   over its 3D distance, the UAV sector gain, the terminal's gain and noise
%   figure, noise over the sampling bandwidth. The simulation's per-sample
%   SNR (link_noise_power) is exactly this mean SNR, so the Eb/No point
%   follows by inverting that conversion. The weak user sits
%   weak_user_penalty_dB lower in this model; the 1.85 dB extra free-space
%   loss from its greater distance is folded into that penalty.

    R1 = cfg.targets(cfg.user1_target_idx).target_range;
    op.fspl_dB = 20*log10(4*pi*R1 / cfg.lambda);
    op.P_rx_u1_dBm = P_tx_dBm + cfg.G_tx_dBi + cfg.G_ue_dBi - op.fspl_dB;
    noise_dBm = 10*log10(cfg.k_B * cfg.T0 * 1e3) + cfg.NF_ue_dB + 10*log10(cfg.fs);
    op.snr_u1_dB = op.P_rx_u1_dBm - noise_dBm;
    op.snr_u2_dB = op.snr_u1_dB - cfg.weak_user_penalty_dB;

    [~, ~, snr_at_0dB] = link_noise_power(cfg, 0);
    op.EbNo_dB = op.snr_u1_dB - snr_at_0dB;
end
