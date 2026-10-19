function [block_err, bit_err] = coded_receivers(rx, info, noise_strong, noise_weak, cfg)
% CODED_RECEIVERS Coded reception for all four links of one frame.
%
%   [block_err, bit_err] = coded_receivers(rx, info, noise_strong, noise_weak, cfg)
%     rx   - struct of received signals: noma_u1, noma_u2, oma_u1, oma_u2
%     info - struct of transmitted info bits, same fields, each
%            [cfg.code_info_bits x num_symbols] (one codeword per column)
%     noise_strong/weak - receiver noise per sample (link_noise_power)
%     block_err, bit_err - [1 x 4] codeword errors and info-bit errors in the
%            order [NOMA strong, NOMA weak, OMA strong, OMA weak]
%
%   NOMA weak user: soft-demodulates its own layer, treating the strong
%   user's layer as Gaussian noise of power alpha1, then decodes.
%   NOMA strong user: decodes the weak user's WHOLE CODEWORD first,
%   re-encodes, re-modulates and subtracts it (leaving the imperfect-SIC
%   residual of power xi*alpha2, as in phase3_sic_decoder), then decodes its
%   own codeword. A wrongly decoded weak-user codeword is subtracted as is, so
%   SIC error propagation is included.
%   OMA users: 16-QAM soft demodulation on their own subcarriers, then decoding.
%
%   The code (cfg.code_type), the bit layout (cfg.interleave, via
%   cw_to_stream / stream_to_cw) and the waveform (cfg.waveform, via
%   waveform_detect) are all taken from cfg. With OTFS or AFDM the SIC
%   subtraction happens after de-spreading, where the symbols live.
%
%   Decoding is overhead-bound, so the four independent decodes (weak at
%   weak, weak at strong, both OMA users) run as one batch, and only the
%   strong user's post-SIC decode runs separately.

    a1 = cfg.alpha1 * cfg.P_total;
    a2 = cfg.alpha2 * cfg.P_total;
    ns = cfg.num_symbols;
    to_cw = @(llr) stream_to_cw(llr, cfg);   % codewords in columns

    [y_w, h_w] = ofdm_demod_ls(rx.noma_u2, cfg);
    [y_s, h_s] = ofdm_demod_ls(rx.noma_u1, cfg);
    [~, h_o1, grid_o1] = ofdm_demod_ls(rx.oma_u1, cfg);
    [~, h_o2, grid_o2] = ofdm_demod_ls(rx.oma_u2, cfg);
    % Noise per resource element after zero-forcing, then the waveform's
    % symbol estimates and their error variance.
    % The constellations are only used by the iterative detector
    % (cfg.detector = 'vamp'): the superposed NOMA points, and 16-QAM for OMA.
    C_noma = sqrt(a2) * qam_points(cfg.mod_order_user2) + sqrt(a1) * qam_points(cfg.mod_order_user1).';
    C_oma = qam_points(cfg.mod_order_oma);
    [y_w, nv_w] = waveform_detect(cfg, y_w, noise_weak ./ abs(h_rows(h_w, cfg.data_indices)).^2, C_noma(:));
    [y_s, nv_s] = waveform_detect(cfg, y_s, noise_strong ./ abs(h_rows(h_s, cfg.data_indices)).^2, C_noma(:));
    [y_o1, nv_o1] = waveform_detect(cfg, grid_o1(cfg.oma_sc_u1, :), ...
        noise_strong ./ abs(h_rows(h_o1, cfg.oma_sc_u1)).^2, C_oma);
    [y_o2, nv_o2] = waveform_detect(cfg, grid_o2(cfg.oma_sc_u2, :), ...
        noise_weak ./ abs(h_rows(h_o2, cfg.oma_sc_u2)).^2, C_oma);

    % --- Stage 1: the four decodes that do not depend on each other ---
    llr = [to_cw(qam_llr(y_w / sqrt(a2), cfg.mod_order_user2, (nv_w + a1) / a2)), ...
           to_cw(qam_llr(y_s / sqrt(a2), cfg.mod_order_user2, (nv_s + a1) / a2)), ...
           to_cw(qam_llr(y_o1, cfg.mod_order_oma, nv_o1)), ...
           to_cw(qam_llr(y_o2, cfg.mod_order_oma, nv_o2))];
    dec = channel_decode(llr, cfg);
    weak_hat = dec(:, 1:ns);
    weak_at_strong = dec(:, ns+1:2*ns);
    oma1_hat = dec(:, 2*ns+1:3*ns);
    oma2_hat = dec(:, 3*ns+1:4*ns);

    % --- Stage 2: codeword-level SIC at the strong user ---
    s2_hat = reshape(qam_modulate(cw_to_stream(channel_encode(weak_at_strong, cfg), cfg), ...
        cfg.mod_order_user2), size(y_s));
    e = sqrt(cfg.xi / 2) * (randn(size(s2_hat)) + 1i * randn(size(s2_hat)));
    y_clean = y_s - sqrt(a2) * s2_hat + sqrt(a2) * e .* s2_hat;
    strong_hat = channel_decode(to_cw(qam_llr(y_clean / sqrt(a1), cfg.mod_order_user1, ...
        (nv_s + cfg.xi * a2) / a1)), cfg);

    errs = {strong_hat ~= info.noma_u1, weak_hat ~= info.noma_u2, ...
            oma1_hat ~= info.oma_u1, oma2_hat ~= info.oma_u2};
    block_err = cellfun(@(x) sum(any(x, 1)), errs);
    bit_err = cellfun(@(x) sum(x(:)), errs);
end

function c = qam_points(M)
% All M points of the Gray-coded square QAM of qam_modulate.
    bits = dec2bin(0:M-1, log2(M)).' - '0';
    c = qam_modulate(bits(:), M);
end
