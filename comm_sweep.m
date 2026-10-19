function res = comm_sweep(cfg, quiet)
% COMM_SWEEP BER, coded BLER, outage and ergodic rates, NOMA vs OMA, over Eb/No.
%   Every frame carries channel-coded data (channel_encode: one codeword per
%   user per OFDM symbol). The raw (uncoded) BER is measured on the coded bits
%   by hard decisions; coded_receivers then decodes the same received signals
%   to give the block error rate (BLER) and coded BER.
%
%   The frame is the independent trial (fresh fading, noise and data), so the
%   BER and BLER confidence intervals are frame-level (1.96 x std of the
%   per-frame values / sqrt(frames)): errors arrive in bursts because fading
%   is flat across the band and correlated over ~47 symbols. Each Eb/No point
%   runs at least cfg.num_monte_carlo frames and keeps going, checking every
%   cfg.mc_check_every frames, until all four raw-BER intervals are within
%   cfg.ber_ci_rel_target of their means or cfg.mc_max_frames is reached.
%   Decoding is the expensive part, so it has its own stopping rule: the same
%   target on the four BLERs, capped at cfg.coded_max_frames.
%
%   A point with zero errors never meets the target. It is reported as "0 in
%   N" with two 95% upper bounds (zero_error_bound): res.*_ub_indep treats
%   every bit (codeword) as independent, which fading clustering makes
%   optimistic; res.*_ub_frame assumes only independent frames and is
%   conservative but guaranteed. res.ber_plot_floor and
%   res.bler_plot_floor (1/N) are only where such a point is drawn on a log
%   axis; they are not bounds. The exact outage probability (link_outage) is
%   added for every point: it is what the coded BLER tends to in flat fading,
%   and it has no Monte Carlo noise.
%
%   Rates are Gaussian-signalling achievable rates averaged over the same
%   fading realisations the BER simulation uses; the OMA frames reuse the
%   NOMA frame's fading and noise.
%
%   The same sweep serves link_study.m and impairment_study.m: cfg selects
%   the code (code_type), interleaving (interleave), waveform (waveform),
%   PA back-off, phase noise and multipath. For the OTFS and AFDM waveforms
%   the raw BER is not measured (a hard decision per subcarrier means
%   nothing before de-spreading) and only the coded results are reported;
%   with multipath the exact outage is not available (NaN). quiet = true
%   suppresses the per-point printout.
    if nargin < 2
        quiet = false;
    end
    ofdm_wave = strcmp(cfg.waveform, 'ofdm');

    EbNo_range = cfg.EbNo_dB_range(:);
    num_EbNo = numel(EbNo_range);
    num_mc = cfg.num_monte_carlo;                    % minimum frames per point
    max_mc = max(num_mc, cfg.mc_max_frames);         % cap per point
    max_coded = min(max_mc, cfg.coded_max_frames);   % cap on decoded frames
    ns = cfg.num_symbols;
    n_info = cfg.code_info_bits;

    fber_u1 = nan(num_EbNo, max_mc);
    fber_u2 = nan(num_EbNo, max_mc);
    fber_u1_oma = nan(num_EbNo, max_mc);
    fber_u2_oma = nan(num_EbNo, max_mc);
    fbler = nan(num_EbNo, max_coded, 4);   % per-frame BLER, [NOMA strong, NOMA weak, OMA strong, OMA weak]
    fcber = nan(num_EbNo, max_coded, 4);   % per-frame coded (information) BER
    frames_used = zeros(num_EbNo, 1);
    coded_frames = zeros(num_EbNo, 1);
    rate_u1_noma = zeros(num_EbNo, 1);
    rate_u2_noma = zeros(num_EbNo, 1);
    rate_u1_oma = zeros(num_EbNo, 1);
    rate_u2_oma = zeros(num_EbNo, 1);

    % OMA uses cfg.mod_order_oma (16-QAM) on half the subcarriers, so each OMA
    % user carries the same codeword per symbol as its NOMA counterpart.
    half_sc = numel(cfg.oma_sc_u1);
    num_bits_oma = cfg.code_coded_bits * ns;

    a1 = cfg.alpha1 * cfg.P_total;
    a2 = cfg.alpha2 * cfg.P_total;

    if ~quiet
        fprintf(['Phase V (communications): %d Eb/No points x %d-%d frames (until BER CI within %.0f%%), ' ...
                 'decoding up to %d frames per point...\n'], ...
            num_EbNo, num_mc, max_mc, 100 * cfg.ber_ci_rel_target, max_coded);
        fprintf(['  NOMA: %d-QAM on %d SCs/user | OMA: %d-QAM on %d SCs/user | code: %s, rate 1/2, ' ...
                 '%d info bits per codeword | %s interleaving | %s\n'], ...
            cfg.mod_order_user1, cfg.num_data_sc, cfg.mod_order_oma, half_sc, cfg.code_type, n_info, ...
            cfg.interleave, upper(cfg.waveform));
    end
    t_start = tic;

    for idx = 1:num_EbNo
        EbNo_dB = EbNo_range(idx);
        [noise_strong, noise_weak] = link_noise_power(cfg, EbNo_dB);

        mc = 0;
        raw_done = ~ofdm_wave;
        coded_on = true;
        while mc < max_mc
            mc = mc + 1;
            info.noma_u1 = randi([0 1], n_info, ns);
            info.noma_u2 = randi([0 1], n_info, ns);
            info.oma_u1 = randi([0 1], n_info, ns);
            info.oma_u2 = randi([0 1], n_info, ns);

            %% ---- NOMA Pipeline (coded bits; raw BER measured on them) ----
            % cw_to_stream lays the codewords out one per symbol, or spread
            % over the frame (cfg.interleave = 'frame'); pa_grid passes the
            % OFDM symbols through the power amplifier (identity if ideal).
            cb_u1 = cw_to_stream(channel_encode(info.noma_u1, cfg), cfg);
            cb_u2 = cw_to_stream(channel_encode(info.noma_u2, cfg), cfg);
            [~, tx_grid, bits_u1, bits_u2] = phase1_waveform(cfg, cb_u1, cb_u2);
            [rx.noma_u1, rx.noma_u2, h_u1, h_u2, rlz] = phase2_a2g_channel(pa_grid(cfg, tx_grid), cfg, EbNo_dB);
            if ofdm_wave
                [fber_u1(idx, mc), fber_u2(idx, mc)] = ...
                    phase3_sic_decoder(rx.noma_u1, rx.noma_u2, bits_u1, bits_u2, cfg);
            end

            %% ---- Ergodic achievable rates on this frame's channels ----
            % Per-subcarrier SNR, unit-power symbols: one value per symbol in
            % flat fading, one per data subcarrier and symbol with multipath.
            g1 = abs(h_rows(h_u1, cfg.data_indices)).^2 / noise_strong;
            g2 = abs(h_rows(h_u2, cfg.data_indices)).^2 / noise_weak;
            % U2's message must be decodable at U2 and, for SIC, at U1.
            r2 = min(log2(1 + a2*g2 ./ (a1*g2 + 1)), log2(1 + a2*g1 ./ (a1*g1 + 1)));
            % U1 after imperfect SIC: residual power xi*a2 acts as interference.
            r1 = log2(1 + a1*g1 ./ (cfg.xi*a2*g1 + 1));
            rate_u1_noma(idx) = rate_u1_noma(idx) + mean(r1(:));
            rate_u2_noma(idx) = rate_u2_noma(idx) + mean(r2(:));
            rate_u1_oma(idx) = rate_u1_oma(idx) + 0.5 * mean(log2(1 + g1(:)));
            rate_u2_oma(idx) = rate_u2_oma(idx) + 0.5 * mean(log2(1 + g2(:)));

            %% ---- OMA Baseline (OFDMA with orthogonal subcarrier split) ----
            bits_u1_oma = cw_to_stream(channel_encode(info.oma_u1, cfg), cfg);
            bits_u2_oma = cw_to_stream(channel_encode(info.oma_u2, cfg), cfg);
            oma_grid = zeros(cfg.N_fft, ns);
            oma_grid(cfg.oma_sc_u1, :) = waveform_precode(cfg, ...
                reshape(qam_modulate(bits_u1_oma, cfg.mod_order_oma), half_sc, ns));
            oma_grid(cfg.oma_sc_u2, :) = waveform_precode(cfg, ...
                reshape(qam_modulate(bits_u2_oma, cfg.mod_order_oma), half_sc, ns));
            oma_grid(cfg.pilot_indices, :) = cfg.pilot_sequence;

            % Same fading and noise draws as the NOMA frame.
            [rx.oma_u1, rx.oma_u2] = phase2_a2g_channel(pa_grid(cfg, oma_grid), cfg, EbNo_dB, rlz);

            if ofdm_wave
                [~, ~, grid_oma_u1] = ofdm_demod_ls(rx.oma_u1, cfg);
                bits_hat = qam_demodulate(reshape(grid_oma_u1(cfg.oma_sc_u1, :), [], 1), cfg.mod_order_oma);
                fber_u1_oma(idx, mc) = sum(bits_u1_oma ~= bits_hat) / num_bits_oma;
                [~, ~, grid_oma_u2] = ofdm_demod_ls(rx.oma_u2, cfg);
                bits_hat = qam_demodulate(reshape(grid_oma_u2(cfg.oma_sc_u2, :), [], 1), cfg.mod_order_oma);
                fber_u2_oma(idx, mc) = sum(bits_u2_oma ~= bits_hat) / num_bits_oma;
            end

            %% ---- Channel decoding ----
            if coded_on
                [blk, bit] = coded_receivers(rx, info, noise_strong, noise_weak, cfg);
                fbler(idx, mc, :) = blk / ns;
                fcber(idx, mc, :) = bit / (n_info * ns);
                coded_frames(idx) = mc;
                if mc >= max_coded
                    coded_on = false;
                elseif mc >= num_mc && mod(mc - num_mc, cfg.mc_check_every) == 0
                    B = reshape(fbler(idx, 1:mc, :), mc, 4).';
                    m = mean(B, 2);
                    coded_on = ~all(m > 0 & 1.96 * std(B, 0, 2) / sqrt(mc) <= cfg.ber_ci_rel_target * m);
                end
            end

            if ~raw_done && mc >= num_mc && mod(mc - num_mc, cfg.mc_check_every) == 0
                F = [fber_u1(idx, 1:mc); fber_u2(idx, 1:mc); ...
                     fber_u1_oma(idx, 1:mc); fber_u2_oma(idx, 1:mc)];
                m = mean(F, 2);
                raw_done = all(m > 0 & 1.96 * std(F, 0, 2) / sqrt(mc) <= cfg.ber_ci_rel_target * m);
            end
            if raw_done && ~coded_on
                break;
            end
        end
        frames_used(idx) = mc;

        nc = coded_frames(idx);
        bl = reshape(mean(fbler(idx, 1:nc, :), 2), 1, 4);
        if ~quiet
            fprintf(['  Eb/No = %2d dB | raw BER NOMA %.2e / %.2e, OMA %.2e / %.2e | ' ...
                     'BLER NOMA %.2e / %.2e, OMA %.2e / %.2e | %d frames (%d decoded)\n'], EbNo_dB, ...
                mean(fber_u1(idx, 1:mc)), mean(fber_u2(idx, 1:mc)), ...
                mean(fber_u1_oma(idx, 1:mc)), mean(fber_u2_oma(idx, 1:mc)), bl, mc, nc);
            if idx == 1
                fprintf('  (first point: %.1f s for %d frames; high-SNR points may run up to %d)\n', ...
                    toc(t_start), mc, max_mc);
            end
        end
    end

    ci = @(F) 1.96 * std(F, 0, 2, 'omitnan') ./ sqrt(frames_used);
    res.EbNo = EbNo_range;
    res.frames_used = frames_used;
    % Zero-error points (NOMA and OMA carry equal bits per frame): 1/N is
    % where they are plotted; the 95% upper bounds are separate fields.
    res.ber_bits = frames_used * cfg.num_data_sc * ns * log2(cfg.mod_order_user1);
    res.ber_plot_floor = 1 ./ res.ber_bits;
    res.ber_ub_indep = zero_error_bound(res.ber_bits);
    res.ber_ub_frame = zero_error_bound(frames_used);
    res.ber_u1_noma = mean(fber_u1, 2, 'omitnan');
    res.ber_u2_noma = mean(fber_u2, 2, 'omitnan');
    res.ber_u1_oma = mean(fber_u1_oma, 2, 'omitnan');
    res.ber_u2_oma = mean(fber_u2_oma, 2, 'omitnan');
    res.ber_ci_u1_noma = ci(fber_u1);
    res.ber_ci_u2_noma = ci(fber_u2);
    res.ber_ci_u1_oma = ci(fber_u1_oma);
    res.ber_ci_u2_oma = ci(fber_u2_oma);

    % Coded results: columns [NOMA strong, NOMA weak, OMA strong, OMA weak]
    res.coded_links = {'NOMA strong', 'NOMA weak', 'OMA strong', 'OMA weak'};
    res.coded_frames = coded_frames;
    res.bler = reshape(mean(fbler, 2, 'omitnan'), num_EbNo, 4);
    res.bler_ci = 1.96 * reshape(std(fbler, 0, 2, 'omitnan'), num_EbNo, 4) ./ sqrt(coded_frames);
    res.bler_codewords = coded_frames * ns;
    res.bler_plot_floor = 1 ./ res.bler_codewords;
    res.bler_ub_indep = zero_error_bound(res.bler_codewords);
    res.bler_ub_frame = zero_error_bound(coded_frames);
    % Per-frame BLER [num_EbNo x coded frames x 4] (NaN beyond a point's
    % decoded frames). NOMA and OMA share each frame's fading and noise, so
    % these pair frame by frame (headline_uncertainty).
    res.bler_frames = fbler;
    res.coded_ber = reshape(mean(fcber, 2, 'omitnan'), num_EbNo, 4);
    out = link_outage(cfg, EbNo_range);
    res.outage = [out.noma_u1, out.noma_u2, out.oma_u1, out.oma_u2];
    res.outage_rate = out.R;
    if cfg.delay_spread_ns > 0
        res.outage(:) = NaN;   % the closed form assumes one fade per codeword
    end

    res.rate_u1_noma = rate_u1_noma ./ frames_used;
    res.rate_u2_noma = rate_u2_noma ./ frames_used;
    res.rate_u1_oma = rate_u1_oma ./ frames_used;
    res.rate_u2_oma = rate_u2_oma ./ frames_used;
    res.sumrate_noma = res.rate_u1_noma + res.rate_u2_noma;
    res.sumrate_oma = res.rate_u1_oma + res.rate_u2_oma;

    % Imperfect SIC caps the strong user, so the NOMA advantage exists only
    % over a finite SNR window. Report that window, not a single-point gain.
    win = EbNo_range(res.sumrate_noma > res.sumrate_oma);
    if ~quiet
        if isempty(win)
            fprintf('  NOTE: NOMA ergodic sum-rate does not exceed OMA anywhere in the sweep.\n');
        else
            fprintf('  NOMA ergodic sum-rate exceeds OMA over Eb/No = %g to %g dB.\n', min(win), max(win));
        end
        fprintf('Phase V (communications) complete (%.1f min).\n', toc(t_start) / 60);
    end
end

