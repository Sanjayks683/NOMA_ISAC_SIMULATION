function dashboard_visualizer(cfg, res, vis)
% DASHBOARD_VISUALIZER Generates the dashboard figures for 6G NOMA-ISAC results
%
%   dashboard_visualizer(cfg, res, vis)
%     res - struct returned by phase5_benchmarking
%     vis - struct from main_simulation's illustrative frame, with fields
%           rd_map, cfar_det, r_axis, v_axis, det_ranges, det_vels,
%           tx_grid, rx_grid_noisy, EbNo_vis
%
%   Figure 1 (communications): BER with 95% confidence intervals and the
%   exact analytic BER, ergodic sum-rate, constellation with EVM, per-user
%   ergodic rates. A dotted line marks the Eb/No that cfg.P_tx_dBm gives the
%   strong user.
%   Figure 2 (sensing): range-Doppler heatmap over all range gates, ground
%   localisation errors (array), P_d against range for every transmit power
%   and RCS, range and velocity RMSE against range at the configured power
%   with the Cramer-Rao bound, and the scenario summary.
%   Figure 3: rate regions and gains of NOMA and RSMA over optimised OMA.
%   Figure 4: coded block error rate and exact outage.

    EbNo = res.EbNo(:).';
    num_tgt = cfg.num_targets;
    op = res.op;
    op_label = sprintf('%.0f dBm', cfg.P_tx_dBm);

    % Target markers on the heatmap: bright colours that stay legible over the
    % jet colormap, cycling so that more than three targets does not index
    % past the end. Line plots use the standard 'lines' order instead.
    bright = [1 1 1; 1 1 0; 0 1 1; 1 0 1; 1 0.5 0];
    tgt_colors = bright(mod(0:num_tgt-1, size(bright,1)) + 1, :);
    if isfield(cfg, 'target_labels') && numel(cfg.target_labels) >= num_tgt
        tgt_labels = cfg.target_labels(1:num_tgt);
    else
        tgt_labels = arrayfun(@(k) sprintf('Target %d', k), 1:num_tgt, ...
            'UniformOutput', false);
    end

    %% ============================================================
    %  Figure 1: Telecommunications Performance Dashboard
    %  ============================================================
    fig = figure('Name', '6G NOMA-ISAC: Telecommunications Dashboard', ...
           'Position', [50, 50, 1400, 900], 'Color', 'w');
    force_light_theme(fig);

    % --- Panel 1: BER with frame-level 95% confidence intervals ---
    subplot(2, 2, 1); hold on;
    hb = gobjects(1, 5);
    hb(1) = ber_line(EbNo, res.ber_u1_noma, res.ber_ci_u1_noma, 'b-o', true, res.ber_plot_floor);
    hb(2) = ber_line(EbNo, res.ber_u2_noma, res.ber_ci_u2_noma, 'r-s', true, res.ber_plot_floor);
    hb(3) = ber_line(EbNo, res.ber_u1_oma,  res.ber_ci_u1_oma,  'b--^', false, res.ber_plot_floor);
    hb(4) = ber_line(EbNo, res.ber_u2_oma,  res.ber_ci_u2_oma,  'r--v', false, res.ber_plot_floor);
    % Exact analytic BER (analytic_ber): thin black lines under the markers
    an_names = {};
    if isfield(res, 'analytic')
        an = res.analytic;
        plot(EbNo, an.noma_u1, 'k-', EbNo, an.noma_u2, 'k-', EbNo, an.oma_u1, 'k-', EbNo, an.oma_u2, 'k-', ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
        hb(5) = plot(NaN, NaN, 'k-', 'LineWidth', 0.8);
        an_names = {'Exact analytic BER (Rician, perfect CSI)'};
    end
    set(gca, 'YScale', 'log');
    grid on; box on;
    xlabel('E_b/N_0 (dB)', 'FontSize', 12); ylabel('Bit Error Rate (BER)', 'FontSize', 12);
    title('BER Performance: NOMA vs OMA', 'FontSize', 14, 'FontWeight', 'bold');
    % Spell out the constellations: the two schemes carry equal payload only
    % because OMA runs a denser constellation on half the subcarriers.
    legend(hb(isgraphics(hb)), [{sprintf('NOMA Strong User (%d-QAM, SIC \\xi=%.2f)', cfg.mod_order_user1, cfg.xi), ...
           sprintf('NOMA Weak User (%d-QAM, direct)', cfg.mod_order_user2), ...
           sprintf('OMA Strong User (%d-QAM, half BW)', cfg.mod_order_oma), ...
           sprintf('OMA Weak User (%d-QAM, half BW)', cfg.mod_order_oma)}, an_names], ...
           'Location', 'southwest', 'FontSize', 9);
    all_ber = [res.ber_u1_noma(:); res.ber_u2_noma(:); res.ber_u1_oma(:); res.ber_u2_oma(:)];
    lo = min([all_ber(all_ber > 0); res.ber_plot_floor(:)]);
    ylim([10^floor(log10(lo)) 1]);
    xlim([min(EbNo) - 1, max(EbNo) + 1]);
    xline(op.EbNo_dB, 'k:', op_label, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    % Sits just above the legend, where the curves never reach.
    text(0.03, 0.37, sprintf('Bars: frame-level 95%% CI, %d-%d frames/point; hollow \\nabla: no errors, drawn at 1/N', ...
        min(res.frames_used), max(res.frames_used)), ...
        'Units', 'normalized', 'FontSize', 8, 'Color', [0.35 0.35 0.35]);
    set(gca, 'FontSize', 11);

    % --- Panel 2: Ergodic Sum-Rate ---
    subplot(2, 2, 2);
    plot(EbNo, res.sumrate_noma, 'g-^', 'LineWidth', 2.5, 'MarkerSize', 7, 'MarkerFaceColor', [0.2 0.8 0.2]); hold on;
    plot(EbNo, res.sumrate_oma,  'k--d', 'LineWidth', 2, 'MarkerSize', 7, 'MarkerFaceColor', [0.5 0.5 0.5]);
    grid on;
    xlabel('E_b/N_0 (dB)', 'FontSize', 12); ylabel('Gaussian sum rate (bit/data RE)', 'FontSize', 12);
    title('Ergodic Sum-Rate on Simulated Channels', 'FontSize', 14, 'FontWeight', 'bold');
    legend('NOMA (imperfect SIC)', 'OMA (OFDMA)', 'Location', 'northwest', 'FontSize', 10);
    % Shade the region where NOMA actually wins. Imperfect SIC caps the strong
    % user at log2(1 + a1/(xi*a2)), so the advantage is a window, not a trend.
    win = EbNo(res.sumrate_noma(:).' > res.sumrate_oma(:).');
    if ~isempty(win)
        yl = ylim;
        patch([min(win) max(win) max(win) min(win)], [yl(1) yl(1) yl(2) yl(2)], ...
            [0.2 0.8 0.2], 'FaceAlpha', 0.08, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
        ylim(yl);
        text(mean([min(win) max(win)]), yl(1) + 0.06*diff(yl), ...
            sprintf('NOMA gain: %g-%g dB', min(win), max(win)), ...
            'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', [0.1 0.45 0.1]);
    end
    xline(op.EbNo_dB, 'k:', op_label, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    set(gca, 'FontSize', 11);

    % --- Panel 3: Constellation Diagram with EVM ---
    subplot(2, 2, 3);
    tx_data = vis.tx_grid(cfg.data_indices, :);
    rx_data = vis.rx_grid_noisy(cfg.data_indices, :);
    scatter(real(rx_data(:)), imag(rx_data(:)), 4, [0.3 0.5 1], 'filled', 'MarkerFaceAlpha', 0.3); hold on;
    scatter(real(tx_data(:)), imag(tx_data(:)), 30, 'r', 'x', 'LineWidth', 1.5);
    grid on; axis equal;
    xlabel('In-Phase (I)', 'FontSize', 12); ylabel('Quadrature (Q)', 'FontSize', 12);
    title(sprintf('Constellation at %s (E_b/N_0 %.1f dB)', op_label, vis.EbNo_vis), ...
        'FontSize', 14, 'FontWeight', 'bold');
    legend('Received (Noisy)', 'Ideal Reference', 'FontSize', 9, 'Location', 'northeast');
    error_vec = rx_data(:) - tx_data(:);
    evm_rms = sqrt(mean(abs(error_vec).^2) / mean(abs(tx_data(:)).^2)) * 100;
    text(0.05, 0.95, sprintf('EVM_{RMS} = %.2f%%', evm_rms), ...
         'Units', 'normalized', 'FontSize', 11, 'FontWeight', 'bold', ...
         'BackgroundColor', 'w', 'EdgeColor', 'k');
    set(gca, 'FontSize', 11);

    % --- Panel 4: Per-user ergodic rates ---
    subplot(2, 2, 4); hold on;
    plot(EbNo, res.rate_u1_noma, 'b-o', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
    plot(EbNo, res.rate_u2_noma, 'r-s', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
    plot(EbNo, res.rate_u1_oma,  'b--^', 'LineWidth', 1.5, 'MarkerSize', 6);
    plot(EbNo, res.rate_u2_oma,  'r--v', 'LineWidth', 1.5, 'MarkerSize', 6);
    grid on; box on;
    xlabel('E_b/N_0 (dB)', 'FontSize', 12); ylabel('Gaussian rate (bit/data RE)', 'FontSize', 12);
    title('Per-User Ergodic Rates', 'FontSize', 14, 'FontWeight', 'bold');
    legend('NOMA Strong User', 'NOMA Weak User', 'OMA Strong User', 'OMA Weak User', ...
        'Location', 'northwest', 'FontSize', 9);
    xline(op.EbNo_dB, 'k:', op_label, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    set(gca, 'FontSize', 11);

    sgtitle('6G NOMA-ISAC System: Telecommunications Performance', 'FontSize', 16, 'FontWeight', 'bold');

    %% ============================================================
    %  Figure 2: Sensing / Radar Dashboard
    %  ============================================================
    fig = figure('Name', '6G NOMA-ISAC: Sensing Dashboard', ...
           'Position', [60, 40, 1600, 900], 'Color', 'w');
    force_light_theme(fig);

    % --- Panel 1: 2D Range-Doppler Heatmap ---
    subplot(2, 3, 1);
    rd_dB = 10*log10(vis.rd_map / max(vis.rd_map(:)) + eps);
    imagesc(vis.v_axis, vis.r_axis, rd_dB);
    axis xy; colormap(gca, 'jet'); cb = colorbar;
    cb.Label.String = 'Normalized Power (dB)';
    cb.Label.FontSize = 11;
    % clim was introduced in R2022a; caxis keeps older releases working.
    try clim([-40 0]); catch, caxis([-40 0]); end %#ok<CAXIS>
    xlabel('Velocity (m/s)', 'FontSize', 12); ylabel('Range (m)', 'FontSize', 12);
    % Only +-max_target_speed survives the velocity blanking in phase4, so the
    % 418 m/s unambiguous span would just squeeze the targets into one column.
    xlim(cfg.max_target_speed * [-1 1]);
    ylim([0, cfg.sense_range_limit]);
    if cfg.num_rx > 1
        title(sprintf('Range-Doppler Map at %s (max over %d beams)', op_label, numel(cfg.beam_u)), ...
            'FontSize', 13, 'FontWeight', 'bold');
    else
        title(sprintf('Range-Doppler Map at %s', op_label), 'FontSize', 14, 'FontWeight', 'bold');
    end
    hold on;
    leg_handles = gobjects(1, num_tgt);
    for t = 1:num_tgt
        leg_handles(t) = plot(cfg.targets(t).v_radial, cfg.targets(t).target_range, 'o', ...
            'MarkerSize', 14, 'LineWidth', 2.5, 'Color', tgt_colors(t, :), ...
            'MarkerFaceColor', 'none');
    end
    if ~isempty(vis.det_ranges)
        h_det = plot(vis.det_vels, vis.det_ranges, 'w+', 'MarkerSize', 12, 'LineWidth', 2.5);
        legend([leg_handles, h_det], [tgt_labels, {'CFAR Detections'}], ...
            'Location', 'northeast', 'FontSize', 9, 'TextColor', 'w', 'Color', [0.15 0.15 0.15]);
    else
        legend(leg_handles, tgt_labels, ...
            'Location', 'northeast', 'FontSize', 9, 'TextColor', 'w', 'Color', [0.15 0.15 0.15]);
    end
    % Range-gate boundaries: each gate's FFT window is N_cp samples later
    for g = 1:cfg.num_range_gates - 1
        yline(g * cfg.sense_range_limit / cfg.num_range_gates, 'w--', sprintf('gate %d', g + 1), ...
            'HandleVisibility', 'off', 'LabelHorizontalAlignment', 'left');
    end
    set(gca, 'FontSize', 11);

    % --- Panel 2: Ground localisation errors (array) or CFAR map ---
    subplot(2, 3, 2);
    if cfg.num_rx > 1 && isfield(res.scen, 'est_xy')
        hold on;
        pos = [cfg.targets.pos];
        loc_colors = lines(num_tgt);
        hl = gobjects(1, num_tgt);
        th = linspace(0, 2*pi, 100);
        for t = 1:num_tgt
            e = 100 * (squeeze(res.scen.est_xy(:, t, :)) - pos(1:2, t));
            hl(t) = plot(e(1, :), e(2, :), '.', 'Color', loc_colors(t, :), 'MarkerSize', 8);
            r = 100 * res.scen.crb_pos(t);
            plot(r * cos(th), r * sin(th), '--', 'Color', loc_colors(t, :), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        axis equal; grid on; box on;
        lim = 100 * 3 * max(res.scen.rmse_pos);
        if isfinite(lim) && lim > 0
            xlim([-lim lim]); ylim([-lim lim]);
        end
        xlabel('East error (cm)', 'FontSize', 12); ylabel('North error (cm)', 'FontSize', 12);
        title(sprintf('Ground Localisation, %d frames', res.scen.frames), 'FontSize', 14, 'FontWeight', 'bold');
        legend(hl, cellfun(@(n, v) sprintf('%s: %.1f cm RMS', n, v), tgt_labels, ...
            num2cell(100 * res.scen.rmse_pos), 'UniformOutput', false), 'Location', 'southwest', 'FontSize', 9);
        text(0.02, 0.97, 'dashed: CRB radius', 'Units', 'normalized', 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
    else
        imagesc(vis.v_axis, vis.r_axis, double(vis.cfar_det));
        axis xy; colormap(gca, [0 0 0; 0 1 0]); % Black background, green for detections
        try clim([0 1]); catch, caxis([0 1]); end %#ok<CAXIS>
        xlabel('Velocity (m/s)', 'FontSize', 12); ylabel('Range (m)', 'FontSize', 12);
        xlim(cfg.max_target_speed * [-1 1]);
        title('2D CA-CFAR Threshold Crossings', 'FontSize', 14, 'FontWeight', 'bold');
        hold on;
        h2 = plot([cfg.targets.v_radial], [cfg.targets.target_range], 'ro', ...
            'MarkerSize', 14, 'LineWidth', 2.5, 'LineStyle', 'none');
        legend(h2, {'Ground Truth Targets'}, 'Location', 'northeast', 'FontSize', 10);
    end
    set(gca, 'FontSize', 11);

    % --- Panel 3: P_d against range, every power (line style) and RCS (colour) ---
    sw = res.sweep;
    rcs_colors = lines(max(numel(sw.rcs), 3));
    styles = {':', '--', '-', '-.'};
    [~, order] = sort(sw.ptx_dBm);
    style_of = cell(1, numel(sw.ptx_dBm));
    style_of(order) = styles(mod(0:numel(order)-1, numel(styles)) + 1);
    subplot(2, 3, 3); hold on;
    for ip = 1:numel(sw.ptx_dBm)
        for is = 1:numel(sw.rcs)
            plot(sw.range_m, sw.Pd(:, ip, is), style_of{ip}, 'Color', rcs_colors(is, :), ...
                'LineWidth', 1.8, 'HandleVisibility', 'off');
        end
    end
    % Legend: colour = RCS, line style = transmit power
    for is = 1:numel(sw.rcs)
        plot(NaN, NaN, '-', 'Color', rcs_colors(is, :), 'LineWidth', 2, ...
            'DisplayName', sprintf('RCS %.1f m^2', sw.rcs(is)));
    end
    for ip = 1:numel(sw.ptx_dBm)
        plot(NaN, NaN, style_of{ip}, 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%.0f dBm', sw.ptx_dBm(ip)));
    end
    yline(0.9, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    grid on; box on; ylim([0 1.05]); xlim([min(sw.range_m) max(sw.range_m)]);
    xlabel('Slant Range (m)', 'FontSize', 12); ylabel('P_d', 'FontSize', 12);
    title('Detection Probability vs Range', 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'southwest', 'FontSize', 8, 'NumColumns', 2);
    set(gca, 'FontSize', 11);

    % --- Panels 4-5: RMSE against range at the configured power, with the CRB ---
    [~, ip_nom] = min(abs(sw.ptx_dBm - cfg.P_tx_dBm));
    show = squeeze(sw.Pd(:, ip_nom, :)) >= cfg.rmse_min_pd;
    rmse_panel(4, sw.range_m, 100 * squeeze(sw.rmse_range(:, ip_nom, :)), ...
        100 * squeeze(sw.crb_range(:, ip_nom, :)), show, rcs_colors, sw.rcs, ...
        'Range RMSE (cm)', sprintf('Range Accuracy at %s', op_label));
    rmse_panel(5, sw.range_m, squeeze(sw.rmse_vel(:, ip_nom, :)), ...
        squeeze(sw.crb_vel(:, ip_nom, :)), show, rcs_colors, sw.rcs, ...
        'Velocity RMSE (m/s)', sprintf('Velocity Accuracy at %s', op_label));

    % --- Panel 6: Scenario summary ---
    subplot(2, 3, 6); axis off;
    s = res.scen;
    lines_txt = {sprintf('\\bfScenario at %s\\rm (%d frames)', op_label, cfg.num_monte_carlo), ''};
    for t = 1:num_tgt
        if s.Pd(t) >= cfg.rmse_min_pd
            lines_txt{end+1} = sprintf('%s: P_d %.2f, R %.1f cm (CRB %.1f), v %.3f m/s (CRB %.3f)', ...
                tgt_labels{t}, s.Pd(t), 100 * s.rmse_range(t), 100 * s.crb_range(t), ...
                s.rmse_vel(t), s.crb_vel(t)); %#ok<AGROW>
        else
            lines_txt{end+1} = sprintf('%s: P_d %.2f', tgt_labels{t}, s.Pd(t)); %#ok<AGROW>
        end
        if cfg.num_rx > 1 && s.Pd(t) >= cfg.rmse_min_pd
            lines_txt{end+1} = sprintf('   angle u %.1e (CRB %.1e), position %.1f cm (CRB %.1f)', ...
                s.rmse_u(t), s.crb_u(t), 100 * s.rmse_pos(t), 100 * s.crb_pos(t)); %#ok<AGROW>
        end
        lines_txt{end+1} = sprintf('   echo SNR %.1f dB/RE/element, %.1f dB integrated', ...
            s.snr_re_dB(t), s.snr_int_dB(t)); %#ok<AGROW>
    end
    lines_txt{end+1} = '';
    lines_txt{end+1} = sprintf('False targets: %.3f per frame', s.false_per_frame);
    lines_txt{end+1} = sprintf('Tx sector %.1f dBi, Rx %d x %.1f dBi, NF %.0f dB, losses %.0f dB', ...
        cfg.G_tx_dBi, cfg.num_rx, cfg.G_rx_dBi, cfg.NF_radar_dB, cfg.L_sys_dB);
    lines_txt{end+1} = sprintf('Rescue Team link: E_b/N_0 %.1f dB at %s', op.EbNo_dB, op_label);
    text(0, 1, lines_txt, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontSize', 10, 'Interpreter', 'tex');

    sgtitle('6G NOMA-ISAC System: Integrated Sensing Performance', 'FontSize', 16, 'FontWeight', 'bold');

    %% ============================================================
    %  Figure 3: NOMA vs OMA with both schemes optimised
    %  ============================================================
    st = res.rate_study;
    fig = figure('Name', '6G NOMA-ISAC: NOMA vs Optimised OMA', ...
           'Position', [80, 80, 1400, 560], 'Color', 'w');
    force_light_theme(fig);
    [~, ip_nom] = min(abs(st.ptx_dBm - cfg.P_tx_dBm));
    xi_colors = parula(numel(st.xi) + 1);

    % --- Panel 1: rate regions at the configured transmit power ---
    subplot(1, 2, 1); hold on;
    reg = st.region{ip_nom};
    h_oma = plot(reg.r2_grid, reg.r1_oma, 'k-', 'LineWidth', 2.5);
    h_noma = gobjects(1, numel(st.xi));
    for ix = 1:numel(st.xi)
        h_noma(ix) = plot(reg.r2_grid, reg.r1_noma(ix, :), '--', 'Color', xi_colors(ix, :), 'LineWidth', 1.8);
    end
    h_rs = gobjects(1, 0);
    rs_name = {};
    ix_nom = find(abs(st.xi - cfg.xi) < 1e-12, 1);
    if isfield(reg, 'r1_rsma') && ~isempty(ix_nom)
        h_rs = plot(reg.r2_grid, reg.r1_rsma(ix_nom, :), 'k:', 'LineWidth', 2.5);
        rs_name = {sprintf('RSMA, \\xi = %g', cfg.xi)};
    end
    fx = st.fixed{ip_nom};
    h_fn = plot(fx.noma(1), fx.noma(2), 'p', 'MarkerSize', 14, 'MarkerFaceColor', [0.85 0.2 0.2], 'Color', 'k');
    h_fo = plot(fx.oma(1), fx.oma(2), 's', 'MarkerSize', 11, 'MarkerFaceColor', [0.5 0.5 0.5], 'Color', 'k');
    grid on; box on;
    xlabel('Survivor rate R_2 (bit/data RE)', 'FontSize', 12);
    ylabel('Rescue Team rate R_1 (bit/data RE)', 'FontSize', 12);
    title(sprintf('Rate Regions at %.0f dBm (E_b/N_0 %.1f dB)', st.ptx_dBm(ip_nom), st.EbNo_dB(ip_nom)), ...
        'FontSize', 14, 'FontWeight', 'bold');
    names = [{'OMA, power and bandwidth optimised'}, ...
             arrayfun(@(x) sprintf('NOMA, \\xi = %g', x), st.xi, 'UniformOutput', false), ...
             {sprintf('Simulated NOMA (\\alpha_1 = %.2f, \\xi = %g)', cfg.alpha1, cfg.xi), ...
              'Simulated OMA (equal split)'}];
    legend([h_oma, h_noma, h_rs, h_fn, h_fo], [names(1:end-2), rs_name, names(end-1:end)], ...
        'Location', 'southwest', 'FontSize', 9);
    set(gca, 'FontSize', 11);

    % --- Panel 2: NOMA gain at a guaranteed Survivor rate ---
    subplot(1, 2, 2); hold on;
    [~, it] = min(abs(st.R2_targets - 1));
    pw_colors = lines(numel(st.ptx_dBm));
    for ip = 1:numel(st.ptx_dBm)
        plot(1:numel(st.xi), 100 * st.gain(:, ip, it), '-o', 'Color', pw_colors(ip, :), ...
            'LineWidth', 2, 'MarkerSize', 7, 'MarkerFaceColor', pw_colors(ip, :), ...
            'DisplayName', sprintf('%.0f dBm (E_b/N_0 %.1f dB)', st.ptx_dBm(ip), st.EbNo_dB(ip)));
    end
    if isfield(st, 'gain_rsma')
        for ip = 1:numel(st.ptx_dBm)
            plot(1:numel(st.xi), 100 * st.gain_rsma(:, ip, it), '--', 'Color', pw_colors(ip, :), ...
                'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        plot(NaN, NaN, 'k--', 'LineWidth', 1.2, 'DisplayName', 'RSMA (dashed): same as NOMA');
    end
    yline(0, 'k-', 'HandleVisibility', 'off');
    set(gca, 'XTick', 1:numel(st.xi), 'XTickLabel', arrayfun(@(x) sprintf('%g', x), st.xi, 'UniformOutput', false));
    grid on; box on;
    xlabel('SIC residual factor \xi', 'FontSize', 12);
    ylabel('Rescue Team rate gain, NOMA vs OMA (%)', 'FontSize', 12);
    title(sprintf('Best NOMA / RSMA vs Best OMA at R_2 = %g bit/s/Hz', st.R2_targets(it)), ...
        'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'northeast', 'FontSize', 9);
    set(gca, 'FontSize', 11);

    sgtitle('NOMA and RSMA vs OMA with All Schemes Optimised', 'FontSize', 16, 'FontWeight', 'bold');

    %% ============================================================
    %  Figure 4: Coded link reliability (BLER and outage)
    %  ============================================================
    fig = figure('Name', '6G NOMA-ISAC: Coded Link Reliability', ...
                 'Position', [100, 100, 1400, 560], 'Color', 'w');
    force_light_theme(fig);
    users = {'Rescue Team (strong user)', 'Survivor (weak user)'};
    for u = 1:2
        subplot(1, 2, u); hold on;
        cols = [u, u + 2];               % NOMA column, OMA column
        styles = {'b-o', 'k-^'};
        ostyles = {'b--', 'k--'};
        names = {'NOMA', 'OMA'};
        h = gobjects(1, 4);
        for k = 1:2
            c = cols(k);
            h(2*k-1) = ber_line(EbNo, res.bler(:, c), res.bler_ci(:, c), styles{k}, true, res.bler_plot_floor);
            h(2*k) = plot(EbNo, res.outage(:, c), ostyles{k}, 'LineWidth', 1.5);
        end
        set(gca, 'YScale', 'log');
        grid on; box on;
        all_v = [res.bler(:, cols); res.outage(:, cols)];
        ylim([10^floor(log10(max(min(all_v(all_v > 0)), 1e-9))) 1]);
        xlim([min(EbNo) - 1, max(EbNo) + 1]);
        xline(op.EbNo_dB, 'k:', op_label, 'LineWidth', 1.2, 'HandleVisibility', 'off');
        xlabel('E_b/N_0 (dB)', 'FontSize', 12);
        ylabel('Block error rate / outage probability', 'FontSize', 12);
        title(users{u}, 'FontSize', 14, 'FontWeight', 'bold');
        legend(h, {sprintf('%s coded BLER', names{1}), sprintf('%s outage (exact)', names{1}), ...
                   sprintf('%s coded BLER', names{2}), sprintf('%s outage (exact)', names{2})}, ...
            'Location', 'southwest', 'FontSize', 9);
        set(gca, 'FontSize', 11);
    end
    sgtitle(sprintf(['Coded Link Reliability: rate-1/2 K=%d convolutional code, one codeword ' ...
        'per OFDM symbol (%.2f information bits/data RE per user)'], cfg.code_constraint, res.outage_rate), ...
        'FontSize', 15, 'FontWeight', 'bold');

    fprintf('Dashboard visualization complete. Four figures generated.\n');
end

function h = ber_line(x, y, ci, style, filled, floor_val)
% BER_LINE BER curve with confidence-interval whiskers on a log axis. Points
%   with no errors cannot be drawn on a log axis; they are marked with a
%   hollow downward triangle at 1/N (N bits or codewords at that point), a
%   plotting position only. Their 95% upper bounds are in the results
%   (zero_error_bound) and lie above it.
    y = y(:).';
    ci = ci(:).';
    floor_val = floor_val(:).';
    zero_pts = y <= 0;
    y(zero_pts) = NaN;
    neg = min(ci, 0.9 * y);    % keep the lower whisker above zero
    h = errorbar(x, y, neg, ci, style, 'LineWidth', 1.8, 'MarkerSize', 6, 'CapSize', 3);
    if filled
        set(h, 'MarkerFaceColor', get(h, 'Color'));
    end
    if any(zero_pts)
        plot(x(zero_pts), floor_val(zero_pts), 'v', 'Color', get(h, 'Color'), ...
            'MarkerSize', 8, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
end

function rmse_panel(pos, x, rmse, crb, show, colors, rcs, ylab, ttl)
% RMSE_PANEL Measured RMSE (solid, markers) and CRB (dashed) per RCS class.
    subplot(2, 3, pos); hold on;
    n = size(rmse, 2);
    handles = gobjects(1, 2 * n);
    names = cell(1, 2 * n);
    for k = 1:n
        r = rmse(:, k);
        r(~show(:, k)) = NaN;
        handles(2*k-1) = plot(x, r, '-o', 'Color', colors(k, :), 'LineWidth', 2, ...
            'MarkerSize', 5, 'MarkerFaceColor', colors(k, :));
        handles(2*k) = plot(x, crb(:, k), '--', 'Color', colors(k, :), 'LineWidth', 1.3);
        names{2*k-1} = sprintf('%.1f m^2 RMSE', rcs(k));
        names{2*k} = sprintf('%.1f m^2 CRB', rcs(k));
    end
    set(gca, 'YScale', 'log');
    grid on; box on;
    xlabel('Slant Range (m)', 'FontSize', 12); ylabel(ylab, 'FontSize', 12);
    title(ttl, 'FontSize', 14, 'FontWeight', 'bold');
    legend(handles, names, 'Location', 'best', 'FontSize', 8, 'NumColumns', 2);
    set(gca, 'FontSize', 11);
end

function force_light_theme(fig)
% FORCE_LIGHT_THEME Recent MATLAB releases can draw figures in a dark theme,
%   which leaves this white-page dashboard with grey-on-white labels. theme()
%   exists from R2025a; older releases are light already.
    try
        theme(fig, 'light');
    catch
    end
end
