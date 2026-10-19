function plot_studies(which)
% PLOT_STUDIES Draw a study's figure from its saved results and export it.
%
%   plot_studies('clutter')    - results/clutter_study.mat
%   plot_studies('impairment') - results/impairment_study.mat
%   plot_studies('link')       - results/link_study_{flat,multipath,sensing}.mat
%   plot_studies('sar')        - results/sar_study_{1..6}.mat (and clutter_study.mat)
%   plot_studies('autofocus')  - results/sar_study_{1..6}.mat, autofocus cases
%   plot_studies('mission')    - results/search_mission.mat
%   plot_studies('strip')      - results/strip_mission.mat
%   plot_studies('stripK')     - results/strip_mission_K.mat (K-distributed clutter)
%   plot_studies('rsma')       - results/rsma_miso_study.mat
%   plot_studies('a2g')        - results/a2g_channel_study.mat
%   plot_studies('rubble')     - results/rubble_study.mat and rubble_terrain.mat
%   plot_studies('buried')     - results/buried_survivor_study.mat
%   plot_studies('all')
%   The study scripts call this at the end; it can also be re-run on its own
%   after changing only the plotting.
    if strcmp(which, 'all')
        cellfun(@plot_studies, {'clutter', 'impairment', 'link', 'sar', 'autofocus', 'mission', 'strip', 'stripK', 'rsma', 'a2g', 'rubble', 'buried'});
        return;
    end
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    cfg = parameters_config();
    switch which
        case 'clutter'
            plot_clutter(load(fullfile(out_dir, 'clutter_study.mat')), cfg, out_dir);
        case 'impairment'
            plot_impairment(load(fullfile(out_dir, 'impairment_study.mat')), cfg, out_dir);
        case 'link'
            plot_link(out_dir, cfg);
        case 'sar'
            plot_sar(out_dir, cfg);
        case 'autofocus'
            plot_autofocus(out_dir, cfg);
        case 'mission'
            plot_mission(out_dir, cfg);
        case 'strip'
            plot_strip(out_dir, cfg, '');
        case 'stripK'
            plot_strip(out_dir, cfg, '_K');
        case 'rsma'
            plot_rsma(out_dir);
        case 'a2g'
            plot_a2g(out_dir);
        case 'rubble'
            plot_rubble(out_dir);
        case 'buried'
            plot_buried(out_dir);
        otherwise
            error('plot_studies:Which', 'Unknown study ''%s''.', which);
    end
end

function fig = new_fig(name, pos)
    fig = figure('Name', name, 'Position', pos, 'Color', 'w');
    try
        theme(fig, 'light');
    catch
    end
end

function plot_clutter(D, cfg, out_dir)
    fig = new_fig('Clutter study', [60, 60, 1500, 950]);
    subplot(2, 2, 1);
    rd_dB = 10*log10(D.map.rd / max(D.map.rd(:)) + eps);
    imagesc(D.map.v_axis, D.map.r_axis, rd_dB); axis xy; colormap(gca, 'jet'); cb = colorbar;
    cb.Label.String = 'Normalized Power (dB)';
    try clim([-50 0]); catch, caxis([-50 0]); end %#ok<CAXIS>
    xlim([-20 20]); ylim([0 300]); hold on;
    plot([cfg.targets.v_radial], [cfg.targets.target_range], 'wo', 'MarkerSize', 13, 'LineWidth', 2);
    plot(D.map.det_v, D.map.det_r, 'w+', 'MarkerSize', 10, 'LineWidth', 1.5);
    xlabel('Velocity (m/s)'); ylabel('Range (m)');
    title(sprintf('Range-Doppler map with clutter (\\gamma = %d dB, 8 elements)', D.gam_ref));
    legend({'Targets', 'Detections'}, 'Location', 'northwest', 'TextColor', 'w', 'Color', [0.15 0.15 0.15]);
    set(gca, 'FontSize', 11);

    subplot(2, 2, 2);
    b = bar(D.SCR_dB, 'grouped'); hold on;
    yline(10*log10(10^(12.8/10)), 'k--', 'CFAR threshold factor', 'LabelHorizontalAlignment', 'left');
    set(gca, 'XTickLabel', D.scr_names, 'FontSize', 11); grid on;
    ylabel('SCR in the target cell (dB)');
    title(sprintf('Signal-to-clutter ratio at \\gamma = %d dB (scales as 1/\\gamma)', D.gam_ref));
    ylim([min(-15, floor(min(D.SCR_dB(:))) - 2), 22]);
    legend(b, cfg.target_labels, 'Location', 'northeast');

    st = {'-o', '-s', '--^', '--d'};
    subplot(2, 2, 3); hold on;
    for ic = 1:numel(D.det_names)
        plot(D.gammas, squeeze(D.Pd_acc(ic, :, 1)), st{ic}, 'LineWidth', 2, 'MarkerSize', 7, ...
            'DisplayName', D.det_names{ic});
    end
    grid on; box on; ylim([0 1.05]);
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('P_d on target (within 0.5 m, 1 m/s)');
    title('Survivor detected on its own peak, against clutter');
    legend('Location', 'southwest'); set(gca, 'FontSize', 11);

    subplot(2, 2, 4); hold on;
    for ic = 1:numel(D.det_names)
        plot(D.gammas, max(D.false_pf(ic, :), 1 / D.num_frames / 2), st{ic}, 'LineWidth', 2, ...
            'MarkerSize', 7, 'DisplayName', D.det_names{ic});
    end
    set(gca, 'YScale', 'log'); grid on; box on;
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('False targets per frame');
    title(sprintf('False targets (bottom = none in %d frames)', D.num_frames));
    legend('Location', 'southeast'); set(gca, 'FontSize', 11);
    sgtitle('Stationary Ground Targets in Ground Clutter', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_ClutterStudy.png'), 'Resolution', 150);
end

function plot_impairment(D, cfg, out_dir)
    fig = new_fig('Impairment study', [60, 60, 1500, 650]);
    subplot(1, 2, 1);
    k = find(D.EbNo == 28);
    B = cell2mat(arrayfun(@(c) c.bler(k, :), D.comm, 'UniformOutput', false).');
    fl = D.comm(1).bler_plot_floor(k);
    bh = bar(max(B, fl / 2), 'grouped');
    set(gca, 'YScale', 'log', 'XTickLabel', pn_effective({D.comm.name}), 'FontSize', 10); xtickangle(30); grid on;
    ylim([fl / 4, 1]);
    yline(fl, 'k:', 'bars at the dotted line (1/N) and below: no errors', 'LabelHorizontalAlignment', 'left');
    ylabel(sprintf('Coded BLER at E_b/N_0 = %d dB', D.EbNo(k)));
    legend(bh, {'NOMA Rescue Team', 'NOMA Survivor', 'OMA Rescue Team', 'OMA Survivor'}, 'Location', 'northwest');
    title(sprintf('Communications (%d frames per point)', D.frames));
    subplot(1, 2, 2);
    Rr = cell2mat(arrayfun(@(c) c.ratio_range, D.sense, 'UniformOutput', false).');
    Rr(isnan(Rr)) = 100;
    bh = bar(Rr, 'grouped');
    set(gca, 'YScale', 'log', 'XTickLabel', pn_effective({D.sense.name}), 'FontSize', 10); xtickangle(30); grid on;
    ylim([0.3 1000]);
    ylabel('Range RMSE / CRB (100 = missed)');
    legend(bh, cfg.target_labels, 'Location', 'northwest');
    title('Sensing at 27 dBm (numbers: false targets per frame)');
    for ic = 1:numel(D.sense)
        text(ic, 1.4 * max(Rr(ic, :)), sprintf('%.2f', D.sense(ic).false_pf), ...
            'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    sgtitle('Hardware Impairments and Multipath (phase-noise levels: effective, see README)', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_ImpairmentStudy.png'), 'Resolution', 150);
end

function s = pn_effective(s)
% Phase-noise case names with the levels the runs actually had. phase_noise.m
% sets the Wiener linewidth as pi*f^2*L instead of 2*pi*f^2*L, so every
% configured level acts 3 dB lower (README, Known issues).
    if iscell(s), s = cellfun(@pn_effective, s, 'UniformOutput', false); return; end
    if startsWith(s, 'PN')
        v = str2double(regexp(s, '-?\d+', 'match')) - 3;
        s = ['PN ', strjoin(arrayfun(@(x) sprintf('%d', x), v, 'UniformOutput', false), '/'), ' dBc/Hz (eff.)'];
    end
end

function plot_link(out_dir, cfg)
    F = load(fullfile(out_dir, 'link_study_flat.mat'));
    Mp = load(fullfile(out_dir, 'link_study_multipath.mat'));
    % iterative-detector runs, drawn in the colour of their linear counterpart
    % with filled markers
    It = {[], []};
    parts = {'iterflat', 'itermultipath'};
    for q = 1:2
        f = fullfile(out_dir, sprintf('link_study_%s.mat', parts{q}));
        if exist(f, 'file'), It{q} = load(f); end
    end
    S = load(fullfile(out_dir, 'link_study_sensing.mat'));
    op = comm_operating_point(cfg, cfg.P_tx_dBm);
    names = {F.res.name};
    fig = new_fig('Link study', [60, 60, 1500, 1000]);
    st = {'-o', '-s', '-^', ':x', '--o', '--s', '--^'};
    cols = lines(7);
    pan = {F, Mp};
    ttl = {'Survivor (NOMA weak user), flat fading', 'Survivor (NOMA weak user), 30 ns delay spread'};
    for p = 1:2
        subplot(2, 2, p); hold on;
        D = pan{p};
        for k = 1:numel(D.res)
            ci = find(strcmp(names, D.res(k).name));
            y = D.res(k).bler(:, 2);
            y(y <= 0) = NaN;
            plot(D.EbNo, y, st{ci}, 'Color', cols(ci, :), 'LineWidth', 1.8, 'MarkerSize', 6, ...
                'DisplayName', D.res(k).name);
        end
        if ~isempty(It{p})
            for k = 1:numel(It{p}.res)
                ci = find(strcmp(names, erase(It{p}.res(k).name, ', iterative')));
                y = It{p}.res(k).bler(:, 2);
                y(y <= 0) = NaN;
                plot(It{p}.EbNo, y, st{ci}(end), 'LineStyle', '-', 'Color', cols(ci, :), 'LineWidth', 2.6, ...
                    'MarkerSize', 7, 'MarkerFaceColor', cols(ci, :), 'DisplayName', It{p}.res(k).name);
            end
        end
        if p == 1
            plot(D.EbNo, D.res(1).outage(:, 2), 'k:', 'LineWidth', 1.3, 'DisplayName', 'Outage, one fade per codeword');
        end
        set(gca, 'YScale', 'log'); grid on; box on;
        ylim([min(D.res(1).bler_plot_floor) / 2, 1]);
        xlim([min(D.EbNo) - 1, max(D.EbNo) + 1]);
        xline(op.EbNo_dB, 'k:', sprintf('%.0f dBm', cfg.P_tx_dBm), 'HandleVisibility', 'off');
        xlabel('E_b/N_0 (dB)'); ylabel(sprintf('Coded block error rate (%d frames/point)', D.frames));
        title(ttl{p}); legend('Location', 'southwest', 'FontSize', 8); set(gca, 'FontSize', 11);
    end
    subplot(2, 2, 3);
    k19 = find(F.EbNo == 19);
    B = cell2mat(arrayfun(@(r) r.bler(k19, [2 4]), F.res, 'UniformOutput', false).');
    bnames = names;
    if ~isempty(It{1})
        B = [B; cell2mat(arrayfun(@(r) r.bler(k19, [2 4]), It{1}.res, 'UniformOutput', false).')];
        bnames = [bnames, {It{1}.res.name}];
    end
    fl = F.res(1).bler_plot_floor(k19);
    bar(max(B, fl / 2));
    set(gca, 'YScale', 'log', 'XTick', 1:numel(bnames), 'XTickLabel', bnames, 'FontSize', 8); xtickangle(30); grid on;
    ylim([fl / 4, 1]);
    yline(fl, 'k:', 'at the dotted line (1/N) and below: no errors', 'LabelHorizontalAlignment', 'left');
    legend({'NOMA Survivor', 'OMA Survivor'}, 'Location', 'northeast');
    ylabel(sprintf('BLER at E_b/N_0 = %d dB, flat', F.EbNo(k19)));
    title('Survivor: NOMA vs OMA per configuration');
    subplot(2, 2, 4);
    R = cell2mat(arrayfun(@(s) s.ratio_range, S.sens, 'UniformOutput', false).');
    bar(R);
    set(gca, 'XTickLabel', arrayfun(@(s) sprintf('%s (floor %.1f dB)', upper(s.waveform), s.floor_dB), ...
        S.sens, 'UniformOutput', false), 'FontSize', 10); grid on;
    ylabel('Range RMSE / CRB');
    legend(cfg.target_labels, 'Location', 'northwest');
    ylim([0, max(R(:)) * 1.3]);
    title('Sensing with each waveform (27 dBm, 8 elements)');
    sgtitle('Channel Code, Interleaving and Waveform', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_LinkStudy.png'), 'Resolution', 150);
end


function plot_sar(out_dir, cfg)
    D = cell(1, 6);
    for k = 1:6
        D{k} = load(fullfile(out_dir, sprintf('sar_study_%d.mat', k)));
    end
    C = load(fullfile(out_dir, 'clutter_study.mat'));
    iG = find(D{1}.gammas == -15);
    nT = numel(D{1}.T_list);
    i02 = find(abs(D{1}.T_list - 0.2) < 1e-9);
    cols = lines(3);
    fig = new_fig('Stationary-target mode', [40, 40, 1750, 1000]);

    % (a), (b) the Survivor's focused image on each pass
    for k = [1 4]
        subplot(2, 3, 1 + (k == 4));
        E = D{k};
        img_dB = 10*log10(E.ex_img / max(E.ex_img(:)) + eps);
        imagesc(E.ex_c, E.ex_g, img_dB); axis xy image; colormap(gca, 'parula'); cb = colorbar;
        cb.Label.String = 'Normalized Power (dB)';
        try clim([-40 0]); catch, caxis([-40 0]); end %#ok<CAXIS>
        hold on; plot(0, 0, 'wo', 'MarkerSize', 16, 'LineWidth', 1.5);
        xlabel('Cross range (m)'); ylabel('Ground range (m)');
        title(sprintf('Survivor, %s pass, 0.2 s, \\gamma = %d dB', E.pass, cfg.sar_gamma_ref_dB));
        set(gca, 'FontSize', 11);
    end

    % (c) SCR against integration time
    subplot(2, 3, 3); hold on;
    rd_row = find(strcmp(C.scr_names, '8 elements'), 1);
    h = gobjects(1, 5);
    for t = 1:3
        h(t) = plot(D{t}.T_list, squeeze(D{t}.SCR(1, 1:nT, iG)), '-o', 'Color', cols(t, :), 'LineWidth', 2, ...
            'MarkerFaceColor', cols(t, :), 'MarkerSize', 6);
        % side-looking at 0.4 s resolves finer than the simulated clutter
        % patch spacing (0.15 m), so it is left out
        ks = D{t+3}.T_list <= 0.2 + 1e-9;
        plot(D{t+3}.T_list(ks), squeeze(D{t+3}.SCR(1, ks, iG)), '--^', 'Color', cols(t, :), 'LineWidth', 1.6, 'MarkerSize', 6);
        plot(cfg.num_symbols * cfg.T_ofdm, C.SCR_dB(rd_row, t), 's', 'Color', cols(t, :), 'MarkerSize', 10, 'LineWidth', 1.5);
    end
    h(4) = plot(NaN, NaN, 'k-o', 'LineWidth', 1.5);
    h(5) = plot(NaN, NaN, 'k--^', 'LineWidth', 1.5);
    a_ref = 10*log10(median(D{1}.alpha(1, 1:nT, iG), 'omitnan'));
    yline(a_ref, 'k:', sprintf('CFAR factor %.1f dB', a_ref), 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
    set(gca, 'XScale', 'log'); grid on; box on; xlim([1e-3 0.6]);
    xlabel('Coherent integration time (s)'); ylabel(sprintf('SCR at the target, \\gamma = %d dB (dB)', D{1}.gammas(iG)));
    title('SCR, 8 elements (squares: one 1.6 ms frame)');
    legend(h, [cellfun(@(d) d.label, D(1:3), 'UniformOutput', false), {'forward pass', 'side-looking pass'}], ...
        'Location', 'northwest', 'FontSize', 9);
    set(gca, 'FontSize', 11);

    % (d) detection against gamma at 0.2 s
    subplot(2, 3, 4); hold on;
    for t = 1:3
        plot(D{t}.gammas, squeeze(D{t}.Pd(1, i02, :)), '-o', 'Color', cols(t, :), 'LineWidth', 2, 'MarkerSize', 6, ...
            'DisplayName', sprintf('%s, forward', D{t}.label));
        plot(D{t+3}.gammas, squeeze(D{t+3}.Pd(1, i02, :)), '--^', 'Color', cols(t, :), 'LineWidth', 1.6, 'MarkerSize', 6, ...
            'DisplayName', sprintf('%s, side-looking', D{t}.label));
    end
    grid on; box on; ylim([0 1.05]);
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('P_d in the focused image');
    title('Detection at 0.2 s, 8 elements');
    legend('Location', 'southwest', 'FontSize', 9); set(gca, 'FontSize', 11);

    % (e) residual trajectory error (Survivor and Vehicle, both passes)
    subplot(2, 3, 5);
    inav = [i02, nT + (1:numel(D{1}.nav_rms))];
    S = zeros(6, numel(inav));
    for k = 1:6
        S(k, :) = squeeze(D{k}.SCR(1, inav, iG));
    end
    b = bar(S.');
    for k = 1:6
        b(k).FaceColor = cols(mod(k - 1, 3) + 1, :);
        if k > 3, b(k).FaceAlpha = 0.45; end
    end
    set(gca, 'XTickLabel', [{'no error'}, arrayfun(@(e) sprintf('%.0f mm RMS', 1e3 * e), D{1}.nav_rms, 'UniformOutput', false)], ...
        'FontSize', 11);
    grid on; ylabel(sprintf('SCR at \\gamma = %d dB (dB)', D{1}.gammas(iG)));
    yline(a_ref, 'k:', '', 'HandleVisibility', 'off');
    legend(b, [cellfun(@(d) [d.label ', fwd'], D(1:3), 'UniformOutput', false), ...
               cellfun(@(d) [d.label ', side'], D(4:6), 'UniformOutput', false)], 'Location', 'northeast', 'FontSize', 8);
    title('Residual trajectory error, 0.2 s');

    % (f) summary
    subplot(2, 3, 6); axis off;
    txt = {sprintf('\\bf0.2 s, 8 elements, \\gamma = %d dB\\rm', D{1}.gammas(iG)), ''};
    for k = [1 4 2 5 3 6]
        E = D{k};
        txt{end+1} = sprintf('%s, %s: cell %.1f x %.1f m, SCR %.1f dB, P_d %.2f, position %s', E.label, E.pass, ...
            E.width3(1, i02, 1), E.width3(1, i02, 2), E.SCR(1, i02, iG), E.Pd(1, i02, iG), ...
            fmt_cm(E.pos_med(1, i02, iG))); %#ok<AGROW>
    end
    fa = cellfun(@(d) sum(d.fa_count(1, 1:nT, :), 'all'), D);
    area = cellfun(@(d) sum(d.tested_m2(1, 1:nT), 'omitnan') * d.K * numel(d.gammas), D);
    txt{end+1} = '';
    txt{end+1} = sprintf('False alarms: %d in %.3f km^2 of target-free images', sum(fa), sum(area) / 1e6);
    txt{end+1} = sprintf('(design P_{fa} 10^{-6} per pixel; %d intervals per case)', D{1}.K);
    txt{end+1} = sprintf('Range-Doppler mode, one 1.6 ms frame: Survivor SCR %.1f dB', C.SCR_dB(rd_row, 1));
    text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('Stationary-Target Mode: Focused Long Integration Against Ground Clutter', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_StationaryTargetMode.png'), 'Resolution', 150);
end

function s = fmt_cm(v)
    if isnan(v)
        s = '-';
    else
        s = sprintf('%.0f cm median', 100 * v);
    end
end

function plot_autofocus(out_dir, ~)
    D = cell(1, 6);
    for k = 1:6
        D{k} = load(fullfile(out_dir, sprintf('sar_study_%d.mat', k)));
    end
    fig = new_fig('Autofocus', [40, 40, 1750, 950]);
    E = D{4};                                   % Survivor, side-looking pass
    for j = 1:2
        subplot(2, 3, j);
        if j == 1, im = E.ex_noaf; ttl = 'no autofocus'; else, im = E.ex_af; ttl = 'autofocus'; end
        img_dB = 10*log10(im / max(E.ex_img(:)) + eps);
        imagesc(E.ex_c, E.ex_g, img_dB); axis xy image; colormap(gca, 'parula'); cb = colorbar;
        cb.Label.String = 'Power relative to the ideal peak (dB)';
        try clim([-40 0]); catch, caxis([-40 0]); end %#ok<CAXIS>
        hold on; plot(0, 0, 'wo', 'MarkerSize', 16, 'LineWidth', 1.5);
        xlabel('Cross range (m)'); ylabel('Ground range (m)');
        title(sprintf('Survivor, side-looking, 3 mm path error, %s', ttl));
        set(gca, 'FontSize', 11);
    end

    % P_d against path error at gamma = -15 dB, no autofocus vs autofocus
    subplot(2, 3, 3); hold on;
    ia = find(D{1}.af_g == -15);
    i02 = find(abs(D{1}.T_list - 0.2) < 1e-9);
    iG = find(D{1}.gammas == -15);
    sel = [1 4 5 6];
    cols = lines(4);
    x = [0, 1e3 * D{1}.nav_rms];
    for j = 1:numel(sel)
        d = D{sel(j)};
        p0 = [d.Pd(1, i02, iG), squeeze(d.Pd_noaf(:, ia)).'];
        p1 = [d.Pd(1, i02, iG), squeeze(d.Pd_af(:, ia)).'];
        plot(x, p0, '--o', 'Color', cols(j, :), 'LineWidth', 1.5, 'MarkerSize', 6, 'HandleVisibility', 'off');
        plot(x, p1, '-s', 'Color', cols(j, :), 'LineWidth', 2, 'MarkerSize', 7, 'MarkerFaceColor', cols(j, :), ...
            'DisplayName', sprintf('%s, %s', d.label, d.pass));
    end
    plot(NaN, NaN, 'k--o', 'DisplayName', 'no autofocus');
    plot(NaN, NaN, 'k-s', 'DisplayName', 'autofocus');
    set(gca, 'XScale', 'linear'); grid on; box on; ylim([0 1.05]); xlim([-0.5 10.5]);
    xlabel('Residual path error, RMS per axis (mm)'); ylabel('P_d at \gamma = -15 dB, 0.2 s');
    title('Detection against navigation error');
    legend('Location', 'southoutside', 'NumColumns', 2, 'FontSize', 9); set(gca, 'FontSize', 11);

    % residual phase error after autofocus
    subplot(2, 3, 4); hold on;
    for j = 1:numel(sel)
        d = D{sel(j)};
        plot(1e3 * d.nav_rms, d.resid_noaf, '--o', 'Color', cols(j, :), 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(1e3 * d.nav_rms, d.resid_af(:, ia), '-s', 'Color', cols(j, :), 'LineWidth', 2, ...
            'MarkerFaceColor', cols(j, :), 'DisplayName', sprintf('%s, %s', d.label, d.pass));
    end
    yline(pi / 4, 'k:', '\pi/4', 'HandleVisibility', 'off');
    grid on; box on; xlabel('Residual path error, RMS per axis (mm)');
    ylabel('Phase error after removing constant + linear (rad)');
    title('Phase error (dashed: none, solid: autofocus)');
    legend('Location', 'northwest', 'FontSize', 9); set(gca, 'FontSize', 11);

    % P_d against gamma, 3 mm, Survivor side-looking
    subplot(2, 3, 5); hold on;
    in3 = find(abs(D{1}.nav_rms - 3e-3) < 1e-6);
    for j = 1:numel(sel)
        d = D{sel(j)};
        plot(d.af_g, d.Pd_af(in3, :), '-s', 'Color', cols(j, :), 'LineWidth', 2, 'MarkerFaceColor', cols(j, :), ...
            'DisplayName', sprintf('%s, %s', d.label, d.pass));
        plot(d.af_g, d.Pd_noaf(in3, :), '--o', 'Color', cols(j, :), 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    grid on; box on; ylim([0 1.05]);
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('P_d, 3 mm path error, 0.2 s');
    title('Autofocus against clutter level');
    legend('Location', 'southwest', 'FontSize', 9); set(gca, 'FontSize', 11);

    subplot(2, 3, 6); axis off;
    txt = {'\bfThreshold and false alarms (8 elements, 0.2 s)\rm', ''};
    for j = 1:numel(sel)
        d = D{sel(j)};
        txt{end+1} = sprintf('%s, %s: \\alpha %.1f dB ideal; %s dB after autofocus', d.label, d.pass, ...
            10*log10(d.alpha(1, i02, iG)), strjoin(compose('%.1f', 10*log10(d.alpha_af(:, ia).')), ' / ')); %#ok<AGROW>
    end
    fa = sum(cellfun(@(d) sum(d.fa_af(:, ia)), D(sel)));
    txt{end+1} = '';
    txt{end+1} = sprintf('False alarms after autofocus, \\gamma = -15 dB: %d in %d clutter-only tiles', fa, ...
        numel(sel) * numel(D{1}.nav_rms) * D{1}.K);
    txt = [txt(1:2), {sprintf('(after autofocus: at %s mm path error)', strjoin(compose('%g', 1e3 * D{1}.nav_rms), ' / '))}, txt(3:end)];
    txt{end+1} = 'Clutter-only tiles are autofocused on themselves and the threshold';
    txt{end+1} = 'is calibrated on them, so any sharpening of speckle is paid in P_d,';
    txt{end+1} = 'not in false alarms.';
    text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('Autofocus of the Stationary-Target Mode', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_Autofocus.png'), 'Resolution', 150);
end

function plot_mission(out_dir, ~)
    S = load(fullfile(out_dir, 'search_mission.mat'));
    M = S.Mg;
    fig = new_fig('Search mission', [30, 30, 1800, 1000]);
    ia = find(S.af_g == -15);

    % (a) map: coverage, strips, flight path, one mission's targets
    subplot(2, 3, [1 2]); hold on;
    imagesc(S.XG(1, :), S.YG(:, 1), S.cov_scr); axis xy equal; colormap(gca, 'parula'); cb = colorbar;
    cb.Label.String = 'Predicted SCR, 1 m^2 target (dB)';
    lim = [floor(2 * min(S.cov_scr(:))) / 2, ceil(2 * max(S.cov_scr(:))) / 2];
    try clim(lim); catch, caxis(lim); end %#ok<CAXIS>
    for k = 1:M.n_lanes
        y = M.lane_y(k);
        plot([M.x_lo M.x_hi], [y y], 'k-', 'LineWidth', 1.5);
        xa = (M.x_lo + M.x_hi) / 2;
        quiver(xa, y, 30 * M.heading(k), 0, 0, 'k', 'LineWidth', 1.5, 'MaxHeadSize', 2);
        yline(k * M.strip, 'w:', 'HandleVisibility', 'off');
        if k < M.n_lanes
            th = linspace(-pi/2, pi/2, 40) * (M.heading(k) > 0) + linspace(pi/2, 3*pi/2, 40) * (M.heading(k) < 0);
            xc = M.x_hi * (M.heading(k) > 0) + M.x_lo * (M.heading(k) < 0);
            plot(xc + M.strip / 2 * cos(th), y + M.strip / 2 + M.strip / 2 * sin(th), 'k-', 'LineWidth', 1);
        end
    end
    rectangle('Position', [M.area(1, 1), M.area(2, 1), diff(M.area(1, :)), diff(M.area(2, :))], 'EdgeColor', 'w', 'LineWidth', 1.5);
    sel = [S.rec.mission] == min([S.rec.mission]);
    R = S.rec(sel);
    mk = containers.Map({'Survivor', 'Vehicle', 'Debris'}, {'o', 's', '^'});
    for i = 1:numel(R)
        if R(i).hit(3, ia)
            plot(R(i).pos(1), R(i).pos(2), mk(R(i).cls), 'MarkerSize', 9, 'LineWidth', 1.2, 'Color', 'k', ...
                'MarkerFaceColor', 'r');
        else
            plot(R(i).pos(1), R(i).pos(2), mk(R(i).cls), 'MarkerSize', 10, 'LineWidth', 1.8, 'Color', 'k', ...
                'MarkerFaceColor', 'w');
            plot(R(i).pos(1), R(i).pos(2), 'kx', 'MarkerSize', 9, 'LineWidth', 2);
        end
    end
    h1 = plot(NaN, NaN, 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 9);
    h2 = plot(NaN, NaN, 'ks', 'MarkerFaceColor', 'r', 'MarkerSize', 9);
    h3 = plot(NaN, NaN, 'k^', 'MarkerFaceColor', 'r', 'MarkerSize', 9);
    h4 = plot(NaN, NaN, 'kx', 'MarkerSize', 9, 'LineWidth', 2);
    h5 = plot(NaN, NaN, 'k-', 'LineWidth', 1.5);
    legend([h1 h2 h3 h4 h5], {'Survivor (detected)', 'Vehicle (detected)', 'Debris (detected)', 'missed', 'flight path'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9);
    xlim([M.x_lo - 30, M.x_hi + 30]); ylim([M.lane_y(1) - 20, M.area(2, 2) + 20]);
    xlabel('x (m)'); ylabel('y (m)');
    title(sprintf(['Mission %d: %.3f km^2 in %.0f s, four side-looking passes; detections with autofocus, ' ...
        '3 mm path error, \\gamma = -15 dB'], min([S.rec.mission]), prod(diff(M.area, 1, 2)) / 1e6, M.duration));
    set(gca, 'FontSize', 10);

    % (b) P_d per class and configuration at gamma = -15
    subplot(2, 3, 3);
    B = squeeze(S.Pd(:, :, ia));
    b = bar(B);
    set(gca, 'XTickLabel', arrayfun(@(k) sprintf('%s (%d)', S.classes{k}, S.N(k)), 1:numel(S.classes), ...
        'UniformOutput', false), 'FontSize', 11);
    ylim([0 1.15]); grid on; ylabel('P_d over all missions');
    legend(b, S.configs, 'Location', 'northoutside', 'FontSize', 9, 'NumColumns', 3);
    title(sprintf('Detection, \\gamma = -15 dB (%d missions)', numel(unique([S.rec.mission]))));

    % (c) P_d against gamma, survivors
    subplot(2, 3, 4); hold on;
    st = {'-o', '--s', '-^'};
    for ic = 1:numel(S.configs)
        for k = 1:numel(S.classes)
            plot(S.af_g, squeeze(S.Pd(k, ic, :)), st{ic}, 'Color', lines_k(k), 'LineWidth', 1.8, 'MarkerSize', 6, ...
                'HandleVisibility', 'off');
        end
        plot(NaN, NaN, st{ic}, 'Color', [0.3 0.3 0.3], 'LineWidth', 1.8, 'DisplayName', S.configs{ic});
    end
    for k = 1:numel(S.classes)
        plot(NaN, NaN, '-', 'Color', lines_k(k), 'LineWidth', 3, 'DisplayName', S.classes{k});
    end
    grid on; box on; ylim([0 1.05]);
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('P_d');
    title('Detection against clutter level'); legend('Location', 'southwest', 'FontSize', 8);
    set(gca, 'FontSize', 11);

    % (d) localisation
    subplot(2, 3, 5);
    E = 100 * squeeze(S.med_err(:, :, ia));
    b = bar(E);
    set(gca, 'XTickLabel', S.classes, 'FontSize', 11); grid on;
    ylabel('Median ground-position error (cm)');
    ylim([0, 1.5 * max(E(:))]);
    legend(b, S.configs, 'Location', 'northeast', 'FontSize', 9);
    title('Localisation of the detections, \gamma = -15 dB');

    % (e) summary
    subplot(2, 3, 6); axis off;
    txt = {'\bfMission summary\rm', ''};
    txt{end+1} = sprintf('Area %.3f km^2, flight %.0f s (%.2f km^2/min), 50 m altitude, 15 m/s', ...
        prod(diff(M.area, 1, 2)) / 1e6, M.duration, prod(diff(M.area, 1, 2)) / 1e6 / (M.duration / 60));
    txt{end+1} = sprintf('%d missions, %d targets imaged, 0.2 s per image', numel(unique([S.rec.mission])), numel(S.rec));
    txt{end+1} = '';
    for ic = 1:numel(S.configs)
        txt{end+1} = sprintf('%s: %s false alarms in %.3f km^2 each', S.configs{ic}, ...
            strjoin(compose('%d', S.fa(ic, :)), ' / '), S.area(ic, 1) / 1e6); %#ok<AGROW>
    end
    txt{end+1} = '';
    txt{end+1} = sprintf('(target-free image at \\gamma = %s dB)', strjoin(compose('%d', S.af_g), ' / '));
    txt{end+1} = '';
    txt{end+1} = 'Coverage map: predicted SCR of a 1 m^2 target at \gamma = -15 dB, 0.2 s,';
    txt{end+1} = sprintf('from the resolution-cell model %+.1f dB (fitted to the simulated tiles)', S.kappa);
    text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('Search Mission: Stationary-Target Mode over a Debris Field', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_SearchMission.png'), 'Resolution', 150);
end

function plot_strip(out_dir, ~, sfx)
    S = load(fullfile(out_dir, ['strip_mission', sfx, '.mat']));
    M = S.M;
    ia = find(S.af_g == -15);
    iaf = S.iaf;                                  % cued autofocus
    F = S.fig;
    fig = new_fig('Whole-strip search', [30, 30, 1800, 980]);

    % (a) one pass, imaged whole
    ax = subplot(2, 4, 1:4); hold on;
    set(ax, 'Position', [0.05, 0.50, 0.88, 0.37]);
    imagesc(F.xg, F.yg, F.img); axis xy;
    set(gca, 'DataAspectRatio', [1 1 1]);
    colormap(gca, gray);
    try clim([-10 25]); catch, caxis([-10 25]); end %#ok<CAXIS>
    cb = colorbar; cb.Label.String = 'Power / mean clutter of its row (dB)';
    yline([M.nom_lo(F.li), M.nom_hi(F.li)], 'c:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    mk = containers.Map({'Survivor', 'Vehicle', 'Debris'}, {'o', 's', '^'});
    miss_c = [1 0.6 0];
    for u = 1:numel(F.looks)
        L = F.looks(u);
        if L.hit(iaf, ia, 1)
            plot(L.pos(1), L.pos(2), mk(L.cls), 'MarkerSize', 12, 'LineWidth', 1.8, 'Color', 'r');
        else
            plot(L.pos(1), L.pos(2), mk(L.cls), 'MarkerSize', 12, 'LineWidth', 1.8, 'Color', miss_c);
            plot(L.pos(1), L.pos(2), 'x', 'MarkerSize', 12, 'LineWidth', 2, 'Color', miss_c);
        end
    end
    if ~isempty(F.fa)
        plot(F.fa(:, 1), F.fa(:, 2), 'ys', 'MarkerSize', 14, 'LineWidth', 2);
    end
    h = [plot(NaN, NaN, 'ro', 'MarkerSize', 10, 'LineWidth', 1.8), plot(NaN, NaN, 'rs', 'MarkerSize', 10, 'LineWidth', 1.8), ...
         plot(NaN, NaN, 'r^', 'MarkerSize', 10, 'LineWidth', 1.8), plot(NaN, NaN, 'x', 'Color', miss_c, 'MarkerSize', 10, 'LineWidth', 2), ...
         plot(NaN, NaN, 'ys', 'MarkerSize', 10, 'LineWidth', 2), plot(NaN, NaN, 'c:', 'LineWidth', 1.2)];
    legend(h, {'Survivor (detected)', 'Vehicle (detected)', 'Debris (detected)', 'missed', 'false alarm', 'this pass''s strip'}, ...
        'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 10);
    xlim([M.area(1, 1), M.area(1, 2)]); ylim([F.yg(1), F.yg(end)]);
    xlabel('x, along track (m)'); ylabel('y, ground (m)');
    title(sprintf(['Mission %d, one pass imaged whole (ground range %.0f-%.0f m, %d slices of 20 m, no cueing): ' ...
        '3 mm path error, \\gamma = -15 dB; image with gated autofocus, marks from cued autofocus'], F.m, F.yg(1) - M.lane_y(F.li), F.yg(end) - M.lane_y(F.li), ...
        round(diff(M.area(1, :)) / M.slice)));
    set(gca, 'FontSize', 10);

    % (b) P_d: cued tiles vs whole strip, single and double coverage. The cued
    % tiles are search_mission's, over Rayleigh clutter only, so they are no
    % baseline for the K-distributed run and are left out of its figure.
    subplot(2, 4, 5);
    B = [squeeze(S.Pd(:, iaf, ia, 1)), squeeze(S.Pd(:, iaf, ia, 2))];
    names = {'whole strip, single (cued AF)', 'whole strip, double (cued AF)'};
    if ~isempty(S.Pd_cued) && isempty(sfx)
        B = [squeeze(S.Pd_cued(:, 3, ia)), B];
        names = [{'cued tiles (search mission)'}, names];
    end
    b = bar(B); hold on;
    hd = plot(b(end - 1).XEndPoints, squeeze(S.Pd(:, 1, ia, 1)), 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    set(gca, 'XTickLabel', arrayfun(@(k) sprintf('%s (%d)', S.classes{k}, S.N(k)), 1:numel(S.classes), ...
        'UniformOutput', false), 'FontSize', 10);
    ylim([0 1.5]); grid on; ylabel('P_d'); yticks(0:0.2:1);
    legend([b, hd], [names, {'ideal navigation, single'}], 'Location', 'north', 'FontSize', 8);
    title('3 mm path error + autofocus, \gamma = -15 dB');

    % (c) P_d against clutter level, single vs double coverage
    subplot(2, 4, 6); hold on;
    Lc = lines(3);
    for k = 1:numel(S.classes)
        plot(S.af_g, squeeze(S.Pd(k, iaf, :, 1)), '--o', 'Color', Lc(k, :), 'LineWidth', 1.6, 'HandleVisibility', 'off');
        plot(S.af_g, squeeze(S.Pd(k, iaf, :, 2)), '-s', 'Color', Lc(k, :), 'LineWidth', 2, 'MarkerFaceColor', Lc(k, :), ...
            'DisplayName', S.classes{k});
    end
    plot(NaN, NaN, 'k--o', 'DisplayName', 'single coverage');
    plot(NaN, NaN, 'k-s', 'DisplayName', 'double coverage');
    grid on; box on; ylim([0 1.05]);
    xlabel('Clutter reflectivity \gamma (dB)'); ylabel('P_d (3 mm, cued autofocus)');
    title('Detection against clutter level'); legend('Location', 'southwest', 'FontSize', 8);
    set(gca, 'FontSize', 10);

    % (d) false alarms per km^2 of ground searched
    subplot(2, 4, 7);
    Fk = [squeeze(S.fa_km2(:, ia, 1)), squeeze(S.fa_km2(:, ia, 2))];
    b = bar(Fk); hold on;
    for j = 1:2
        n = squeeze(S.FA(:, ia, j));
        text(b(j).XEndPoints, b(j).YEndPoints, compose('%d', n), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 9);
    end
    set(gca, 'XTickLabel', {'ideal', '3 mm', 'AF everywhere', 'gated AF', 'cued AF'}, 'FontSize', 10);
    grid on; ylabel('False alarms per km^2 searched');
    ylim([0, max(1, 1.35 * max(Fk(:)))]);
    legend(b, {'single (P_{fa} 10^{-6})', 'double (2 looks x 5\times10^{-7})'}, 'Location', 'north', 'FontSize', 8);
    title(sprintf('False alarms, \\gamma = -15 dB, %.2f km^2', S.area1 / 1e6));

    % (e) summary
    subplot(2, 4, 8); axis off;
    nm = numel(S.missions);
    a15 = squeeze(mean(S.alpha(S.missions, :, ia, :), 1));
    txt = {'\bfWhole-strip search\rm', ''};
    txt{end+1} = sprintf('%d missions, %.3f km^2 each, all imaged', nm, S.area1 / 1e6 / nm);
    txt{end+1} = sprintf('Single coverage: 4 passes, %.0f s', M.duration_single);
    txt{end+1} = sprintf('Double coverage: 9 passes %.1f m apart, %.0f s', M.strip / 2, M.duration);
    txt{end+1} = '';
    txt{end+1} = sprintf('Threshold at \\gamma = -15 dB: %.1f / %.1f / %.1f / %.1f / %.1f dB', 10 * log10(a15(:, 1)));
    txt{end+1} = '(ideal / 3 mm / AF everywhere / gated AF / cued AF)';
    for ic = 1:numel(S.configs)
        txt{end+1} = sprintf('False alarms, %s: %d / %d', strrep(S.configs{ic}, '3 mm, ', ''), sum(S.FA(ic, :, 1)), ...
            sum(S.FA(ic, :, 2))); %#ok<AGROW>
    end
    txt{end+1} = '(single / double coverage, all three \gamma)';
    txt{end+1} = '';
    db = S.looks(ismember([S.looks.li], find(M.single)) & strcmp({S.looks.cls}, 'Debris'));
    txt{end+1} = sprintf('Debris, cued AF: statistic %.1f -> %.1f dB (median)', 10 * log10(median([db.pre15], 'omitnan')), ...
        10 * log10(median([db.post15], 'omitnan')));
    txt{end+1} = sprintf('Survivor position, cued AF: %.0f cm single, %.0f cm double', ...
        100 * S.med_err(1, iaf, ia, 1), 100 * S.med_err(1, iaf, ia, 2));
    text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    ttl = 'Whole-Strip Search with Overlapping Passes';
    if strcmp(sfx, '_K')
        ttl = sprintf('%s: K-Distributed Clutter (\\nu = %g, %g m patches)', ttl, M.K_nu, M.K_corr_m);
    end
    sgtitle(ttl, 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, ['x6GNOMA_ISAC_WholeStrip', sfx, '.png']), 'Resolution', 150);
end

function plot_rsma(out_dir)
    S = load(fullfile(out_dir, 'rsma_miso_study.mat'));
    fig = new_fig('RSMA with several antennas', [40, 40, 1700, 950]);
    cols = lines(4);
    st = {'-o', '-s', '-^', '-d'};
    iN = find(S.Nt == 4);
    for iD = 1:numel(S.dtheta)
        subplot(2, 3, iD); hold on;
        for is = 1:numel(S.schemes)
            for iE = 1:numel(S.eps2)
                y = squeeze(S.maxmin(is, iN, iD, iE, :));
                ls = {'-', '--'};
                plot(S.ptx_dBm, y, [ls{iE}, st{is}(end)], 'Color', cols(is, :), 'LineWidth', 1.8, ...
                    'MarkerSize', 7, 'MarkerFaceColor', cols(is, :) * (iE == 1) + [1 1 1] * (iE == 2), ...
                    'HandleVisibility', 'off');
            end
            plot(NaN, NaN, st{is}, 'Color', cols(is, :), 'LineWidth', 1.8, 'MarkerFaceColor', cols(is, :), ...
                'DisplayName', S.schemes{is});
        end
        plot(NaN, NaN, 'k-', 'DisplayName', 'perfect CSIT');
        plot(NaN, NaN, 'k--', 'DisplayName', sprintf('CSIT error %.1f', S.eps2(2)));
        grid on; box on; xlabel('UAV transmit power (dBm)'); ylabel('Max-min rate (bit/s/Hz)');
        title(sprintf('4 antennas, users %d%s apart', S.dtheta(iD), char(176)));
        legend('Location', 'northwest', 'FontSize', 8); set(gca, 'FontSize', 11);
    end
    % the RSMA gain over the best other scheme, every case
    subplot(2, 3, 3);
    G = 100 * squeeze(S.rsma_gain_maxmin);          % [Nt x dtheta x eps x ptx]
    lab = {}; val = [];
    for iN2 = 2:numel(S.Nt)
        for iD = 1:numel(S.dtheta)
            for iE = 1:numel(S.eps2)
                val(end + 1, :) = squeeze(G(iN2, iD, iE, :)).'; %#ok<AGROW>
                lab{end + 1} = sprintf('%d ant, %d%s, %s', S.Nt(iN2), S.dtheta(iD), char(176), ...
                    char(string(ifelse(S.eps2(iE) == 0, 'perfect', 'CSIT err')))); %#ok<AGROW>
            end
        end
    end
    barh(val); set(gca, 'YTick', 1:numel(lab), 'YTickLabel', lab, 'FontSize', 9); grid on;
    xlabel('RSMA over the best of OMA, SDMA, NOMA: max-min rate (%)');
    legend(arrayfun(@(p) sprintf('%d dBm', p), S.ptx_dBm, 'UniformOutput', false), 'Location', 'southeast');
    title('Where rate splitting adds something');
    % rate regions where RSMA gains most
    [~, k] = max(S.rsma_gain_maxmin(:));
    [~, iN3, iD3, iE3, iP3] = ind2sub(size(S.rsma_gain_maxmin), k);
    subplot(2, 3, [4 5]); hold on;
    reg = S.region{iN3, iD3, iE3, iP3};
    for is = 1:numel(S.schemes)
        plot(reg(is).hx, reg(is).hy, '-', 'Color', cols(is, :), 'LineWidth', 2, 'DisplayName', S.schemes{is});
    end
    m = max(cellfun(@max, {reg.hx}));
    plot([0 m], [0 m], 'k:', 'DisplayName', 'equal rates');
    grid on; box on; axis tight;
    xlabel('Survivor rate (bit/s/Hz)'); ylabel('Rescue Team rate (bit/s/Hz)');
    title(sprintf('Rate regions where RSMA gains most: %d antennas, users %d%s apart, CSIT error %.1f, %d dBm', ...
        S.Nt(iN3), S.dtheta(iD3), char(176), S.eps2(iE3), S.ptx_dBm(iP3)));
    legend('Location', 'northeast'); set(gca, 'FontSize', 11);
    subplot(2, 3, 6); axis off;
    mm = @(is, iN_, iD_, iE_, iP_) S.maxmin(is, iN_, iD_, iE_, iP_);
    i27 = numel(S.ptx_dBm); i7 = 1;
    txt = {'\bfRSMA with several antennas\rm', ''};
    txt{end+1} = sprintf('Max-min rate, 4 antennas, users %d%s apart:', S.dtheta(1), char(176));
    txt{end+1} = sprintf('  %d dBm: NOMA %.2f, SDMA %.2f, RSMA %.2f', S.ptx_dBm(i7), mm(3, iN, 1, 1, i7), mm(2, iN, 1, 1, i7), mm(4, iN, 1, 1, i7));
    txt{end+1} = sprintf('  %d dBm: NOMA %.2f, SDMA %.2f, RSMA %.2f', S.ptx_dBm(i27), mm(3, iN, 1, 1, i27), mm(2, iN, 1, 1, i27), mm(4, iN, 1, 1, i27));
    txt{end+1} = sprintf('Users %d%s apart, %d dBm: NOMA %.2f, SDMA %.2f', S.dtheta(2), char(176), S.ptx_dBm(i27), ...
        mm(3, iN, 2, 1, i27), mm(2, iN, 2, 1, i27));
    txt{end+1} = '';
    txt{end+1} = sprintf('RSMA over the best other: up to %+.1f %% (max-min),', 100 * max(S.rsma_gain_maxmin(:)));
    txt{end+1} = sprintf('%+.1f %% (sum rate)', 100 * max(S.rsma_gain_sum(:)));
    txt{end+1} = '';
    txt{end+1} = 'Precoders from the UAV''s channel estimate;';
    txt{end+1} = 'rates on the true channel; one antenna = noma\_rate\_study';
    text(0, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('NOMA, RSMA, SDMA and OMA with Several UAV Antennas and Imperfect CSIT', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_RSMA_MISO.png'), 'Resolution', 150);
end

function plot_a2g(out_dir)
    A = load(fullfile(out_dir, 'a2g_channel_study.mat'));
    fig = new_fig('3GPP channel and hardware', [40, 40, 1700, 950]);
    cc = lines(3);
    hs = {'-', '--', ':'};
    % path loss
    subplot(2, 3, 1); hold on;
    plot(A.d2D, A.fspl, 'k-', 'LineWidth', 2, 'DisplayName', 'Free space (the simulation)');
    plot(A.d2D, A.pl_rma_los, '-', 'Color', cc(2, :), 'LineWidth', 1.8, 'DisplayName', 'RMa LoS');
    plot(A.d2D, A.pl_rma_nlos, '--', 'Color', cc(2, :), 'LineWidth', 1.8, 'DisplayName', 'RMa NLoS');
    plot(A.d2D, A.pl_uma_los, '-', 'Color', cc(3, :), 'LineWidth', 1.8, 'DisplayName', 'UMa LoS');
    plot(A.d2D, A.pl_uma_nlos, '--', 'Color', cc(3, :), 'LineWidth', 1.8, 'DisplayName', 'UMa NLoS');
    grid on; box on; xlabel('Ground distance from the UAV (m)'); ylabel('One-way path loss at 28 GHz (dB)');
    title('3GPP TR 38.901 path loss, UAV at 50 m'); legend('Location', 'southeast', 'FontSize', 9);
    set(gca, 'FontSize', 11);
    % LoS probability
    subplot(2, 3, 2); hold on;
    patch([82 169 169 82], [0 0 1 1], [0.9 0.9 0.9], 'EdgeColor', 'none', 'DisplayName', 'Search swath');
    plot(A.d2D, A.plos_rma, '-', 'Color', cc(2, :), 'LineWidth', 2, 'DisplayName', 'RMa');
    plot(A.d2D, A.plos_uma, '-', 'Color', cc(3, :), 'LineWidth', 2, 'DisplayName', 'UMa (25 m-mast LoS model, pessimistic)');
    grid on; box on; ylim([0 1]); xlabel('Ground distance from the UAV (m)'); ylabel('Line-of-sight probability');
    title(sprintf('Visible targets in the swath: RMa %.0f %%, UMa %.0f %% (two looks %.0f %%)', ...
        100 * A.vis1(2), 100 * A.vis1(3), 100 * A.vis2(3)));
    legend('Location', 'northeast', 'FontSize', 9); set(gca, 'FontSize', 11);
    % comms outage
    subplot(2, 3, 3);
    O = [];
    lab = {};
    for ic = 1:numel(A.chans)
        for ih = 1:numel(A.hw)
            O(end + 1, :) = A.outage([2 4], ic, ih).'; %#ok<AGROW>
            lab{end + 1} = sprintf('%s, %s', strtrim(strtok(A.chans{ic}, '(')), A.hw(ih).name); %#ok<AGROW>
        end
    end
    barh(max(O, 1e-5)); set(gca, 'XScale', 'log', 'YTick', 1:numel(lab), 'YTickLabel', lab, 'YDir', 'reverse', 'FontSize', 8);
    grid on; xlim([1e-5 1]);
    xlabel('Survivor outage at 27 dBm'); legend({'NOMA', 'OMA'}, 'Location', 'northoutside', 'Orientation', 'horizontal');
    title('Survivor link: channel \times hardware');
    % radar P_d given LoS, 1 m^2
    subplot(2, 3, [4 5]); hold on;
    ir = find(A.rcs == 1);
    for ic = 1:numel(A.chans)
        for ih = 1:numel(A.hw)
            plot(A.range_m, squeeze(A.Pd_los(ir, :, ic, ih)), hs{ih}, 'Color', cc(ic, :), 'LineWidth', 1.8, ...
                'DisplayName', sprintf('%s, %s', strrep(A.chans{ic}, 'urban bound', '25 m-mast LoS'), A.hw(ih).name));
        end
    end
    grid on; box on; ylim([0 1.02]); xlabel('Slant range (m)'); ylabel('P_d given line of sight');
    title(sprintf('Moving-target detection, RCS %g m^2, 27 dBm (shadowing averaged; times P_{LoS} if blocked)', A.rcs(ir)));
    set(gca, 'FontSize', 11); legend('Location', 'southoutside', 'FontSize', 8, 'NumColumns', 3);
    % summary
    subplot(2, 3, 6); axis off;
    txt = {'\bf3GPP channel and datasheet hardware\rm', ''};
    txt{end+1} = 'Radar SNR against the simulated radio:';
    txt{end+1} = sprintf('  Sivers %+.1f dB, 64-element %+.1f dB', A.sar_snr_change_dB(2), A.sar_snr_change_dB(3));
    txt{end+1} = '';
    txt{end+1} = 'Survivor outage, NOMA / OMA:';
    for ic = 1:numel(A.chans)
        txt{end+1} = sprintf('  %s: %.2g / %.2g (generic), %.2g / %.2g (Sivers)', strtrim(strtok(A.chans{ic}, '(')), ...
            A.outage(2, ic, 1), A.outage(4, ic, 1), A.outage(2, ic, 2), A.outage(4, ic, 2)); %#ok<AGROW>
    end
    txt{end+1} = '';
    txt{end+1} = sprintf('Range with P_d \\geq 0.9, 1 m^2, given LoS (sweep ends %g m):', max(A.range_m));
    for ic = 1:numel(A.chans)
        txt{end+1} = sprintf('  %s: %g / %g / %g m', strtrim(strtok(A.chans{ic}, '(')), A.det_range_los(ir, ic, :)); %#ok<AGROW>
    end
    txt{end+1} = '  (generic / Sivers / 64-element)';
    txt{end+1} = '';
    txt{end+1} = 'Blocked targets are lost at 28 GHz: overlapping passes';
    txt{end+1} = 'raise the visible share where blockage is heavy.';
    text(-0.05, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('3GPP TR 38.901 RMa/UMa Channels (UAV as a 50 m Transmitter) and Datasheet Hardware', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_ChannelHardware.png'), 'Resolution', 150);
end

function plot_rubble(out_dir)
    A = load(fullfile(out_dir, 'rubble_study.mat'));
    TR = [];
    f = fullfile(out_dir, 'rubble_terrain.mat');
    if exist(f, 'file'), TR = load(f); end
    R = A.R;
    fig = new_fig('Small debris in rubble', [40, 40, 1750, 980]);
    cols = lines(4);
    % debris P_d per detector
    subplot(2, 3, 1);
    Y = [squeeze(A.Pd(1, 2, 1, :, 1)), squeeze(A.Pd(2, 2, 1, :, 1)), squeeze(A.Pd(1, 1, 1, :, 1)), squeeze(A.Pd(2, 1, 1, :, 1))];
    b = bar(Y, 'grouped');
    for k = 1:4, b(k).FaceColor = cols(k, :); end
    set(gca, 'XTickLabel', {'CA (mission)', 'CA, small window', 'CA + VI', 'oracle texture'}, 'FontSize', 10);
    xtickangle(15); ylim([0 1.15]); grid on;
    ylabel(sprintf('Debris P_d (%d pieces, 0.3 m^2)', A.n_targets(1, 1)));
    legend({'0.2 s, 3 mm, cued AF', '0.4 s, 3 mm, cued AF', '0.2 s, ideal navigation', '0.4 s, ideal navigation'}, ...
        'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 9);
    title(sprintf('K clutter (\\nu = %d), \\gamma = %d dB, %d false alarms per km^2', R.K_nu, R.gamma_dB, R.fa_km2));
    % discrete scatterers
    subplot(2, 3, 2);
    Y = zeros(2, 3);
    for iT = 1:2
        Y(iT, :) = [A.Pd(iT, 2, 1, 1, 1), A.Pd(iT, 2, 2, 1, 1), A.Pd_clutter_thr(iT, 2, 1, 1)];
    end
    b = bar(Y, 'grouped');
    for k = 1:3
        b(k).FaceColor = cols(k, :);
        text(b(k).XEndPoints, b(k).YEndPoints + 0.03, compose('%.2f', b(k).YData), ...
            'HorizontalAlignment', 'center', 'FontSize', 9);
    end
    set(gca, 'XTickLabel', {'0.2 s', '0.4 s'}, 'FontSize', 10); ylim([0 1.15]); grid on;
    ylabel('Debris P_d, 3 mm, cued AF, CA');
    legend({'no discrete scatterers', 'scatterers, threshold for 10 FA/km^2', 'scatterers, clutter threshold'}, ...
        'Location', 'northoutside', 'FontSize', 9);
    title(sprintf('%.0f scatterers/km^2, RCS median %d dBsm, \\sigma %d dB', A.n_scat_km2(1), R.scat_med_dBsm, R.scat_sigma_dB));
    % position against velocity-aiding accuracy
    subplot(2, 3, 3); hold on;
    nv = numel(R.sigma_v);
    mk = {'o', 's'}; cl = {'Debris', 'Survivor'};
    for iT = 1:2
        for ic = 1:2
            ls = {'-', '--'};
            plot(100 * R.sigma_v, 100 * squeeze(A.pos_med(iT, ic, 2:nv + 1)), [ls{iT}, mk{ic}], 'Color', cols(ic, :), ...
                'LineWidth', 1.8, 'MarkerFaceColor', cols(ic, :) * (iT == 1) + [1 1 1] * (iT == 2), ...
                'DisplayName', sprintf('%s, %.1f s, velocity aided', cl{ic}, R.T(iT)));
        end
    end
    yline(100 * A.pos_med(1, 2, 1), 'k-', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('survivor, 0.2 s, cued AF only: %.0f cm', 100 * A.pos_med(1, 2, 1)));
    yline(100 * A.pos_med(1, 2, end), 'k--', 'LineWidth', 1.2, ...
        'DisplayName', sprintf('survivor, 0.2 s, reference reflector: %.0f cm', 100 * A.pos_med(1, 2, end)));
    yline(100 * A.pos_ideal_med(1, 2), 'k:', 'LineWidth', 1.5, ...
        'DisplayName', sprintf('survivor, 0.2 s, ideal navigation: %.0f cm', 100 * A.pos_ideal_med(1, 2)));
    grid on; box on; xlabel('Velocity-aiding error per axis (cm/s)'); ylabel('Median position error (cm)');
    title('Absolute position under 3 mm sway'); legend('Location', 'northwest', 'FontSize', 8); set(gca, 'FontSize', 11);
    % terrain
    subplot(2, 3, 4); hold on;
    if ~isempty(TR)
        for j = 1:numel(TR.y_t)
            plot(TR.heights, TR.dy_pred(:, j), '-', 'Color', cols(j, :), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('ground range %.0f m: layover formula', TR.y_t(j)));
            plot(TR.heights, TR.dy_flat(:, j), 'o', 'Color', cols(j, :), 'MarkerFaceColor', cols(j, :), ...
                'MarkerSize', 7, 'HandleVisibility', 'off');
            plot(TR.heights, TR.dy_dem(:, j), 's', 'Color', cols(j, :), 'MarkerSize', 8, 'LineWidth', 1.5, ...
                'HandleVisibility', 'off');
        end
        plot(NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'simulated, imaged on flat ground');
        plot(NaN, NaN, 'ks', 'LineWidth', 1.5, 'DisplayName', 'simulated, imaged on its height');
        yline(-R.gate(1), 'k:', 'association gate', 'HandleVisibility', 'off');
    end
    grid on; box on; xlabel('Target height above the ground plane (m)'); ylabel('Ground-range error (m)');
    title('Targets on rubble heaps (UAV at 50 m)'); legend('Location', 'southwest', 'FontSize', 8); set(gca, 'FontSize', 11);
    % refocused statistic of the debris
    subplot(2, 3, 5); hold on;
    for iT = 1:2
        v = sort(A.stat_debris{iT, 1}(~isnan(A.stat_debris{iT, 1})));
        stairs(v, (1:numel(v)) / numel(A.stat_debris{iT, 1}), '-', 'Color', cols(iT, :), 'LineWidth', 2, ...
            'DisplayName', sprintf('%.1f s', R.T(iT)));
        xline(mean(A.thr_dB(iT, 2, 1, 1, :)), '--', 'Color', cols(iT, :), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('threshold, %.1f s', R.T(iT)));
    end
    xlim([8 25]);
    grid on; box on; xlabel('Refocused CA statistic at the debris (dB)'); ylabel('Fraction of debris below');
    title('Debris statistic against threshold (3 mm, cued AF)'); legend('Location', 'southeast'); set(gca, 'FontSize', 11);
    % summary
    subplot(2, 3, 6); axis off;
    txt = {'\bfSmall debris, terrain and position\rm', ''};
    txt{end+1} = sprintf('Debris P_d, cued AF, CA: %.2f (0.2 s) \\rightarrow %.2f (0.4 s)', A.Pd(1, 2, 1, 1, 1), A.Pd(2, 2, 1, 1, 1));
    txt{end+1} = sprintf('  texture-scale CFAR: %.2f (0.2 s), %.2f (0.4 s); oracle %.2f / %.2f', ...
        A.Pd(1, 2, 1, 2, 1), A.Pd(2, 2, 1, 2, 1), A.Pd(1, 2, 1, 4, 1), A.Pd(2, 2, 1, 4, 1));
    txt{end+1} = sprintf('  ideal navigation, CA: %.2f (0.2 s), %.2f (0.4 s)', A.Pd(1, 1, 1, 1, 1), A.Pd(2, 1, 1, 1, 1));
    txt{end+1} = sprintf('Survivor P_d, cued AF, CA: %.2f / %.2f', A.Pd(1, 2, 1, 1, 2), A.Pd(2, 2, 1, 1, 2));
    txt{end+1} = '';
    txt{end+1} = sprintf('Scatterers: %.0f confusers/km^2 at the clutter threshold (0.2 s, CA);', A.confusers_km2(1, 2, 1));
    txt{end+1} = sprintf('  debris P_d %.2f once the threshold admits only 10/km^2', A.Pd(1, 2, 2, 1, 1));
    txt{end+1} = '';
    if ~isempty(TR)
        txt{end+1} = sprintf('Terrain: a 3 m heap moves a target %.1f-%.1f m toward the track;', ...
            min(abs(TR.dy_flat(TR.heights == 3, :))), max(abs(TR.dy_flat(TR.heights == 3, :))));
        txt{end+1} = '  focus is unchanged; a height model removes the shift';
        txt{end+1} = '';
    end
    i1 = find(abs(R.sigma_v - 0.01) < 1e-9);
    txt{end+1} = sprintf('Survivor position: cued AF %.0f cm; aided to 1 cm/s %.0f cm,', 100 * A.pos_med(1, 2, 1), 100 * A.pos_med(1, 2, 1 + i1));
    txt{end+1} = sprintf('  perfect aiding %.0f cm, reference reflector %.0f cm', 100 * A.pos_med(1, 2, 2), 100 * A.pos_med(1, 2, end));
    text(-0.05, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('Small Debris in Rubble, Terrain and Absolute Position', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_Rubble.png'), 'Resolution', 150);
end

function out = ifelse(c, a, b)
    if c, out = a; else, out = b; end
end

function c = lines_k(k)
    L = lines(3);
    c = L(k, :);
end

function plot_buried(out_dir)
    B = load(fullfile(out_dir, 'buried_survivor_study.mat'));
    fig = new_fig('Buried survivor', [40, 40, 1700, 950]);
    cc = lines(4);
    df = B.delta_fine;
    d = B.delta(:);
    sv = B.sv;
    comm = @(f) cellfun(@(c) c.(f), B.comm);
    snr_axis = sprintf('Extra rubble loss \\Delta on the %s (dB)', B.survivor);

    % 1: Survivor uncoded BER, exact curves and simulated points
    subplot(2, 3, 1);
    semilogy(df, B.ber_exact(:, 2), '-', 'Color', cc(1, :), 'LineWidth', 2, 'DisplayName', 'NOMA, exact'); hold on;
    semilogy(df, B.ber_exact(:, 4), '-', 'Color', cc(2, :), 'LineWidth', 2, 'DisplayName', 'OMA, exact');
    % lower error bars clipped so a wide interval cannot go below zero on the log axis
    yN = comm('ber_u2_noma'); eN = comm('ber_ci_u2_noma');
    yO = comm('ber_u2_oma');  eO = comm('ber_ci_u2_oma');
    errorbar(d, yN, min(eN, 0.9 * yN), eN, 'o', 'Color', cc(1, :), 'MarkerFaceColor', cc(1, :), ...
        'LineWidth', 1.2, 'DisplayName', 'NOMA, simulated (95% CI)');
    errorbar(d, yO, min(eO, 0.9 * yO), eO, 's', 'Color', cc(2, :), 'MarkerFaceColor', cc(2, :), ...
        'LineWidth', 1.2, 'DisplayName', 'OMA, simulated (95% CI)');
    semilogy(df, B.ber_exact(:, 1), ':', 'Color', cc(1, :), 'LineWidth', 1.2, 'DisplayName', 'Rescue Team, NOMA (unchanged)');
    semilogy(df, B.ber_exact(:, 3), ':', 'Color', cc(2, :), 'LineWidth', 1.2, 'DisplayName', 'Rescue Team, OMA (unchanged)');
    grid on; box on; xlabel(snr_axis); ylabel('Uncoded BER');
    title(sprintf('Survivor uncoded BER at %.0f dBm (Eb/No %.1f dB)', B.P_tx_dBm, B.EbNo_op));
    legend('Location', 'southeast', 'FontSize', 8); set(gca, 'FontSize', 11);

    % 2: Survivor coded BLER (simulated) and exact outage
    subplot(2, 3, 2);
    semilogy(df, max(B.outage(:, 2), 1e-12), '--', 'Color', cc(1, :), 'LineWidth', 1.8, 'DisplayName', 'NOMA, exact outage'); hold on;
    semilogy(df, max(B.outage(:, 4), 1e-12), '--', 'Color', cc(2, :), 'LineWidth', 1.8, 'DisplayName', 'OMA, exact outage');
    bl = cell2mat(cellfun(@(c) c.bler(:).', B.comm, 'UniformOutput', false));
    bc = cell2mat(cellfun(@(c) c.bler_ci(:).', B.comm, 'UniformOutput', false));
    bf = comm('bler_plot_floor');
    cols = [2 4]; mk = {'o', 's'}; nm = {'NOMA', 'OMA'};
    for j = 1:2
        y = bl(:, cols(j)); e = bc(:, cols(j)); z = y == 0;
        errorbar(d(~z), y(~z), min(e(~z), 0.9 * y(~z)), e(~z), mk{j}, 'Color', cc(j, :), 'MarkerFaceColor', cc(j, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('%s, coded BLER simulated', nm{j}));
        if any(z)
            semilogy(d(z), bf(z), 'v', 'Color', cc(j, :), 'MarkerSize', 8, 'LineWidth', 1.2, ...
                'DisplayName', sprintf('%s, no block errors (drawn at 1/N)', nm{j}));
        end
    end
    grid on; box on; xlabel(snr_axis); ylabel('Block error rate / outage');
    title('Survivor coded link: BLER and exact outage');
    legend('Location', 'southeast', 'FontSize', 8); set(gca, 'FontSize', 11);

    % 3: Ergodic sum-rate, fixed split
    subplot(2, 3, 3); hold on;
    plot(df, B.sumrate_fixed(:, 1), '-', 'Color', cc(1, :), 'LineWidth', 2, 'DisplayName', 'NOMA \alpha = 0.2 / 0.8');
    plot(df, B.sumrate_fixed(:, 2), '-', 'Color', cc(2, :), 'LineWidth', 2, 'DisplayName', 'OMA, equal split');
    plot(d, comm('sumrate_noma'), 'o', 'Color', cc(1, :), 'MarkerFaceColor', cc(1, :), 'DisplayName', 'NOMA, simulated');
    plot(d, comm('sumrate_oma'), 's', 'Color', cc(2, :), 'MarkerFaceColor', cc(2, :), 'DisplayName', 'OMA, simulated');
    grid on; box on; xlabel(snr_axis); ylabel('Ergodic sum-rate (bit/s/Hz)');
    title('Sum-rate with the simulated (fixed) configuration');
    legend('Location', 'northeast', 'FontSize', 8); set(gca, 'FontSize', 11);

    % 4: Optimised NOMA vs optimised OMA
    subplot(2, 3, 4); hold on;
    nX = numel(B.rate_xi);
    ix = find(abs(B.rate_xi - B.xi_config) < 1e-12, 1);
    ix0 = find(B.rate_xi == 0, 1);
    cg = lines(numel(B.rate_R2_targets));
    for it = 1:numel(B.rate_R2_targets)
        plot(df, 100 * B.gain(:, (it-1)*nX + ix), '-', 'Color', cg(it, :), 'LineWidth', 2, ...
            'DisplayName', sprintf('R_2 = %g, \\xi = %g', B.rate_R2_targets(it), B.xi_config));
        plot(df, 100 * B.gain(:, (it-1)*nX + ix0), '--', 'Color', cg(it, :), 'LineWidth', 1.2, ...
            'DisplayName', sprintf('R_2 = %g, perfect SIC', B.rate_R2_targets(it)));
    end
    yline(0, 'k-', 'HandleVisibility', 'off');
    % Capped so the realistic-SIC curves stay readable; perfect-SIC curves that
    % run off the top are clipped, not dropped (values in the study log).
    ylim([-10 150]);
    text(0.02, 0.02, 'perfect-SIC curves clipped at 150 %', 'Units', 'normalized', ...
        'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
    grid on; box on; xlabel(snr_axis); ylabel('Rescue Team rate gain over best OMA (%)');
    title('Both schemes optimised, at a guaranteed Survivor rate R_2');
    legend('Location', 'northwest', 'FontSize', 8); set(gca, 'FontSize', 11);

    % 5: Radar sensing of the Survivor
    subplot(2, 3, 5);
    Pd = cellfun(@(s) s.Pd(sv), B.sense);
    Pd_alone = cellfun(@(s) s.Pd(1), B.sense_alone);
    snr_int = cellfun(@(s) s.snr_int_dB(sv), B.sense);
    ds = B.delta(:);
    if isfield(B, 'delta_sense'), ds = B.delta_sense(:); end   % sensing on its own (finer) grid
    hold on;
    plot(ds, Pd_alone, 's--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.6, 'MarkerFaceColor', [0.5 0.5 0.5], ...
        'DisplayName', 'Survivor alone (noise limit)');
    plot(ds, Pd, 'o-', 'Color', cc(1, :), 'LineWidth', 2, 'MarkerFaceColor', cc(1, :), ...
        'DisplayName', 'Full scene (sidelobe-artefact rule)');
    for k = find(mod(ds, 5) == 0).'   % integrated SNR above every 5 dB
        text(ds(k), min(max(Pd(k), Pd_alone(k)) + 0.07, 1.04), sprintf('%.0f dB', snr_int(k)), ...
            'HorizontalAlignment', 'center', 'FontSize', 8);
    end
    ylim([0 1.1]); grid on; box on; xlabel(snr_axis); ylabel('P_d (Survivor)');
    title({'Radar: Survivor echo through the rubble twice', '(labels: integrated SNR)'});
    legend('Location', 'southwest', 'FontSize', 8); set(gca, 'FontSize', 11);

    % 6: summary
    subplot(2, 3, 6); axis off;
    k0 = 1; k1 = numel(d);
    txt = {sprintf('\\bfExtra rubble loss on the Survivor, %.0f dBm\\rm', B.P_tx_dBm), ''};
    txt{end+1} = sprintf('Survivor SNR %.1f dB (baseline) to %.1f dB', B.snr_u2_fine_dB(1), B.snr_u2_fine_dB(end));
    txt{end+1} = 'Rescue Team, positions, beam and power unchanged';
    txt{end+1} = '';
    txt{end+1} = 'Survivor coded BLER, NOMA / OMA:';
    for k = [k0, ceil(k1/2), k1]
        txt{end+1} = sprintf('  \\Delta = %2.0f dB: %.2g / %.2g', d(k), bl(k, 2), bl(k, 4)); %#ok<AGROW>
    end
    txt{end+1} = '';
    txt{end+1} = 'Ergodic sum-rate NOMA / OMA (bit/s/Hz):';
    for k = [k0, ceil(k1/2), k1]
        txt{end+1} = sprintf('  \\Delta = %2.0f dB: %.2f / %.2f', d(k), B.comm{k}.sumrate_noma, B.comm{k}.sumrate_oma); %#ok<AGROW>
    end
    txt{end+1} = '';
    txt{end+1} = 'Radar P_d of the Survivor, full scene (alone):';
    for k = find(ismember(ds, d)).'
        txt{end+1} = sprintf('  \\Delta = %2.0f dB: %.2f (%.2f)', ds(k), Pd(k), Pd_alone(k)); %#ok<AGROW>
    end
    text(-0.05, 1, txt, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
    sgtitle('Buried Survivor: NOMA vs OMA as the Survivor''s Link Weakens', 'FontSize', 16, 'FontWeight', 'bold');
    exportgraphics(fig, fullfile(out_dir, 'x6GNOMA_ISAC_BuriedSurvivor.png'), 'Resolution', 150);
end
