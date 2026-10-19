function paper_figures(which)
% PAPER_FIGURES Figures for paper 1 (6-page IEEE conference), from the saved datasets only.
%
%   paper_figures          - all figures
%   paper_figures(k)       - plot k of the list below (1..8)
%
%   Main figures go to paper/figures/figN_<name>, supplementary ones to
%   paper/supplementary/figSN_<name>, each as .pdf (vector) and .png
%   (300 dpi). IEEE style: Times, 8 pt, single column 3.5 in or double
%   column 7.16 in. Colours follow the entity in every figure: NOMA blue,
%   OMA orange, RSMA aqua; Survivor red, Vehicle violet, Debris green. Each
%   series also has its own marker or line style, so the figures read in
%   greyscale. No simulation is run; every value comes from results/*.mat.
%
%     k  paper figure  content                                   data
%     1  Fig. 1        system geometry and processing chain      (drawn)
%     2  Fig. 2        coded reliability, ten-seed paired result results.mat, headline_uncertainty.mat
%     3  Fig. 3        rate regions and SIC sensitivity          results.mat (rate_study)
%     5  Fig. 4        burial: link, rate gain and detection     buried_survivor_study.mat
%     7  Fig. 5        whole-area search                         strip_mission.mat, strip_mission_K.mat
%     4  Fig. S1       noise-limited sensing against the CRB     results.mat (sweep)
%     6  Fig. S2       clutter, integration time and autofocus   clutter_study.mat, sar_study_1..6.mat
%     8  Fig. S3       robustness: impairments, 3GPP channel     impairment_study.mat, a2g_channel_study.mat
%     9  Figs. S4-S8   copies of the study figures in results/   plot_studies (run it first)

    if nargin < 1
        which = 1:9;
    end
    root = fileparts(mfilename('fullpath'));
    res_dir = fullfile(root, 'results');
    out = fullfile(root, 'paper', 'figures');
    sup = fullfile(root, 'paper', 'supplementary');
    if ~exist(out, 'dir'), mkdir(out); end
    if ~exist(sup, 'dir'), mkdir(sup); end
    S = style();
    for k = which(:).'
        switch k
            case 1, fig1(out, S);
            case 2, fig2(out, S, res_dir);
            case 3, fig3(out, S, res_dir);
            case 4, fig4(sup, S, res_dir);
            case 5, fig5(out, S, res_dir);
            case 6, fig6(sup, S, res_dir);
            case 7, fig7(out, S, res_dir);
            case 8, fig8(sup, S, res_dir);
            case 9, study_copies(sup, res_dir);
        end
        fprintf('plot %d written\n', k);
    end
end

%% ---------------------------------------------------------------- Figs. S4-S8
function study_copies(sup, res_dir)
% The supplementary study figures are the project's own (plot_studies), copied
% so that the supplement always shows the current results/ figures.
    map = {'figS4_link_code_interleaving_otfs_afdm', 'LinkStudy';
           'figS5_rsma_sdma_csit', 'RSMA_MISO';
           'figS6_terrain_rubble_aiding', 'Rubble';
           'figS7_hardware_impairments_full', 'ImpairmentStudy';
           'figS8_3gpp_channel_hardware_full', 'ChannelHardware'};
    for k = 1:size(map, 1)
        src = fullfile(res_dir, ['x6GNOMA_ISAC_', map{k, 2}, '.png']);
        if ~isfile(src), error('paper_figures:Missing', 'Missing study figure %s (run plot_studies).', src); end
        copyfile(src, fullfile(sup, [map{k, 1}, '.png']));
    end
end

%% ---------------------------------------------------------------- style
function S = style()
    S.font = 'Times New Roman';
    S.fs = 8;                 % axis and label text
    S.fs_small = 7;           % legends, annotations
    S.lw = 1.0;
    S.ms = 3.5;
    S.col1 = 3.5;             % single column width (in)
    S.col2 = 7.16;            % double column width (in)
    hex = @(h) sscanf(h(2:end), '%2x%2x%2x', [1 3]) / 255;
    S.noma = hex('#2a78d6'); S.oma = hex('#eb6834'); S.rsma = hex('#1baf7a');
    S.surv = hex('#e34948'); S.veh = hex('#4a3aa7'); S.deb = hex('#008300');
    S.ink = [0.04 0.04 0.04]; S.muted = [0.42 0.42 0.40]; S.grid = [0.85 0.85 0.83];
    % sequential blue for ordered magnitudes (transmit power, required rate)
    S.seq = [hex('#9ec5f0'); hex('#4a8fdc'); hex('#1d4f91')];
end

function fig = newfig(S, w, h)
    fig = figure('Units', 'inches', 'Position', [1 1 w h], 'Color', 'w', 'Visible', 'off', ...
        'PaperPositionMode', 'auto');
    if isprop(fig, 'Theme'), fig.Theme = 'light'; end      % batch MATLAB defaults to dark
    set(fig, 'DefaultAxesFontName', S.font, 'DefaultAxesFontSize', S.fs, ...
        'DefaultTextFontName', S.font, 'DefaultTextFontSize', S.fs, ...
        'DefaultLegendFontName', S.font, 'DefaultLegendFontSize', S.fs_small, ...
        'DefaultLineLineWidth', S.lw, 'DefaultLineMarkerSize', S.ms, ...
        'DefaultAxesLineWidth', 0.5, 'DefaultAxesBox', 'on', ...
        'DefaultAxesXColor', S.ink, 'DefaultAxesYColor', S.ink, ...
        'DefaultAxesGridColor', S.grid, 'DefaultAxesGridAlpha', 1, ...
        'DefaultAxesMinorGridColor', S.grid, 'DefaultAxesMinorGridAlpha', 0.6, ...
        'DefaultAxesTickLength', [0.015 0.015], 'DefaultAxesColor', 'w', ...
        'DefaultTextColor', S.ink, 'DefaultAxesTitleFontWeight', 'bold', ...
        'DefaultAxesTitleFontSizeMultiplier', 1, 'DefaultAxesLabelFontSizeMultiplier', 1);
end

function save_fig(fig, out, name)
    exportgraphics(fig, fullfile(out, [name, '.pdf']), 'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(fig, fullfile(out, [name, '.png']), 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig);
end

function plabel(ax, s)
    title(ax, s, 'FontWeight', 'bold', 'FontSize', 8);
    ax.TitleHorizontalAlignment = 'left';
end

function ax = tile(tl, span)
% the next tile, optionally spanning [rows cols]
    if nargin < 2, ax = nexttile(tl); else, ax = nexttile(tl, span); end
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
end

%% ---------------------------------------------------------------- Fig. 1
function fig1(out, S)
% (a) side view of the scene, (b) processing chain. Drawn, no data.
    fig = newfig(S, S.col2, 2.75);
    % (a) geometry ----------------------------------------------------
    ax = axes(fig, 'Position', [0.005 0.02 0.43 0.96]); hold(ax, 'on'); axis(ax, 'off');
    xlim(ax, [-14 172]); ylim(ax, [-30 72]);
    plot(ax, [-12 170], [0 0], '-', 'Color', S.ink, 'LineWidth', 0.8);
    g = [85.4, 111.8, 151.3];                         % ground ranges (m)
    patch(ax, g(2) + [-13 0 13], [0 7.5 0], [0.80 0.78 0.74], 'EdgeColor', 'none');
    uav = [0 50];
    % radio links (dashed, to the two terminals) and radar echoes (dotted, to
    % the three targets), drawn from slightly separated points of the UAV
    for k = 1:2
        plot(ax, [uav(1) g(k)], [uav(2) 4.5], '--', 'Color', S.noma, 'LineWidth', 0.9);
    end
    for k = 1:3
        plot(ax, [uav(1) + 2 g(k) + 2], [uav(2) - 3 1.5], ':', 'Color', S.muted, 'LineWidth', 1.0);
    end
    plot(ax, [0 0], [0 50], ':', 'Color', S.muted, 'LineWidth', 0.6);
    text(ax, 2, 25, '50 m', 'FontSize', S.fs_small, 'Color', S.muted);
    plot(ax, uav(1), uav(2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', S.ink, 'MarkerEdgeColor', S.ink);
    quiver(ax, 6, 56, 22, 0, 0, 'Color', S.ink, 'LineWidth', 0.8, 'MaxHeadSize', 0.9);
    text(ax, 1, 63, 'UAV, 28 GHz, 0.5 W', 'FontSize', S.fs_small, 'FontWeight', 'bold');
    text(ax, 30, 56, '15 m/s', 'FontSize', S.fs_small);
    plot(ax, g(1), 2.5, 's', 'MarkerSize', 6, 'MarkerFaceColor', S.veh, 'MarkerEdgeColor', 'w');
    plot(ax, g(2), 2.5, 'o', 'MarkerSize', 6, 'MarkerFaceColor', S.surv, 'MarkerEdgeColor', 'w');
    plot(ax, g(3), 2.5, '^', 'MarkerSize', 6, 'MarkerFaceColor', S.deb, 'MarkerEdgeColor', 'w');
    lab = {{'Vehicle +', 'Rescue Team', '99 m, 5 m^2'}, ...
           {'Survivor (buried)', 'terminal + target', '122 m, 1 m^2', 'rubble 8.2 + \Delta dB:', 'link once, echo twice'}};
    lx = [g(1) + 4, g(2) - 4]; ha = {'right', 'left'};
    for k = 1:2
        text(ax, lx(k), -4, lab{k}, 'FontSize', S.fs_small, 'HorizontalAlignment', ha{k}, ...
            'VerticalAlignment', 'top');
    end
    text(ax, g(3), 7, {'Debris', '159 m, 0.3 m^2'}, 'FontSize', S.fs_small, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
    plot(ax, [92 104], [66 66], '--', 'Color', S.noma, 'LineWidth', 0.9);
    text(ax, 106, 66, 'NOMA radio link', 'FontSize', S.fs_small);
    plot(ax, [92 104], [59 59], ':', 'Color', S.muted, 'LineWidth', 1.0);
    text(ax, 106, 59, 'radar echo (same frame)', 'FontSize', S.fs_small);
    text(ax, -12, 70, '(a)', 'FontWeight', 'bold');
    text(ax, 2, -24, {'slant ranges;', 'side view,', 'not to scale'}, 'FontSize', 6, 'Color', S.muted, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

    % (b) processing chain --------------------------------------------
    ax = axes(fig, 'Position', [0.445 0.02 0.55 0.96]); hold(ax, 'on'); axis(ax, 'off');
    xlim(ax, [0 1]); ylim(ax, [0 1]);
    text(ax, 0.0, 0.985, '(b)', 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    B = struct('x', {}, 'y', {}, 'w', {}, 'h', {}, 't', {}, 'c', {});
    B(1) = blk(0.00, 0.30, 0.29, 0.40, {'\bfTransmitter', '\rm NOMA: \surd0.8 s_S + \surd0.2 s_R', '\rm QPSK each, 342 data SC', '\rm 114 pilots, 512-IFFT', '\rm cyclic prefix 128'}, S.noma);
    B(2) = blk(0.355, 0.56, 0.285, 0.33, {'\bfComm channels', '\rm Rician K = 10 / 5 dB', '\rm Jakes, f_D = 1.40 kHz', '\rm burial \Delta, AWGN'}, S.noma);
    B(3) = blk(0.355, 0.08, 0.285, 0.38, {'\bfRadar echoes', '\rm delay, Doppler, 8-el. array', '\rm ground clutter (\gamma)', '\rm burial 2\Delta, noise'}, S.muted);
    B(4) = blk(0.705, 0.70, 0.295, 0.27, {'\bfComm receivers', '\rm LS + ZF, LLR, Viterbi', '\rm Rescue: SIC (residual \xi)'}, S.noma);
    B(5) = blk(0.705, 0.355, 0.295, 0.31, {'\bfShort frame (1.6 ms)', '\rm range gates, R-D FFT', '\rm 10 beams, CA-CFAR', '\rm ground position'}, S.muted);
    B(6) = blk(0.705, 0.02, 0.295, 0.30, {'\bfFocused (0.2 s)', '\rm backprojection, 64', '\rm sub-aperture autofocus', '\rm CFAR, search mission'}, S.muted);
    for k = 1:numel(B)
        rectangle(ax, 'Position', [B(k).x B(k).y B(k).w B(k).h], 'Curvature', 0.08, ...
            'EdgeColor', B(k).c, 'LineWidth', 0.9, 'FaceColor', [1 1 1]);
        text(ax, B(k).x + 0.012, B(k).y + B(k).h - 0.02, B(k).t, 'FontSize', 6.5, ...
            'VerticalAlignment', 'top', 'Interpreter', 'tex');
    end
    arrow(fig, ax, [0.29 0.50], [0.355 0.725], S.ink);
    arrow(fig, ax, [0.29 0.50], [0.355 0.27], S.ink);
    arrow(fig, ax, [0.64 0.725], [0.705 0.835], S.ink);
    arrow(fig, ax, [0.64 0.30], [0.705 0.51], S.ink);
    arrow(fig, ax, [0.64 0.22], [0.705 0.17], S.ink);
    save_fig(fig, out, 'fig1_system_and_processing');
end

function b = blk(x, y, w, h, t, c)
    b = struct('x', x, 'y', y, 'w', w, 'h', h, 't', {t}, 'c', c);
end

function arrow(fig, ax, p1, p2, c)
% Arrow between data points of an axes, drawn as a figure annotation.
    pos = ax.Position; xl = ax.XLim; yl = ax.YLim;
    fx = @(x) pos(1) + (x - xl(1)) / diff(xl) * pos(3);
    fy = @(y) pos(2) + (y - yl(1)) / diff(yl) * pos(4);
    annotation(fig, 'arrow', [fx(p1(1)) fx(p2(1))], [fy(p1(2)) fy(p2(2))], 'Color', c, ...
        'LineWidth', 0.7, 'HeadLength', 5, 'HeadWidth', 5);
end

%% ---------------------------------------------------------------- Fig. 2
function fig2(out, S, res_dir)
    L = load(fullfile(res_dir, 'results.mat'), 'res');
    res = L.res;
    H = load(fullfile(res_dir, 'headline_uncertainty.mat'));
    fig = newfig(S, S.col1, 3.85);
    tl = tiledlayout(fig, 7, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) coded BLER against Eb/No, with the exact outage (4 of 7 rows)
    ax = tile(tl, [4 1]);
    E = res.EbNo(:);
    spec = {2, S.noma, 'o', 'Survivor, NOMA', true; 4, S.oma, 's', 'Survivor, OMA', true; ...
            1, S.noma, '^', 'Rescue Team, NOMA', false; 3, S.oma, 'v', 'Rescue Team, OMA', false};
    h = gobjects(1, 5);
    for k = 1:4
        c = spec{k, 1}; col = spec{k, 2};
        y = res.bler(:, c); e = res.bler_ci(:, c); z = y <= 0; y(z) = NaN;
        if spec{k, 5}, fc = col; else, fc = 'w'; end
        h(k) = errorbar(ax, E, y, min(e, 0.9 * y), e, ['-', spec{k, 3}], 'Color', col, ...
            'MarkerFaceColor', fc, 'CapSize', 2, 'LineWidth', S.lw);
        plot(ax, E, res.outage(:, c), ':', 'Color', col, 'LineWidth', 0.9);
    end
    h(5) = plot(ax, NaN, NaN, ':', 'Color', S.ink, 'LineWidth', 0.9);
    set(ax, 'YScale', 'log'); ylim(ax, [1e-6 1]); xlim(ax, [0 31]);
    xline(ax, res.op.EbNo_dB, '-', '27 dBm', 'Color', S.muted, 'LineWidth', 0.6, 'FontSize', S.fs_small, ...
        'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'left');
    xlabel(ax, 'E_b/N_0 of the Rescue Team link (dB)'); ylabel(ax, 'Coded BLER');
    lg = legend(ax, h, [spec(:, 4).', {'exact outage'}], 'Location', 'southoutside', 'NumColumns', 3, 'Box', 'off');
    lg.ItemTokenSize = [14 18];
    plabel(ax, '(a)');

    % (b) ten independent seeds at the operating point, paired (3 of 7 rows)
    ax = tile(tl, [3 1]);
    P = H.Surv.per_seed * 1e3;              % [seeds x (NOMA, OMA)]
    n = size(P, 1); x = 1:n;
    for i = 1:n
        plot(ax, [x(i) x(i)], P(i, :), '-', 'Color', S.grid, 'LineWidth', 1.2);
    end
    plot(ax, x, P(:, 2), 's', 'Color', S.oma, 'MarkerFaceColor', S.oma, 'MarkerSize', 4.5);
    plot(ax, x, P(:, 1), 'o', 'Color', S.noma, 'MarkerFaceColor', S.noma, 'MarkerSize', 4.5);
    yline(ax, 1e3 * H.Surv.bler(2), '--', 'Color', S.oma, 'LineWidth', 0.8);
    yline(ax, 1e3 * H.Surv.bler(1), '--', 'Color', S.noma, 'LineWidth', 0.8);
    % legend keys: the per-seed marker with the pooled (dashed) line. The pooled
    % ratio and its interval are in the caption and the text.
    h2 = plot(ax, NaN, NaN, '--o', 'Color', S.noma, 'MarkerFaceColor', S.noma, 'MarkerSize', 4.5, 'LineWidth', 0.8);
    h1 = plot(ax, NaN, NaN, '--s', 'Color', S.oma, 'MarkerFaceColor', S.oma, 'MarkerSize', 4.5, 'LineWidth', 0.8);
    xlim(ax, [0.4 n + 0.6]); ylim(ax, [0 14]);           % headroom: the legend sits above the data
    set(ax, 'XTick', x, 'XTickLabel', arrayfun(@(s) sprintf('%d', s), H.Surv.seeds, 'UniformOutput', false));
    xtickangle(ax, 0);
    xlabel(ax, sprintf('Independent seed (%d frames each)', H.Surv.frames / n));
    ylabel(ax, 'Survivor BLER (\times10^{-3})');
    legend(ax, [h2 h1], {sprintf('NOMA, pooled %.2f', 1e3 * H.Surv.bler(1)), ...
        sprintf('OMA, pooled %.2f', 1e3 * H.Surv.bler(2))}, 'Location', 'north', 'Orientation', 'horizontal');
    grid(ax, 'off'); set(ax, 'YGrid', 'on');
    plabel(ax, '(b)');
    save_fig(fig, out, 'fig2_coded_reliability');
end

%% ---------------------------------------------------------------- Fig. 3
function fig3(out, S, res_dir)
    L = load(fullfile(res_dir, 'results.mat'), 'res', 'cfg');
    st = L.res.rate_study; cfg = L.cfg;
    ip = find(abs(st.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1);
    ix0 = find(st.xi == 0, 1); ixn = find(abs(st.xi - cfg.xi) < 1e-12, 1);
    fig = newfig(S, S.col1, 4.0);
    tl = tiledlayout(fig, 7, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) rate regions at 27 dBm (4 of 7 rows, with its legend)
    ax = tile(tl, [4 1]);
    r = st.region{ip}; fx = st.fixed{ip};
    % OMA drawn wide underneath: NOMA at xi = 0.01 and RSMA lie almost on it
    h(1) = plot(ax, r.r2_grid, r.r1_oma, '-', 'Color', S.oma, 'LineWidth', 2.6);
    h(2) = plot(ax, r.r2_grid, r.r1_noma(ix0, :), '--', 'Color', S.noma, 'LineWidth', 1.0);
    h(3) = plot(ax, r.r2_grid, r.r1_noma(ixn, :), '-', 'Color', S.noma, 'LineWidth', 0.9);
    h(4) = plot(ax, r.r2_grid, r.r1_rsma(ixn, :), ':', 'Color', S.rsma, 'LineWidth', 1.4);
    h(5) = plot(ax, fx.noma(1), fx.noma(2), 'p', 'MarkerSize', 8, 'MarkerFaceColor', S.noma, 'MarkerEdgeColor', S.ink);
    h(6) = plot(ax, fx.oma(1), fx.oma(2), 's', 'MarkerSize', 5, 'MarkerFaceColor', S.oma, 'MarkerEdgeColor', S.ink);
    xlabel(ax, 'Survivor rate R_2 (bit/data RE)'); ylabel(ax, 'Rescue Team rate R_1 (bit/data RE)');
    legend(ax, h, {'OMA, optimised', 'NOMA, optimised, \xi = 0', sprintf('NOMA, optimised, \\xi = %g', cfg.xi), ...
        sprintf('RSMA, \\xi = %g', cfg.xi), 'NOMA, fixed \alpha (Gaussian)', 'OMA, equal split (Gaussian)'}, ...
        'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off');
    xl = xlim(ax); xlim(ax, [0 xl(2)]); yl = ylim(ax); ylim(ax, [0 yl(2)]);
    text(ax, 0.98, 0.97, sprintf('%.0f dBm (E_b/N_0 %.1f dB)', st.ptx_dBm(ip), st.EbNo_dB(ip)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', S.fs_small);
    text(ax, 0.4, 2.3, {'OMA, NOMA (\xi = 0.01) and', 'RSMA nearly coincide'}, 'FontSize', S.fs_small, ...
        'Color', S.muted, 'VerticalAlignment', 'middle');
    plabel(ax, '(a)');

    % (b) Rescue Team rate gain at R2 = 1 against the SIC residual (3 of 7 rows)
    ax = tile(tl, [3 1]);
    it = find(abs(st.R2_targets - 1) < 1e-9, 1);
    mk = {'o', 's', 'd'};
    np = numel(st.ptx_dBm); g0 = zeros(1, np);
    for p = 1:np
        g = 100 * st.gain(:, p, it); g0(p) = g(1);
        plot(ax, 1:numel(st.xi), g, ['-', mk{p}], 'Color', S.seq(p, :), 'MarkerFaceColor', S.seq(p, :));
    end
    % direct labels at xi = 0, where the curves are apart (nudged >= 9 % apart)
    [ys, ord] = sort(g0);
    for p = 2:np, ys(p) = max(ys(p), ys(p - 1) + 9); end
    for p = 1:np
        text(ax, 0.8, ys(p), sprintf('%.0f dBm', st.ptx_dBm(ord(p))), 'FontSize', S.fs_small, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    end
    yline(ax, 0, '-', 'Color', S.ink, 'LineWidth', 0.6);
    set(ax, 'XTick', 1:numel(st.xi), 'XTickLabel', {'0', '10^{-3}', '0.01', '0.03', '0.1'});
    xlim(ax, [0.05 numel(st.xi) + 0.3]);
    xlabel(ax, 'SIC residual \xi'); ylabel(ax, 'R_1 gain over optimised OMA (%)');
    text(ax, 0.98, 0.97, 'R_2 = 1 bit/data RE; RSMA coincides', 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', S.fs_small);
    plabel(ax, '(b)');
    save_fig(fig, out, 'fig3_rate_regions_sic');
end

%% ---------------------------------------------------------------- Fig. 4
function fig4(out, S, res_dir)
    L = load(fullfile(res_dir, 'results.mat'), 'res', 'cfg');
    sw = L.res.sweep; cfg = L.cfg;
    ip = find(abs(sw.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1);
    R = sw.range_m(:);
    tgt = target_spec(S, sw.rcs);
    fig = newfig(S, S.col1, 4.5);
    tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax = tile(tl);
    hk = gobjects(1, numel(sw.rcs));
    for k = 1:numel(sw.rcs)
        hk(k) = plot(ax, R, sw.Pd(:, ip, k), ['-', tgt(k).mk], 'Color', tgt(k).c, 'MarkerFaceColor', tgt(k).c);
        if isfield(sw, 'Pd_fixed')              % the configured fixed sector, same draws
            plot(ax, R, sw.Pd_fixed(:, ip, k), ['--', tgt(k).mk], 'Color', tgt(k).c, 'MarkerFaceColor', 'w');
        end
    end
    % the label sits mid-axis, where every curve is at 0 or 1
    yline(ax, 0.9, ':', 'P_d = 0.9', 'Color', S.muted, 'FontSize', S.fs_small, 'LabelHorizontalAlignment', 'center', ...
        'LabelVerticalAlignment', 'bottom');
    ylim(ax, [0 1.05]); xlim(ax, [50 570]);
    xlabel(ax, 'Slant range (m)'); ylabel(ax, 'Detection probability P_d');
    % legend below the axes: inside, it would hide the fixed sector's edges
    hh = hk; nm = {tgt.name};
    if isfield(sw, 'Pd_fixed')
        hh = [hh, plot(ax, NaN, NaN, '-', 'Color', S.muted), plot(ax, NaN, NaN, '--', 'Color', S.muted)];
        nm = [nm, {'sector re-aimed', 'fixed sector'}];
    end
    legend(ax, hh, nm, 'Location', 'southoutside', 'NumColumns', 3, 'Box', 'off');
    plabel(ax, '(a)');

    ax = tile(tl);
    for k = 1:numel(sw.rcs)
        ok = sw.Pd(:, ip, k) >= 0.5;
        y = 100 * sw.rmse_range(:, ip, k); y(~ok) = NaN;
        plot(ax, R, y, ['-', tgt(k).mk], 'Color', tgt(k).c, 'MarkerFaceColor', tgt(k).c);
        c = 100 * sw.crb_range(:, ip, k); c(~ok) = NaN;
        plot(ax, R, c, '--', 'Color', tgt(k).c, 'LineWidth', 0.8);
    end
    set(ax, 'YScale', 'log'); xlim(ax, [50 570]); ylim(ax, [0.05 30]);
    xlabel(ax, 'Slant range (m)'); ylabel(ax, 'Range RMSE (cm)');
    text(ax, 0.98, 0.04, {'solid: RMSE of detections (P_d \geq 0.5)', 'dashed: CRB'}, 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
        'FontSize', S.fs_small, 'BackgroundColor', 'w', 'Margin', 0.5);
    plabel(ax, '(b)');
    save_fig(fig, out, 'figS1_noise_limited_sensing');
end

function t = target_spec(S, rcs)
    for k = 1:numel(rcs)
        switch rcs(k)
            case 0.3, t(k) = struct('name', 'Debris, 0.3 m^2', 'c', S.deb, 'mk', '^'); %#ok<AGROW>
            case 1,   t(k) = struct('name', 'Survivor, 1 m^2', 'c', S.surv, 'mk', 'o'); %#ok<AGROW>
            case 5,   t(k) = struct('name', 'Vehicle, 5 m^2', 'c', S.veh, 'mk', 's'); %#ok<AGROW>
        end
    end
end

%% ---------------------------------------------------------------- Fig. 5
function fig5(out, S, res_dir)
    B = load(fullfile(res_dir, 'buried_survivor_study.mat'));
    d = B.delta(:); df = B.delta_fine(:);
    nX = numel(B.rate_xi);
    fig = newfig(S, S.col2, 2.05);
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) Survivor coded BLER and exact outage
    ax = tile(tl);
    bl = cellfun(@(c) c.bler(2), B.comm); bo = cellfun(@(c) c.bler(4), B.comm);
    cl = cellfun(@(c) c.bler_ci(2), B.comm); co = cellfun(@(c) c.bler_ci(4), B.comm);
    h1 = errorbar(ax, d, bl, min(cl, 0.9 * bl), cl, 'o', 'Color', S.noma, 'MarkerFaceColor', S.noma, 'CapSize', 2);
    h2 = errorbar(ax, d, bo, min(co, 0.9 * bo), co, 's', 'Color', S.oma, 'MarkerFaceColor', S.oma, 'CapSize', 2);
    plot(ax, df, B.outage(:, 2), '-', 'Color', S.noma, 'LineWidth', 0.9);
    plot(ax, df, B.outage(:, 4), '-', 'Color', S.oma, 'LineWidth', 0.9);
    set(ax, 'YScale', 'log'); ylim(ax, [1e-3 1]); xlim(ax, [-1 21]);
    xlabel(ax, 'Extra rubble loss \Delta (dB)'); ylabel(ax, 'Survivor coded BLER');
    legend(ax, [h1 h2], {'NOMA', 'OMA'}, 'Location', 'southeast');
    text(ax, 0.03, 0.80, {'markers: simulated', 'lines: exact outage'}, 'Units', 'normalized', ...
        'FontSize', S.fs_small, 'VerticalAlignment', 'top');
    plabel(ax, '(a)');

    % (b) optimised Rescue Team rate gain at a guaranteed Survivor rate
    ax = tile(tl);
    ixn = find(abs(B.rate_xi - B.xi_config) < 1e-12, 1); ix0 = find(B.rate_xi == 0, 1);
    mk = {'o', 's', 'd'}; hh = gobjects(1, 4);
    for it = 1:numel(B.rate_R2_targets)
        g = 100 * B.gain(:, (it - 1) * nX + ixn);
        hh(it) = plot(ax, df, g, ['-', mk{it}], 'Color', S.seq(it, :), 'MarkerFaceColor', S.seq(it, :), 'MarkerSize', 3);
    end
    it1 = find(abs(B.rate_R2_targets - 1) < 1e-9, 1);
    hh(4) = plot(ax, df, 100 * B.gain(:, (it1 - 1) * nX + ix0), '--', 'Color', S.muted, 'LineWidth', 0.9);
    yline(ax, 5, ':', '5 %', 'Color', S.ink, 'FontSize', S.fs_small, 'LabelHorizontalAlignment', 'left');
    yline(ax, 0, '-', 'Color', S.ink, 'LineWidth', 0.5);
    ylim(ax, [-5 100]); xlim(ax, [-1 21]);
    xlabel(ax, 'Extra rubble loss \Delta (dB)'); ylabel(ax, 'R_1 gain over optimised OMA (%)');
    legend(ax, hh, [arrayfun(@(r) sprintf('R_2 = %g', r), B.rate_R2_targets, 'UniformOutput', false), ...
        {'R_2 = 1, \xi = 0'}], 'Location', 'northwest');
    text(ax, 0.03, 0.40, sprintf('solid: \\xi = %g', B.xi_config), 'Units', 'normalized', 'FontSize', S.fs_small);
    plabel(ax, '(b)');

    % (c) radar detection of the Survivor: full scene and alone
    ax = tile(tl);
    ds = d;
    if isfield(B, 'delta_sense'), ds = B.delta_sense(:); end   % sensing on its own 1 dB grid
    pf = cellfun(@(s) s.Pd(B.sv), B.sense); pa = cellfun(@(s) s.Pd(1), B.sense_alone);
    [d_rule, d_noise] = burial_limits(B, ds, pa);
    % shaded: where the full-scene detector's sidelobe-artefact rule rejects
    % the Survivor (defined in the caption)
    patch(ax, [d_rule 21 21 d_rule], [-0.05 -0.05 1.1 1.1], [0.93 0.93 0.91], 'EdgeColor', 'none');
    h1 = plot(ax, ds, pf, '-o', 'Color', S.surv, 'MarkerFaceColor', S.surv, 'MarkerSize', 2.5);
    h2 = plot(ax, ds, pa, '--s', 'Color', S.surv, 'MarkerFaceColor', 'w', 'MarkerSize', 2.5);
    % noise-limited degradation (the Survivor alone through P_d = 0.5), not a cutoff
    xline(ax, d_noise, ':', 'Color', S.ink);
    text(ax, d_noise + 0.3, 0.86, {'noise-', 'limited', 'degradation'}, 'FontSize', 6.5, 'VerticalAlignment', 'middle');
    ylim(ax, [-0.05 1.1]); xlim(ax, [-1 21]);
    xlabel(ax, 'Extra rubble loss \Delta (dB)'); ylabel(ax, sprintf('Survivor P_d (%d frames)', B.sense{1}.frames));
    lg = legend(ax, [h1 h2], {'full scene', 'Survivor only'}, 'Location', 'east');
    lg.ItemTokenSize = [15 18];
    set(ax, 'Layer', 'top');
    plabel(ax, '(c)');
    save_fig(fig, out, 'fig4_burial_tradeoff');
end

function [d_rule, d_noise] = burial_limits(B, ds, pa)
% Where the full-scene rule starts rejecting the Survivor (buried_survivor_study
% records it), and where the Survivor alone falls through P_d = 0.5.
    d_rule = 9.1;                               % older result files: the 2026-10-14 value
    if isfield(B, 'delta_rule'), d_rule = B.delta_rule; end
    k = find(pa < 0.5, 1);
    d_noise = NaN;
    if ~isempty(k) && k > 1
        d_noise = interp1(pa([k - 1, k]), ds([k - 1, k]), 0.5);
    end
end

%% ---------------------------------------------------------------- Fig. 6
function fig6(out, S, res_dir)
    C = load(fullfile(res_dir, 'clutter_study.mat'));
    Q = cell(1, 6);
    for p = 1:6, Q{p} = load(fullfile(res_dir, sprintf('sar_study_%d.mat', p))); end
    T = Q{1}.T_list; iG = find(Q{1}.gammas == -15); ia = find(Q{1}.af_g == -15);
    tg = {'Survivor', 'Vehicle', 'Debris'}; col = {S.surv, S.veh, S.deb}; mk = {'o', 's', '^'};
    i8 = find(strcmp(C.scr_names, '8 elements'), 1);
    fig = newfig(S, S.col2, 2.5);

    % (a) SCR against integration time
    ax = axes(fig, 'Position', [0.055 0.17 0.27 0.76]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    t_frame = 1e3 * 256 * 640 / 100e6;           % one frame, ms
    h = gobjects(1, 3);
    for k = 1:3
        f = squeeze(Q{k}.SCR(1, 1:numel(T), iG)); s = squeeze(Q{k + 3}.SCR(1, 1:numel(T), iG));
        s(T > 0.3) = NaN;                       % 0.4 s side-looking cell finer than the clutter grid
        h(k) = plot(ax, 1e3 * T, f, ['-', mk{k}], 'Color', col{k}, 'MarkerFaceColor', col{k});
        plot(ax, 1e3 * T, s, ['--', mk{k}], 'Color', col{k}, 'MarkerFaceColor', 'w');
        plot(ax, t_frame, C.SCR_dB(i8, k), mk{k}, 'Color', col{k}, 'MarkerFaceColor', col{k}, 'MarkerSize', 5);
    end
    set(ax, 'XScale', 'log'); xlim(ax, [1 600]); ylim(ax, [-8 32]);
    set(ax, 'XTick', [1.64 10 50 100 200 400], 'XTickLabel', {'1.6', '10', '50', '100', '200', '400'});
    xlabel(ax, 'Coherent integration time (ms)'); ylabel(ax, 'SCR at the target (dB), \gamma = -15 dB');
    legend(ax, h, tg, 'Location', 'northwest');
    text(ax, 0.97, 0.05, {'left: one frame', 'solid: forward pass', 'dashed: side-looking'}, 'Units', 'normalized', ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', S.fs_small, 'BackgroundColor', 'w', 'Margin', 0.5);
    plabel(ax, '(a)');

    % (b) P_d against path error, with and without autofocus (side-looking)
    ax = axes(fig, 'Position', [0.395 0.17 0.23 0.76]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    iT = find(abs(T - 0.2) < 1e-9); nT = numel(T);
    for k = 1:3
        q = Q{k + 3};
        noaf = [q.Pd(1, iT, iG), reshape(q.Pd(1, nT + (1:3), iG), 1, [])];
        af = [q.Pd(1, iT, iG), q.Pd_af(:, ia).'];
        plot(ax, 1:4, noaf, ['--', mk{k}], 'Color', col{k}, 'MarkerFaceColor', 'w');
        plot(ax, 1:4, af, ['-', mk{k}], 'Color', col{k}, 'MarkerFaceColor', col{k});
    end
    set(ax, 'XTick', 1:4, 'XTickLabel', {'0', '1', '3', '10'}); xlim(ax, [0.7 4.3]); ylim(ax, [-0.03 1.05]);
    xlabel(ax, 'RMS path error (mm)'); ylabel(ax, 'P_d, 0.2 s, \gamma = -15 dB');
    text(ax, 0.03, 0.04, {'solid: autofocus', 'dashed: none', '40 intervals each'}, 'Units', 'normalized', ...
        'FontSize', S.fs_small, 'VerticalAlignment', 'bottom', 'BackgroundColor', 'w', 'Margin', 0.5);
    plabel(ax, '(b)');

    % (c) focused Survivor tile: ideal, 3 mm, 3 mm + autofocus
    q = Q{4};
    imgs = {q.ex_img, q.ex_noaf, q.ex_af}; ttl = {'ideal navigation', '3 mm path error', '3 mm + autofocus'};
    ref = max(imgs{1}(:));
    for k = 1:3
        ax = axes(fig, 'Position', [0.675 + (k - 1) * 0.092, 0.17, 0.086, 0.70]);
        imagesc(ax, q.ex_c, q.ex_g, 10 * log10(double(imgs{k}) / double(ref)));
        axis(ax, 'xy'); colormap(ax, flipud(gray)); clim(ax, [-30 0]);
        xlim(ax, [-6 6]); ylim(ax, [-6 6]);
        title(ax, ttl{k}, 'FontSize', 6.5, 'FontWeight', 'normal');
        set(ax, 'FontSize', 6.5, 'XTick', [-5 0 5], 'YTick', [-5 0 5]);
        if k > 1, set(ax, 'YTickLabel', []); else, ylabel(ax, 'ground range (m)'); end
        if k == 2, xlabel(ax, 'cross range (m)'); end
        if k == 1, text(ax, -0.62, 1.16, '(c)', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', S.fs); end
    end
    % colour bar inside the figure, so its ticks and label are not clipped at the edge
    cb = colorbar(ax, 'Position', [0.95 0.17 0.006 0.70]); cb.FontSize = 6.5; cb.Label.String = 'dB';
    save_fig(fig, out, 'figS2_clutter_autofocus');
end

%% ---------------------------------------------------------------- Fig. 7
function fig7(out, S, res_dir)
    R = load(fullfile(res_dir, 'strip_mission.mat'));
    K = load(fullfile(res_dir, 'strip_mission_K.mat'));
    ia = find(R.af_g == -15); iC = {1, 2, R.icued};
    cname = {'ideal nav.', '3 mm', '3 mm + cued AF'};
    col = {S.surv, S.veh, S.deb}; mk = {'o', 's', '^'};
    fig = newfig(S, S.col2, 3.0);

    % (a) one lane of the whole-strip mosaic
    F = R.fig;
    ax = axes(fig, 'Position', [0.06 0.64 0.86 0.31]); hold(ax, 'on');
    imagesc(ax, F.xg, F.yg, double(F.img)); axis(ax, 'xy'); colormap(ax, flipud(gray)); clim(ax, [-5 25]);
    xlim(ax, [F.xg(1) F.xg(end)]); ylim(ax, [F.yg(1) F.yg(end)]);
    hl = gobjects(1, 3);
    for t = 1:numel(F.looks)
        lk = F.looks(t); c = find(strcmp(R.classes, lk.cls));
        hit = lk.hit(R.icued, ia, 1);
        if hit, fc = col{c}; else, fc = 'w'; end
        hl(c) = plot(ax, lk.pos(1), lk.pos(2), mk{c}, 'MarkerSize', 6, 'MarkerEdgeColor', col{c}, ...
            'MarkerFaceColor', fc, 'LineWidth', 1.0);
    end
    box(ax, 'on'); set(ax, 'Layer', 'top');
    xlabel(ax, 'Along track (m)'); ylabel(ax, 'Ground y (m)');
    cb = colorbar(ax, 'Position', [0.93 0.64 0.008 0.31]); cb.Label.String = 'dB over clutter'; cb.FontSize = 7;
    ok = isgraphics(hl);
    legend(ax, hl(ok), R.classes(ok), 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
    text(ax, 0.005, 0.93, '(a)', 'Units', 'normalized', 'FontWeight', 'bold', 'Color', 'k', 'BackgroundColor', 'w', 'Margin', 0.5);

    % (b) P_d per class and processing, smooth vs K-distributed clutter
    ax = axes(fig, 'Position', [0.06 0.11 0.36 0.35]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    off = [-0.22 0 0.22];
    for c = 1:3
        for j = 1:3
            x = j + off(c);
            plot(ax, x - 0.05, R.Pd(c, iC{j}, ia, 1), mk{c}, 'Color', col{c}, 'MarkerFaceColor', col{c}, 'MarkerSize', 4.5);
            plot(ax, x + 0.05, K.Pd(c, iC{j}, ia, 1), mk{c}, 'Color', col{c}, 'MarkerFaceColor', 'w', 'MarkerSize', 4.5);
        end
    end
    set(ax, 'XTick', 1:3, 'XTickLabel', cname); xlim(ax, [0.5 3.5]); ylim(ax, [0 1.05]);
    ylabel(ax, sprintf('P_d, single coverage, \\gamma = -15 dB'));
    text(ax, 0.02, 0.06, {'filled: Rayleigh clutter', 'hollow: K-distributed (\nu = 2)'}, 'Units', 'normalized', ...
        'FontSize', S.fs_small, 'VerticalAlignment', 'bottom', 'BackgroundColor', 'w', 'Margin', 0.5);
    plabel(ax, '(b)');

    % (c) debris P_d and (d) false alarms per km^2: single vs double coverage
    covx = 1:3;                              % single; double A (2 x 5e-7); double B (2 x 1e-6)
    ax = axes(fig, 'Position', [0.50 0.11 0.21 0.35]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, covx, squeeze(R.Pd(3, R.icued, ia, :)), '-^', 'Color', S.deb, 'MarkerFaceColor', S.deb);
    plot(ax, covx, squeeze(K.Pd(3, K.icued, ia, :)), '--^', 'Color', S.deb, 'MarkerFaceColor', 'w');
    set(ax, 'XTick', covx, 'XTickLabel', {'single', 'double A', 'double B'}); xlim(ax, [0.7 3.3]); ylim(ax, [0 1.05]);
    ylabel(ax, 'Debris P_d, cued AF');
    legend(ax, {'Rayleigh', 'K, \nu = 2'}, 'Location', 'southeast');
    plabel(ax, '(c)');
    ax = axes(fig, 'Position', [0.78 0.11 0.20 0.35]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, covx, squeeze(R.fa_km2(R.icued, ia, :)), '-o', 'Color', S.ink, 'MarkerFaceColor', S.ink);
    plot(ax, covx, squeeze(K.fa_km2(K.icued, ia, :)), '--o', 'Color', S.ink, 'MarkerFaceColor', 'w');
    set(ax, 'XTick', covx, 'XTickLabel', {'single', 'double A', 'double B'}); xlim(ax, [0.7 3.3]);
    yl = ylim(ax); ylim(ax, [0 yl(2) * 1.1]);
    ylabel(ax, 'False alarms per km^2');
    legend(ax, {'Rayleigh', 'K, \nu = 2'}, 'Location', 'northwest');
    plabel(ax, '(d)');
    save_fig(fig, out, 'fig5_whole_area_search');
end

%% ---------------------------------------------------------------- Fig. 8
function fig8(out, S, res_dir)
    I = load(fullfile(res_dir, 'impairment_study.mat'));
    A = load(fullfile(res_dir, 'a2g_channel_study.mat'));
    fig = newfig(S, S.col2, 2.8);
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) coded BLER at 28 dB under hardware impairments
    ax = tile(tl);
    k28 = find(I.EbNo == 28, 1);
    % phase-noise levels as simulated: phase_noise.m acts 3 dB below the
    % configured -100/-90 and -95/-85 dBc/Hz (README, Known issues)
    cn = {'ideal', 'PA, 8 dB IBO', 'PA, 5 dB IBO', 'PN -103/-93 (eff.)', 'PN -98/-88 (eff.)', 'multipath 10 ns', ...
          'multipath 30 ns', 'combined'};
    n = numel(I.comm); y = n:-1:1;
    sp = {2, S.noma, 'o', true; 4, S.oma, 's', true; 1, S.noma, '^', false; 3, S.oma, 'v', false};
    fl = I.comm(1).bler_plot_floor(k28);
    hh = gobjects(1, 5);
    for s = 1:4
        v = arrayfun(@(c) c.bler(k28, sp{s, 1}), I.comm);
        z = v <= 0; v(z) = fl;
        if sp{s, 4}, fc = sp{s, 2}; else, fc = 'w'; end
        dy = [0.36, -0.12, 0.12, -0.36]; dy = dy(s);   % NOMA above OMA; the triangles never adjacent
        hh(s) = plot(ax, NaN, NaN, sp{s, 3}, 'Color', sp{s, 2}, 'MarkerFaceColor', fc, 'LineStyle', 'none');
        plot(ax, v(~z), y(~z) + dy, sp{s, 3}, 'Color', sp{s, 2}, 'MarkerFaceColor', fc, 'LineStyle', 'none');
        plot(ax, v(z), y(z) + dy, sp{s, 3}, 'Color', S.muted, 'MarkerFaceColor', 'w', 'LineStyle', 'none');
    end
    hh(5) = plot(ax, NaN, NaN, 'o', 'Color', S.muted, 'MarkerFaceColor', 'w', 'LineStyle', 'none');
    set(ax, 'XScale', 'log', 'YTick', 1:n, 'YTickLabel', fliplr(cn)); ylim(ax, [0.4 n + 0.6]);
    xlim(ax, [fl / 3 0.3]);
    xline(ax, fl, ':', 'Color', S.muted);
    xlabel(ax, sprintf('Coded BLER, E_b/N_0 = %d dB', I.EbNo(k28)));
    grid(ax, 'on'); set(ax, 'YGrid', 'off');
    plabel(ax, '(a)');
    % one legend for (a) and (c): (c) uses the Survivor markers
    lg = legend(ax, hh, {'Survivor, NOMA', 'Survivor, OMA', 'Rescue Team, NOMA', 'Rescue Team, OMA', ...
        sprintf('0 errors in %d codewords (at 1/N)', round(1 / fl))}, 'Orientation', 'horizontal', ...
        'NumColumns', 5, 'Box', 'off');
    lg.Layout.Tile = 'north';

    % (b) Survivor range RMSE / CRB under radar impairments
    ax = tile(tl);
    sn = {'ideal', 'PA, 5 dB IBO', 'PN -93 dBc/Hz (eff.)', 'SI 60 dB, cancelled', 'SI 60 + PA, digital ref.', ...
          'SI 60 + PA, PA-output ref.', 'SI 60 dB, no canceller', 'SI 80 + PA, digital ref.', 'combined'};
    m = numel(I.sense); y = m:-1:1;
    rr = arrayfun(@(c) c.ratio_range(1), I.sense); pd = arrayfun(@(c) c.Pd(1), I.sense);
    good = pd >= 0.9 & isfinite(rr);
    plot(ax, rr(good), y(good), 'o', 'Color', S.surv, 'MarkerFaceColor', S.surv, 'LineStyle', 'none');
    bad = find(~good);
    for b = bad
        if isfinite(rr(b))
            plot(ax, rr(b), y(b), 'o', 'Color', S.surv, 'MarkerFaceColor', 'w', 'LineStyle', 'none');
        end
        text(ax, 1.15, y(b), sprintf('P_d = %.2f', pd(b)), 'FontSize', 6.5, 'VerticalAlignment', 'middle');
    end
    set(ax, 'XScale', 'log', 'YTick', 1:m, 'YTickLabel', fliplr(sn)); ylim(ax, [0.4 m + 0.6]); xlim(ax, [1 100]);
    xline(ax, 1, '-', 'Color', S.ink);
    xlabel(ax, 'Survivor range RMSE / CRB (27 dBm)');
    grid(ax, 'on'); set(ax, 'YGrid', 'off');
    plabel(ax, '(b)');

    % (c) Survivor outage at 27 dBm in the 3GPP channel (dots: a log axis has
    % no meaningful bar baseline)
    ax = tile(tl);
    ih = 1;                                  % generic (simulated) radio
    nc = numel(A.chans); y = nc:-1:1;
    plot(ax, squeeze(A.outage(2, :, ih)), y - 0.12, 'o', 'Color', S.noma, 'MarkerFaceColor', S.noma, 'MarkerSize', 4.5);
    plot(ax, squeeze(A.outage(4, :, ih)), y + 0.12, 's', 'Color', S.oma, 'MarkerFaceColor', S.oma, 'MarkerSize', 4.5);
    set(ax, 'XScale', 'log', 'YTick', 1:nc, 'YTickLabel', fliplr({'free space', '3GPP RMa', 'UMa (25 m mast)'}));
    xlim(ax, [1e-3 1]); ylim(ax, [0.4 nc + 0.6]);
    xlabel(ax, 'Survivor outage probability, 27 dBm');
    grid(ax, 'on'); set(ax, 'YGrid', 'off');
    plabel(ax, '(c)');
    save_fig(fig, out, 'figS3_robustness');
end
