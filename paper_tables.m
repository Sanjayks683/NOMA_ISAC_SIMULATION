function paper_tables()
% PAPER_TABLES The tables of paper 1 (6-page conference), from the saved datasets.
%
%   paper_tables   - writes paper/tables/tableN_<name> and
%                    paper/supplementary/tableSN_<name>, each as .tex, .md, .csv
%
%   Main paper, all single column and compact:
%     I   related work                       literature review (R01-R07, R10)
%     II  system and evaluation parameters   results.mat (cfg, res.op)
%     III principal results and samples      results.mat, headline_uncertainty.mat,
%                                            buried_survivor_study.mat, clutter_study.mat,
%                                            sar_study_1/4.mat, strip_mission(_K).mat,
%                                            a2g_channel_study.mat
%   Supplement: S1 window sweep, S2 detector sweep, and the full versions of
%   the three main tables (S3 parameters, S4 related work, S5 results with
%   conditions and dataset sources).
%
%   Every cell is written once, in LaTeX; the Markdown and CSV copies are
%   converted from it (math to Unicode), so the formats cannot disagree.
%   The .tex files need only \usepackage{array} (part of every LaTeX install),
%   for ragged-right table columns.
%   It also writes paper/manuscript/numbers.tex, one macro per number in the
%   manuscript text, each from the dataset and field that
%   paper/manuscript/numbers_register.csv names for it.
%   No simulation is run.
    root = fileparts(mfilename('fullpath'));
    rd = fullfile(root, 'results');
    out = fullfile(root, 'paper', 'tables');
    if ~exist(out, 'dir'), mkdir(out); end
    write_table(out, 'table1_related_work', table1(true));
    write_table(out, 'table2_parameters', table2(rd, true));
    write_table(out, 'table3_principal_results', table3(rd, true));
    sup = fullfile(root, 'paper', 'supplementary');
    if ~exist(sup, 'dir'), mkdir(sup); end
    write_table(sup, 'tableS1_window_sweep', tableS1(rd));
    write_table(sup, 'tableS2_detector_clutter_sweep', tableS2(rd));
    write_table(sup, 'tableS3_parameters_full', table2(rd, false));
    write_table(sup, 'tableS4_related_work_full', table1(false));
    write_table(sup, 'tableS5_principal_results_full', table3(rd, false));
    fprintf('tables written to %s and %s\n', out, sup);
    write_numbers(rd, fullfile(root, 'paper', 'manuscript'));
end

%% ---------------------------------------------------------------- supplementary
function T = tableS1(rd)
% window_study.mat: one row per range/Doppler taper (array, 27 dBm)
    W = load(fullfile(rd, 'window_study.mat')); s = W.study;
    tri = @(v, n) strjoin(arrayfun(@(x) f(x, n), v, 'UniformOutput', false), ', ');
    T.caption = ['Range/Doppler window sweep with the 8-element array at 27 dBm: 200 frames per window ', ...
        '(40 with +40 dB echo power, 50 per range point)'];
    T.label = 'tab:window';
    T.head = {'Window', 'Peak sidelobe', 'Range RMSE/CRB (S, V, D)', 'Velocity RMSE/CRB (S, V, D)', ...
        'Debris $P_d$', 'Errors per frame at +40 dB', '$P_d \geq 0.9$ to (0.3 m$^2$ at 7, 17 dBm; 1 m$^2$ at 7 dBm; isolated target, sector re-aimed)'};
    T.rows = cell(numel(s), 7);
    for k = 1:numel(s)
        switch s(k).window
            case 'chebwin', nm = ['Chebyshev ', num2str(s(k).sll_dB), ' dB'];
            case 'taylorwin', nm = ['Taylor ', num2str(s(k).sll_dB), ' dB'];
            otherwise, nm = [upper(s(k).window(1)), s(k).window(2:end)];
        end
        if strcmp(s(k).window, 'taylorwin') && s(k).sll_dB == 40, nm = [nm, ' (used)']; end %#ok<AGROW>  (a 5-row label)
        T.rows(k, :) = {nm, [f(s(k).psl_dB, 1), ' dB'], tri(s(k).ratio_range, 2), tri(s(k).ratio_vel, 2), ...
            f(s(k).Pd(3), 2), f(s(k).errors_plus40, 3), [tri(s(k).det_range_m, 0), ' m']};   % 40 frames: exact to 3 decimals
    end
    T.tex_cols = 1:7;
    T.colspec = 'p{2.3cm}p{1.5cm}p{2.5cm}p{2.5cm}p{1.3cm}p{1.9cm}p{3.6cm}';
    T.wide = true;
    T.note = 'S, V, D: Survivor, Vehicle, Debris.';
end

function T = tableS2(rd)
% clutter_study.mat: detectors against the clutter reflectivity, one 1.64 ms frame
    C = load(fullfile(rd, 'clutter_study.mat'));
    ng = numel(C.gammas);
    T.caption = ['Detectors in Rayleigh ground clutter, one 1.64 ms frame at 27 dBm: $P_d$ of the Survivor, ', ...
        'Vehicle and Debris (S/V/D) and false targets per frame (FA), ', num2str(C.num_frames), ' frames per point'];
    T.label = 'tab:detector';
    T.head = [{'Detector'}, arrayfun(@(g) ['$\gamma = ', num2str(g), '$ dB'], C.gammas, 'UniformOutput', false)];
    T.rows = cell(numel(C.det_names), ng + 1);
    for ic = 1:numel(C.det_names)
        T.rows{ic, 1} = C.det_names{ic};
        for ig = 1:ng
            p = squeeze(C.Pd(ic, ig, :)).';
            T.rows{ic, ig + 1} = [f(p(1), 2), '/', f(p(2), 2), '/', f(p(3), 2), '; FA ', f(C.false_pf(ic, ig), 1)];
        end
    end
    T.tex_cols = 1:ng + 1;
    T.colspec = ['p{2.6cm}', repmat('p{2.5cm}', 1, ng)];
    T.wide = true;
    T.note = ['Range CFAR: one-dimensional CA-CFAR along range (guard 5, training 16); 2D: range--Doppler ', ...
        'CA-CFAR. A stationary target shares its Doppler with the ground at the same angle, so one frame is ', ...
        'clutter-limited; the focused mode (Fig.~6) removes this limit.'];
end

%% ---------------------------------------------------------------- Table I
function T = table1(compact)
% compact: the paper's single-column table; otherwise the full six-column one (Table S4)
    if compact
        T.caption = 'Closest work and what it does not cover';
        T.label = 'tab:related';
        T.head = {'Work', 'Focus; validation', 'Not covered (studied here)'};
        % each third cell names what the work does not cover; this work's own limits sit in its focus cell
        T.rows = {
            'Moro~\cite{moro2024rs,moro2024sar}', 'UAV SAR with RSSI localisation, snow burial; measured and simulated', ...
                'Multiple access; coded multi-user links';
            'Yao~\cite{yao2024corsma,yao2024globecom}', 'Multi-UAV RSMA-ISAC for emergencies; rate formulas', ...
                'Decoded codewords; residual SIC; optimised OMA';
            'Lyu~\cite{lyu2023twc}', 'UAV maneuver and beamforming at 0.5 W; optimisation', ...
                'Coding, clutter, detection statistics';
            'Huang~\cite{huang2025rescue,huang2026tvt}', 'UAV ISAC rescue and trajectory planning; analytical $P_d$ or posterior CRB; optimisation', ...
                'Calibrated CFAR detection';
            'Cerna Loli~\cite{cernaloli2022}', 'RSMA/SDMA/NOMA with finite codes; link-level', ...
                'UAV, burial, radar detection';
            'This work', 'Two-user NOMA-ISAC UAV at 28 GHz; link-level simulation (not measured; point targets)', ...
                '---'};
        T.tex_cols = 1:3;
        T.colspec = 'p{1.45cm}p{3.35cm}p{3.3cm}';
        T.wide = false;
        T.note = ['Settings, metrics and validation differ between studies; no numerical comparison is made (full ', ...
            'table: S4). RSSI: received signal strength.'];
        return;
    end
    T.caption = 'Closest work and how this study differs';
    T.label = 'tab:related_full';
    T.head = {'Reference', 'System and application', 'Communication evaluation', ...
        'Sensing evaluation', 'Important assumptions', 'Difference from our study'};
    % Entries follow the literature review of 15 Oct 2026 (paper/literature_review),
    % checked against the local PDFs (R01-R07, R10).
    T.rows = {
        'Moro et al.~\cite{moro2024rs}, Remote Sens.\ 2024', ...
            'UAV ISAC for avalanche search and rescue; 5.9 GHz model, measured 10 GHz FMCW radar with OFDM emulation. \textit{Measurement and simulation}', ...
            'RSSI-based active localisation of victims'' devices; capacity analysis', ...
            'SAR imaging with a snow model (depth, wetness), fused with the RSSI localisation', ...
            'Single emitter link; no multiple access; snow-specific propagation', ...
            'Two-user coded NOMA/OMA links with residual SIC; empirical $P_d$ and false alarms; burial as a controlled attenuation sweep; simulation only';
        'Moro et al.~\cite{moro2024sar}, arXiv 2401.10606', ...
            '5.9 GHz OFDM UAV SAR; bistatic field test (USRP B210, transmitter on a 4 m pole, UAV receiver at 40 m). \textit{Measurement and simulation}', ...
            'QPSK BER; propagation simulation', ...
            'SAR images and NESZ; simulated snow burial of 0.5--2 m', ...
            'Single link; chirp measurements emulating OFDM', ...
            'Monostatic 28 GHz sensing on a two-user NOMA downlink; coded BLER; CFAR detection statistics';
        'Yao et al.~\cite{yao2024corsma}, arXiv 2406.19205, 2024', ...
            'Coordinated multi-UAV RSMA-ISAC for emergency response; 8 transmit elements per UAV, 25 dBm, 100 m altitude. \textit{Optimisation, simulated}', ...
            'Weighted sum rate from achievable-rate formulas; RSMA vs SDMA, NOMA, OMA', ...
            'Sensing-SNR constraints', ...
            'Successful SIC in the rate formulas; bandwidth-split NOMA/OMA baselines; no decoded codewords', ...
            'Coded comparison at equal payload against a fixed equal-split OMA, with residual SIC; Gaussian-rate comparison against an optimised OMA; empirical detection';
        'Yao et al.~\cite{yao2024globecom}, IEEE GC Wkshps 2024', ...
            'CoRSMA-ISAC in a multi-UAV system for emergency response; the paper states a 16-element ULA in its system model and $N_t = 32$ in its simulation settings; 25 dBm, 100 m altitude. \textit{Optimisation, simulated}', ...
            'Weighted sum rate from achievable-rate formulas; RSMA vs SDMA and a bandwidth-split NOMA (no OMA baseline)', ...
            'Sensing-SNR constraints', ...
            'Successful SIC in the rate formulas; no decoded codewords', ...
            'As for the arXiv version';
        'Lyu, Zhu and Xu~\cite{lyu2023twc}, IEEE TWC 2023', ...
            'Joint UAV maneuver and beamforming; 0.5 W, 100 m altitude, 12 antennas, 8 users. \textit{Optimisation}', ...
            'Achievable sum rate', ...
            'Beampattern-gain constraints at 18 sensing locations', ...
            'Reference-gain channel model', ...
            'The same 0.5 W with coded links, clutter, 3GPP blockage and impairments; no trajectory design';
        'Huang, Zhang and Temiz~\cite{huang2025rescue}, 2025', ...
            'UAV ISAC for search and rescue; 20 W, 4 antennas, 3 users, 50 m altitude, 300 m circular path. \textit{Optimisation}', ...
            'Per-user SINR constraints', ...
            'Analytical detection probability and sensing SNR', ...
            'SDR beamforming and power allocation; detection not CFAR-calibrated', ...
            'Empirical CFAR detection at a measured false-alarm density; coded reliability; clutter and missions';
        'Huang et al.~\cite{huang2026tvt}, IEEE TVT 2026', ...
            'Hierarchical UAV trajectory planning and ISAC beamforming; 5 GHz, 20 MHz, 8$\times$8 array, 1 W. \textit{Optimisation}', ...
            'Rate constraints over a 100 s mission', ...
            'Posterior CRB; uncertainty belief map', ...
            'Bounds rather than implemented detectors; propulsion-energy model', ...
            'Measured detections and conditional errors rather than bounds; fixed trajectory';
        'Cerna Loli et al.~\cite{cernaloli2022}, arXiv 2201.10621', ...
            'Multi-antenna joint radar--communication with RSMA and partial CSIT. \textit{Link-level simulation}', ...
            'Finite-length polar codes with AMC; RSMA vs SDMA vs NOMA throughput', ...
            'Radar beampattern (precoder design)', ...
            '8 transmit antennas, 4 users; rate selected on the true channel', ...
            'Fixed modulation and payload with residual SIC; UAV burial; empirical radar detection';
        'This work', ...
            '28 GHz UAV NOMA-ISAC for search and rescue: one OFDM frame serves two users and senses three targets. \textit{Link-level simulation}', ...
            'Paired coded BLER (10 seeds), exact outage, optimised NOMA, OMA and RSMA rate regions, residual SIC, decoded goodput', ...
            'CFAR $P_d$, false alarms, RMSE vs CRB; ground clutter; 0.2 s focused mode with autofocus; whole-area search', ...
            'Simulated, not measured; point targets; flat ground; burial as a dB attenuation', ...
            '---'};
    T.tex_cols = 1:6;
    T.colspec = 'p{1.85cm}p{2.7cm}p{2.4cm}p{2.4cm}p{2.7cm}p{4.0cm}';
    T.wide = true;
    T.note = ['Settings as reported in each source (local PDFs). The studies use different metrics, frequencies and ', ...
        'validation types, so no numerical comparison is made between them; measured results (Moro et al.) are ', ...
        'physical evidence that this simulation study does not provide.'];
end

%% ---------------------------------------------------------------- Table II
function T = table2(rd, compact)
% compact: the paper's single-column table; otherwise the full list (Table S3)
    L = load(fullfile(rd, 'results.mat'), 'cfg', 'res');
    cfg = L.cfg; op = L.res.op;
    c0 = 299792458;
    band = (cfg.num_data_sc + cfg.num_pilot_sc + 1) * cfg.delta_f;      % active + DC null
    gate = cfg.N_cp / cfg.B * c0 / 2;
    u = [cfg.user1_target_idx, cfg.user2_target_idx];
    geo = zeros(3, 3);                                                  % slant, ground, RCS
    for t = 1:3
        rel = cfg.targets(t).pos - cfg.uav_pos;
        geo(t, :) = [norm(rel), norm(rel(1:2)), cfg.targets(t).rcs];
    end
    deb = setdiff(1:3, u);
    dist_dB = 20 * log10(geo(u(2), 1) / geo(u(1), 1));
    info = cfg.code_info_bits;
    tg = @(t) [f(geo(t, 1), 1), ' m slant (', f(geo(t, 2), 1), ' m ground); RCS ', ...
        num2str(geo(t, 3)), ' m$^2$'];
    T.caption = 'System and evaluation parameters';
    T.label = 'tab:params';
    T.head = {'Parameter', 'Value'};
    T.rows = {
        '#Waveform', '';
        'Carrier, bandwidth', [f(cfg.fc / 1e9, 0), ' GHz, ', f(cfg.B / 1e6, 0), ' MHz'];
        'FFT size, cyclic prefix', [num2str(cfg.N_fft), ', ', num2str(cfg.N_cp), ' (symbol ', f(cfg.T_ofdm * 1e6, 1), ' $\mu$s)'];
        'Subcarrier spacing', [f(cfg.delta_f / 1e3, 1), ' kHz'];
        'Symbols per frame', [num2str(cfg.num_symbols), ' (frame ', f(cfg.num_symbols * cfg.T_ofdm * 1e3, 2), ' ms)'];
        'Data, pilot subcarriers', [num2str(cfg.num_data_sc), ', ', num2str(cfg.num_pilot_sc), ' (comb, spacing ', ...
            num2str(cfg.pilot_spacing), '); guards ', num2str(cfg.num_guard_bands(1)), ' + ', num2str(cfg.num_guard_bands(2))];
        'Channel code', ['convolutional, rate 1/2, constraint length ', num2str(cfg.code_constraint), ', (', ...
            num2str(cfg.code_generators(1)), ', ', num2str(cfg.code_generators(2)), ')$_8$; soft Viterbi; one codeword ', ...
            '(', num2str(info), ' information, ', num2str(cfg.code_coded_bits), ' coded bits) per user per symbol'];
        '#Multiple access', '';
        'NOMA', ['QPSK + QPSK; $\alpha_S = ', f(cfg.alpha2, 1), '$ (Survivor), $\alpha_R = ', f(cfg.alpha1, 1), ...
            '$ (Rescue Team); SIC at the Rescue Team, residual $\xi = ', num2str(cfg.xi), '$'];
        'OMA (equal payload)', [num2str(cfg.mod_order_oma), '-QAM on half the data subcarriers each, equal power'];
        'Offered payload per user', [f(info / cfg.T_ofdm / 1e6, 1), ' Mbit/s (', f(info / (cfg.B * cfg.T_ofdm), 3), ...
            ' bit/s/Hz nominal; ', f(info / cfg.num_data_sc, 3), ' bit per data RE)'];
        '#Geometry and channel', '';
        'UAV', ['altitude ', f(cfg.uav_pos(3), 0), ' m, ', f(norm(cfg.uav_velocity), 0), ' m/s along track'];
        'Rescue Team (on Vehicle)', tg(u(1));
        'Survivor (terminal and target, buried)', [tg(u(2)), '; link penalty ', f(cfg.weak_user_penalty_dB, 0), ' dB (', ...
            f(cfg.weak_user_penalty_dB - dist_dB, 2), ' dB rubble + ', f(dist_dB, 2), ' dB distance); echo loss ', ...
            f(2 * (cfg.weak_user_penalty_dB - dist_dB), 1), ' dB (the rubble twice)'];
        'Debris', tg(deb);
        'Fading', ['Rician, $K$ = ', f(cfg.K_factor_dB_strong, 0), ' dB (Rescue Team), ', f(cfg.K_factor_dB_weak, 0), ...
            ' dB (Survivor); Clarke/Jakes scatter, $f_D$ = ', f(cfg.fd_max_nlos / 1e3, 2), ' kHz'];
        'Burial study', 'extra loss $\Delta$ = 0--20 dB on top: link $\Delta$, echo $2\Delta$';
        'Surface targets', 'clutter, focused-mode and mission studies: targets on the surface, no rubble loss';
        '#Link budget', '';
        'Transmit power, antenna', [f(cfg.P_tx_dBm, 0), ' dBm (', f(10^(cfg.P_tx_dBm / 10) / 1e3, 1), ' W); ', ...
            f(cfg.G_tx_dBi, 1), ' dBi sector, ', num2str(cfg.sector_beamwidth_deg(1)), '$^\circ\times$', ...
            num2str(cfg.sector_beamwidth_deg(2)), '$^\circ$'];
        'Radar receiver', [num2str(cfg.num_rx), ' elements, ', f(cfg.G_rx_dBi, 1), ' dBi each (+', ...
            f(10 * log10(cfg.num_rx), 1), ' dB array); NF ', f(cfg.NF_radar_dB, 0), ' dB; losses ', f(cfg.L_sys_dB, 0), ' dB'];
        'Ground terminals', [f(cfg.G_ue_dBi, 0), ' dBi, NF ', f(cfg.NF_ue_dB, 0), ' dB'];
        'Operating point', ['Rescue Team $E_b/N_0$ = ', f(op.EbNo_dB, 1), ' dB at ', f(cfg.P_tx_dBm, 0), ' dBm'];
        '#Radar processing', '';
        'Sensing band', [num2str(cfg.num_data_sc + cfg.num_pilot_sc + 1), ' subcarriers, ', f(band / 1e6, 1), ...
            ' MHz; range resolution ', f(c0 / (2 * band), 2), ' m'];
        'Processed range', [num2str(cfg.num_range_gates), ' range gates of ', f(gate, 1), ' m (', ...
            f(cfg.num_range_gates * gate, 1), ' m)'];
        'Window, beams', ['Taylor ', f(cfg.window_sll_dB, 0), ' dB; ', num2str(numel(cfg.beam_u)), ' beams, ', ...
            f(cfg.array_taper_sll_dB, 0), ' dB Chebyshev taper'];
        'Detector', ['CA-CFAR, $P_{fa} = ', sci_m(cfg.cfar_Pfa), '$ per cell, guard ', mat2str(cfg.cfar_guard), ...
            ', training ', mat2str(cfg.cfar_train)];
        'Ground clutter', ['Rayleigh, $\gamma = ', num2str(cfg.clutter_gamma_dB), '$ dB; K-distributed, $\nu = 2$ (Fig.~5)'];
        'Focused mode', ['backprojection, ', f(min(cfg.sar_T_cpi), 2), '--', f(max(cfg.sar_T_cpi), 1), ...
            ' s (0.2 s nominal); ', num2str(cfg.sar_af_subap), '-sub-aperture autofocus; path error ', ...
            strjoin(arrayfun(@num2str, cfg.sar_nav_rms_mm, 'UniformOutput', false), ', '), ' mm RMS'];
        '#Monte Carlo', '';
        'Communication', ['up to ', num2str(cfg.mc_max_frames), ' uncoded and ', num2str(cfg.coded_max_frames), ...
            ' coded frames per $E_b/N_0$; headline: 10 seeds $\times$ 600 paired frames'];
        'Sensing', [num2str(cfg.num_monte_carlo), ' frames at the operating point; ', num2str(cfg.sense_sweep_frames), ...
            ' per (range, power, RCS) in the sweep; 40 focused intervals per case'];
        'Rate regions', [num2str(cfg.study_fading_samples), ' fading samples, shared by all schemes']};
    T.tex_cols = 1:2;
    T.colspec = 'p{2.3cm}p{5.85cm}';
    T.wide = false;
    T.note = '';
    if ~compact
        T.caption = 'Full system and evaluation parameters';
        T.label = 'tab:params_full';
        return;
    end
    % the paper's version: the same values, fewer rows (sample counts are in Table III)
    T.caption = 'System parameters';
    T.rows = {
        'Carrier, bandwidth', [f(cfg.fc / 1e9, 0), ' GHz, ', f(cfg.B / 1e6, 0), ' MHz'];
        'OFDM', [num2str(cfg.N_fft), ' SC (', num2str(cfg.num_data_sc), ' data, ', num2str(cfg.num_pilot_sc), ...
            ' pilot), CP ', num2str(cfg.N_cp), ', ', num2str(cfg.num_symbols), ' symbols (', ...
            f(cfg.num_symbols * cfg.T_ofdm * 1e3, 2), ' ms)'];
        'NOMA / OMA', ['QPSK+QPSK, $\alpha = ', f(cfg.alpha2, 1), '/', f(cfg.alpha1, 1), '$, $\xi = ', num2str(cfg.xi), ...
            '$ / ', num2str(cfg.mod_order_oma), '-QAM, half band each'];
        'Code', ['rate-1/2 conv., $K_c = ', num2str(cfg.code_constraint), '$; ', num2str(info), ' information / ', ...
            num2str(cfg.code_coded_bits), ' coded bits per codeword'];
        'UAV', [f(cfg.uav_pos(3), 0), ' m, ', f(norm(cfg.uav_velocity), 0), ' m/s; ', f(cfg.P_tx_dBm, 0), ' dBm, ', ...
            f(cfg.G_tx_dBi, 1), ' dBi'];
        'Targets', [f(geo(u(1), 1), 0), ' / ', f(geo(u(2), 1), 0), ' / ', f(geo(deb, 1), 0), ' m; ', ...
            num2str(geo(u(1), 3)), ' / ', num2str(geo(u(2), 3)), ' / ', num2str(geo(deb, 3)), ' m$^2$'];
        'Survivor, buried', ['link ', f(cfg.weak_user_penalty_dB, 0), ' dB below the Rescue Team (', f(dist_dB, 2), ...
            ' dB distance + ', f(cfg.weak_user_penalty_dB - dist_dB, 2), ' dB assumed rubble); echo through the rubble twice (', ...
            f(2 * (cfg.weak_user_penalty_dB - dist_dB), 1), ' dB); the burial study adds $\Delta$ = 0--20 dB to the link, $2\Delta$ to the echo'];
        'Fading', ['Rician $K$ = ', f(cfg.K_factor_dB_strong, 0), '/', f(cfg.K_factor_dB_weak, 0), ' dB; Jakes, $f_D$ = ', ...
            f(cfg.fd_max_nlos / 1e3, 1), ' kHz'];
        'Radar', [num2str(cfg.num_rx), ' Rx, ', num2str(numel(cfg.beam_u)), ' beams; Taylor ', f(cfg.window_sll_dB, 0), ...
            ' dB; CA-CFAR $P_{fa} = ', sci_m(cfg.cfar_Pfa), '$'];
        'Resolution, range', [f(c0 / (2 * band), 2), ' m; ', f(cfg.num_range_gates * gate, 0), ' m (', ...
            num2str(cfg.num_range_gates), ' gates)'];
        'Clutter, focusing', ['$\gamma = ', num2str(cfg.clutter_gamma_dB), '$ dB; 0.2 s, ', num2str(cfg.sar_af_subap), ...
            '-sub-aperture autofocus']};
    T.colspec = 'p{2.0cm}p{6.1cm}';
    T.note = ['SC: subcarriers; CP: cyclic prefix. Targets: Vehicle (Rescue Team) / Survivor / Debris, slant range ', ...
        'and radar cross-section. Operating point: Rescue Team $E_b/N_0$ = ', f(op.EbNo_dB, 1), ' dB. Full list: Table S3.'];
end

%% ---------------------------------------------------------------- Table III
function T = table3(rd, compact)
% compact: the paper's single-column table; otherwise the full one with conditions and sources (Table S5)
    L = load(fullfile(rd, 'results.mat'), 'cfg', 'res');
    cfg = L.cfg; res = L.res;
    H = load(fullfile(rd, 'headline_uncertainty.mat'));
    B = load(fullfile(rd, 'buried_survivor_study.mat'));
    C = load(fullfile(rd, 'clutter_study.mat'));
    Qf = load(fullfile(rd, 'sar_study_1.mat'));              % Survivor, forward pass
    Qs = load(fullfile(rd, 'sar_study_4.mat'));              % Survivor, side-looking pass
    R = load(fullfile(rd, 'strip_mission.mat'));
    K = load(fullfile(rd, 'strip_mission_K.mat'));
    A = load(fullfile(rd, 'a2g_channel_study.mat'));
    I = load(fullfile(rd, 'impairment_study.mat'));
    n_a2g = 200000;                                          % a2g_channel_study: N draws per case (not saved)

    % --- communication
    Sv = H.Surv; Rs = H.Resc;
    ns = numel(Sv.seeds); cw = Sv.codewords;
    cond_op = ['27 dBm (Rescue Team $E_b/N_0$ ', f(res.op.EbNo_dB, 1), ' dB); one codeword per symbol; $\xi = ', ...
        num2str(cfg.xi), '$; Rician + Jakes'];
    smp_h = [num2str(ns), ' seeds $\times$ ', num2str(Sv.frames / ns), ' paired frames; ', sci_t(cw), ' codewords per link'];
    fail_r = round(Rs.bler .* Rs.codewords);
    offered = cfg.code_info_bits / cfg.T_ofdm;
    gp = offered * (1 - Sv.bler) / 1e6;
    st = res.rate_study;
    ix = find(abs(st.xi - cfg.xi) < 1e-12, 1); ix0 = find(st.xi == 0, 1);
    it = find(abs(st.R2_targets - 1) < 1e-9, 1);
    ip = find(abs(st.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1); [~, ilo] = min(st.ptx_dBm);
    g = @(x, p) pc(st.gain(x, p, it));
    par_full = ''; par_short = '';
    if abs(st.gain(ix, ip, it)) < 0.01                       % within 1 %: label it parity
        par_full = ' (parity under these settings)'; par_short = ': parity';
    end

    % --- sensing at the operating point and the sweep
    sc = res.scen;
    sw = res.sweep; ips = find(abs(sw.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1); k1 = find(sw.rcs == 1, 1);
    r90 = last_range(sw.Pd(:, ips, k1), sw.range_m);            % the sector re-aimed at the target
    r90f = [NaN, NaN];                                          % the fixed sector: only over its footprint
    if isfield(sw, 'Pd_fixed'), [r90f(1), r90f(2)] = pd_span(sw.Pd_fixed(:, ips, k1), sw.range_m); end

    % --- clutter and the focused mode (Survivor, gamma = -15 dB)
    i8 = find(strcmp(C.scr_names, '8 elements'), 1);
    T_list = Qf.T_list; iT = find(abs(T_list - 0.2) < 1e-9); nT = numel(T_list);
    iG = find(Qf.gammas == -15); ia = find(Qf.af_g == -15); i3 = find(abs(Qf.nav_rms - 3e-3) < 1e-9);   % stored in metres
    scr02 = [Qf.SCR(1, iT, iG), Qs.SCR(1, iT, iG)];
    pd_no = [Qf.Pd(1, nT + i3, iG), Qs.Pd(1, nT + i3, iG)];
    pd_af = [Qf.Pd_af(i3, ia), Qs.Pd_af(i3, ia)];
    cnt = @(p) sprintf('%d/40', round(40 * p));               % sar_study: 40 intervals per case

    % --- burial
    ds = B.delta(:);
    if isfield(B, 'delta_sense'), ds = B.delta_sense(:); end   % sensing on its own 1 dB grid
    pa = cellfun(@(s) s.Pd(1), B.sense_alone);
    [d_rule, d_noise] = burial_limits(B, ds, pa);
    echo_base = 0;
    if isfield(B, 'survivor_echo_loss_dB'), echo_base = B.survivor_echo_loss_dB; end
    nfs = B.sense{1}.frames;
    bl = @(x) B.comm{find(B.delta == x, 1)}.bler(2);        % Survivor, NOMA, at comm grid point x
    nX = numel(B.rate_xi); ixb = find(abs(B.rate_xi - B.xi_config) < 1e-12, 1);
    onset = cell(1, numel(B.rate_R2_targets));
    for q = 1:numel(B.rate_R2_targets)
        gq = B.gain(:, (q - 1) * nX + ixb);
        j = find(gq >= 0.05, 1);
        if isempty(j), onset{q} = ['none up to ', f(max(B.delta_fine), 0), ' dB'];
        else, onset{q} = [f(B.delta_fine(j), 0), ' dB']; end
        onset{q} = [onset{q}, ' ($R_2$ = ', num2str(B.rate_R2_targets(q)), ')'];
    end

    % --- missions (cued autofocus, gamma = -15 dB, single coverage)
    [mR, cR] = mission(R); [mK, cK] = mission(K);
    km2 = R.area1 / 1e6;

    % --- robustness
    o = A.outage(:, :, 1);                                   % generic (simulated) radio
    sn = {I.sense.name};
    fprintf('impairment sensing cases: %s\n', strjoin(sn, ' | '));
    pdI = arrayfun(@(c) c.Pd(1), I.sense);                   % Survivor
    iSI = [find(contains(sn, 'no canceller'), 1), find(contains(sn, '60') & contains(sn, 'digital'), 1), ...
        find(contains(sn, 'PA-output') | contains(sn, 'PA output'), 1)];
    if numel(iSI) ~= 3, error('paper_tables:Cases', 'Self-interference cases not found: %s', strjoin(sn, ' | ')); end

    T.caption = 'Principal results, with their conditions and sample counts';
    T.label = 'tab:results';
    T.head = {'Result', 'Value', 'Conditions', 'Samples', 'Source'};
    T.rows = {
        '#Communication (Figs.~2, 3)', '', '', '', '';
        'Survivor coded BLER, NOMA vs OMA', [sci_t(Sv.bler(1)), ' vs ', sci_t(Sv.bler(2)), ': ', ...
            f(100 * (1 - Sv.ratio), 1), '\% fewer block errors (95\% CI ', f(100 * (1 - Sv.ratio_ci_boot(2)), 1), '--', ...
            f(100 * (1 - Sv.ratio_ci_boot(1)), 1), '\%, paired bootstrap)'], cond_op, ...
            [smp_h, '; NOMA better in ', num2str(round(Sv.frames_noma_better * Sv.frames)), ' frames, OMA in ', ...
            num2str(round(Sv.frames_oma_better * Sv.frames))], ...   % stored as fractions of the frames
            'headline\_uncertainty.mat';
        'Rescue Team failed codewords, NOMA vs OMA', [num2str(fail_r(1)), ' vs ', num2str(fail_r(2)), ' (not significant)'], ...
            'As above', 'As above', 'headline\_uncertainty.mat';
        'Decoded payload goodput, Survivor', [f(gp(1), 2), ' vs ', f(gp(2), 2), ' Mbit/s (NOMA vs OMA) of ', ...
            f(offered / 1e6, 1), ' offered'], 'As above; no HARQ', 'As above', 'headline\_uncertainty.mat';
        'Gaussian rate: optimised $R_1$ gain of NOMA over optimised OMA', [g(ix, ip), ' at ', f(st.ptx_dBm(ip), 0), ...
            ' dBm', par_full, ', ', g(ix, ilo), ' at ', f(st.ptx_dBm(ilo), 0), ' dBm; with $\xi = 0$: ', ...
            g(ix0, ip), ' and ', g(ix0, ilo)], ...
            ['$R_2$ = 1 bit/data RE guaranteed; $\xi = ', num2str(cfg.xi), '$; ergodic rates, time sharing; RSMA coincides (single antenna)'], ...
            [num2str(cfg.study_fading_samples), ' fading samples, shared'], 'results.mat (rate\_study)';
        '#Sensing (Figs.~S1, S2)', '', '', '', '';
        'Buried Survivor range and ground-position RMSE (detections only)', [f(100 * sc.rmse_range(1), 2), ' and ', ...
            f(100 * sc.rmse_pos(1), 1), ' cm (CRB ', f(100 * sc.crb_range(1), 2), ' and ', f(100 * sc.crb_pos(1), 1), ...
            '); $P_d$ = ', f(sc.Pd(1), 2), '; ', f(sc.false_per_frame, 2), ' false targets per frame'], ...
            '27 dBm, one 1.64 ms frame, 10 beams, no clutter', [num2str(sc.frames), ' frames'], 'results.mat (scen)';
        'Focused mode, Survivor-sized target on the surface', ['SCR ', f(C.SCR_dB(i8, 1), 1), ' dB in one frame vs ', rng2(scr02, 1), ' dB in 0.2 s; ', ...
            'with 3 mm path error ', cnt(pd_no(1)), ' and ', cnt(pd_no(2)), ' detections without autofocus, ', ...
            cnt(pd_af(1)), ' and ', cnt(pd_af(2)), ' with'], ...
            '$\gamma = -15$ dB, 8 elements; forward and side-looking pass', ...
            '10 frames (one-frame SCR); 40 intervals per pass and case', 'clutter\_study.mat, sar\_study\_1/4.mat';
        '#Burial (Fig.~4)', '', '', '', '';
        'Where the radar loses the buried Survivor', ['Full scene: the sidelobe-artefact rule starts rejecting it at $\Delta$ = ', ...
            f(d_rule, 1), ' dB; Survivor alone: $P_d$ through 0.5 at $\Delta$ = ', f(d_noise, 1), ...
            ' dB (interpolated; noise-limited, gradual)'], ...
            ['27 dBm, single 1.64 ms frames, no clutter; the echo carries the baseline rubble twice (', f(echo_base, 1), ...
            ' dB) plus $2\Delta$. The rule is the detector''s, beam-agnostic (28.9 dB), not a physical limit'], ...
            [num2str(nfs), ' frames per $\Delta$, 1 dB grid'], 'buried\_survivor\_study.mat';
        'The link at the same additional attenuation', ['Survivor NOMA coded BLER ', sci_t(bl(0)), ', ', sci_t(bl(5)), ', ', sci_t(bl(10)), ...
            ' at $\Delta$ = 0, 5, 10 dB'], 'Link loss $\Delta$ on top of its 10 dB disadvantage; 27 dBm', ...
            [num2str(B.comm{1}.coded_frames), ' coded frames per $\Delta$'], 'buried\_survivor\_study.mat';
        'Smallest $\Delta$ with a NOMA $R_1$ gain $\geq 5$\%', strjoin(onset, '; '), ...
            ['$\xi = ', num2str(B.xi_config), '$; both schemes optimised; link loss $\Delta$'], ...
            [num2str(cfg.study_fading_samples), ' fading samples; 1 dB steps'], 'buried\_survivor\_study.mat';
        '#Whole-area search (Fig.~5)', '', '', '', '';
        'Detected, Rayleigh clutter', mR, cR, smp_m(R, km2), 'strip\_mission.mat';
        'Detected, K-distributed clutter ($\nu = 2$)', mK, cK, smp_m(K, km2), 'strip\_mission\_K.mat';
        '#Robustness (Fig.~S3)', '', '', '', '';
        'Survivor outage at 27 dBm, NOMA (OMA)', ['free space ', f(o(2, 1), 4), ' (', f(o(4, 1), 4), '); 3GPP RMa ', ...
            f(o(2, 2), 3), ' (', f(o(4, 2), 3), '); 3GPP UMa, a pessimistic urban case (25 m-mast LoS-probability model) ', ...
            f(o(2, 3), 2), ' (', f(o(4, 3), 2), ')'], ...
            'LoS probability, shadowing and $K$ per 3GPP TR 38.901; simulated radio', [sci_t(n_a2g), ' draws per case'], ...
            'a2g\_channel\_study.mat'};
    T.tex_cols = 1:4;
    T.colspec = 'p{3.1cm}p{4.9cm}p{4.6cm}p{3.6cm}';
    T.wide = true;
    T.note = ['Error-rate CIs are frame-level; the BLER ratio uses the paired bootstrap over ', num2str(Sv.frames), ' frames. ', ...
        'RMSE values are conditional on detection. Gaussian (ergodic) rates are per data resource element and are ', ...
        'not decoded throughput; goodput counts decoded information bits only. Detection lower bounds are one-sided ', ...
        '95\% Clopper--Pearson limits that assume independent target outcomes; the missions share conditions. ', ...
        'Also measured (text and supplement): the range for $P_d \geq 0.9$ of a 1 m$^2$ target in free space ', ...
        'without clutter is ', f(r90, 0), ' m with the sector re-aimed at it (the observed noise-limited extent) and ', f(r90f(1), 0), ...
        '--', f(r90f(2), 0), ' m, the footprint, with the fixed sector (', num2str(cfg.sense_sweep_frames), ...
        ' frames per range, 20 m grid); with 60 dB ', ...
        'self-interference and PA distortion, $P_d$ ', ...
        f(pdI(iSI(2)), 2), ' cancelling from the digital reference and ', f(pdI(iSI(3)), 2), ' from the PA output (', ...
        num2str(I.frames), ' frames).'];
    if ~compact
        T.caption = 'Principal results with their conditions, sample counts and datasets';
        T.label = 'tab:results_full';
        return;
    end
    % the paper's version: one line per result, the shared conditions in the caption
    [dR, nR] = mcount(R); [dK, nK] = mcount(K);
    T.caption = ['Principal results at 27 dBm, $\xi = ', num2str(cfg.xi), '$ (full table with conditions: S5)'];
    T.head = {'Metric', 'Result', 'Samples'};
    T.rows = {
        'Survivor BLER, NOMA / OMA', [sci_t(Sv.bler(1)), ' / ', sci_t(Sv.bler(2)), ': ', f(100 * (1 - Sv.ratio), 1), ...
            '\% fewer (CI ', f(100 * (1 - Sv.ratio_ci_boot(2)), 1), '--', f(100 * (1 - Sv.ratio_ci_boot(1)), 1), '\%)'], ...
            [num2str(ns), ' seeds $\times$ ', num2str(Sv.frames / ns), ' frames'];
        'Rescue Team failed codewords', [num2str(fail_r(1)), ' / ', num2str(fail_r(2)), ' (not significant)'], ...
            [sci_t(cw), ' per link'];
        'Optimised $R_1$ gain at $R_2$ = 1 bit/data RE', [g(ix, ip), ' (', f(st.ptx_dBm(ip), 0), ' dBm', par_short, '), ', g(ix, ilo), ' (', ...
            f(st.ptx_dBm(ilo), 0), ' dBm)'], [sci_t(cfg.study_fading_samples), ' samples'];
        'Buried Survivor range / position RMSE', [f(100 * sc.rmse_range(1), 2), ' / ', f(100 * sc.rmse_pos(1), 1), ' cm (CRB ', ...
            f(100 * sc.crb_range(1), 2), ' / ', f(100 * sc.crb_pos(1), 1), '); $P_d$ ', f(sc.Pd(1), 2)], [num2str(sc.frames), ' frames'];
        '1 m$^2$ range, $P_d \geq 0.9$', ['sector re-aimed ', f(r90, 0), ' m; fixed sector ', f(r90f(1), 0), '--', f(r90f(2), 0), ' m'], ...
            [num2str(cfg.sense_sweep_frames), ' frames per range'];
        'Surface Survivor SCR, 1 frame / 0.2 s', [f(C.SCR_dB(i8, 1), 1), ' / ', rng2(scr02, 1), ' dB'], '10 frames / 40 intervals';
        'Radar on the buried Survivor, 1 frame', ['rule onset $\Delta \approx$ ', f(d_rule, 1), ' dB; alone $P_d$ = 0.5 at ', ...
            f(d_noise, 1), ' dB (interp.)'], ...
            [num2str(nfs), ' frames, 1 dB grid'];
        'Survivor NOMA BLER, $\Delta$ = 5 / 10 dB', [sci_t(bl(5)), ' / ', sci_t(bl(10))], ...
            [num2str(B.comm{1}.coded_frames), ' frames'];
        '$R_1$ gain $\geq 5$\% from extra burial loss', ['$\Delta$ = ', strjoin(onset(~startsWith(onset, 'none')), ', ')], ...
            '1 dB grid';
        'Search: Survivors and Debris found', ['Rayleigh ', num2str(dR(1)), '/', num2str(nR(1)), ' and ', num2str(dR(3)), '/', ...
            num2str(nR(3)), '; K ($\nu = 2$) ', num2str(dK(1)), '/', num2str(nK(1)), ' and ', num2str(dK(3)), '/', num2str(nK(3))], ...
            [num2str(numel(R.missions)), ' missions'];
        'Outage, 3GPP RMa / UMa (pessimistic: 25 m-mast LoS)',[f(o(2, 2), 3), ' / ', f(o(2, 3), 2), ' (OMA ', f(o(4, 2), 3), ' / ', f(o(4, 3), 2), ')'], ...
            [sci_t(n_a2g), ' draws']};
    T.tex_cols = 1:3;
    T.colspec = 'p{2.55cm}p{3.75cm}p{1.8cm}';
    T.wide = false;
    T.note = ['$R_1$, $R_2$: Rescue Team and Survivor rates in bit per data RE (Gaussian, not decoded). ', ...
        'CI: paired-bootstrap 95\% confidence interval. RMSE: root-mean-square error, conditional on detection. ', ...
        'SCR: signal-to-clutter ratio. ', ...
        'Burial: the echo crosses the rubble twice; the ', ...
        'rule is the detector''s, not a physical limit. 1 m$^2$ range: free space, no clutter. Search: surface ', ...
        'targets, cued autofocus, $\gamma = -15$ dB, 3 mm, single coverage.'];
end

function r = last_range(pd, R)
% The farthest range before P_d first drops below 0.9 (NaN if it never reaches 0.9).
    j = find(pd < 0.9 - 1e-9, 1);
    if isempty(j), r = R(end); elseif j == 1, r = NaN; else, r = R(j - 1); end
end

function [r_near, r_far] = pd_span(pd, R)
% The ranges with P_d >= 0.9, which must form one contiguous span: the fixed
% sector only covers its footprint, so P_d is low both nearer and farther.
    j = find(pd >= 0.9 - 1e-9);
    if isempty(j), r_near = NaN; r_far = NaN; return; end
    if any(diff(j) ~= 1), error('paper_tables:Span', 'P_d >= 0.9 is not one contiguous span of ranges.'); end
    r_near = R(j(1)); r_far = R(j(end));
end

function [d_rule, d_noise] = burial_limits(B, ds, pa)
% Where the full-scene rule starts rejecting the Survivor (recorded by
% buried_survivor_study), and where the Survivor alone falls through P_d = 0.5.
    d_rule = 9.1;                               % older result files: the 2026-10-14 value
    if isfield(B, 'delta_rule'), d_rule = B.delta_rule; end
    k = find(pa < 0.5, 1);
    d_noise = NaN;
    if ~isempty(k) && k > 1
        d_noise = interp1(pa([k - 1, k]), ds([k - 1, k]), 0.5);
    end
end

function [d, n] = mcount(M)
% detected and total targets per class: cued autofocus, gamma = -15 dB, single coverage
    ia = find(abs(M.af_g + 15) < 1e-9, 1);
    n = M.N(:).';
    d = round(squeeze(M.Pd(:, M.icued, ia, 1)).' .* n);
end

function [v, c] = mission(M)
    ia = find(abs(M.af_g + 15) < 1e-9, 1);
    n = M.N(:).'; p = squeeze(M.Pd(:, M.icued, ia, 1)).';
    d = round(p .* n);
    v = ['Survivors ', num2str(d(1)), '/', num2str(n(1)), ' (95\% lower bound ', f(100 * betainv_lower(d(1), n(1)), 0), ...
        '\%), Vehicles ', num2str(d(2)), '/', num2str(n(2)), ', Debris ', num2str(d(3)), '/', num2str(n(3)), ...
        ' (', f(100 * p(3), 0), '\%); ', ...
        f(M.fa_km2(M.icued, ia, 1), 0), ' false alarms per km$^2$'];
    c = '$\gamma = -15$ dB; 3 mm path error; cued autofocus; single coverage';
end

function s = smp_m(M, km2)
    s = [num2str(numel(M.missions)), ' missions, ', num2str(sum(M.N)), ' targets (', ...
        strjoin(arrayfun(@num2str, M.N(:).', 'UniformOutput', false), '/'), '), ', f(km2, 2), ' km$^2$'];
end

function p = betainv_lower(k, n)
% One-sided 95% Clopper-Pearson lower bound for k successes in n trials,
% by bisection on the binomial tail (base MATLAB, no toolbox).
    if k == 0, p = 0; return; end
    tail = @(q) 1 - sum(arrayfun(@(j) nchoosek_safe(n, j) * q^j * (1 - q)^(n - j), 0:k - 1));
    lo = 0; hi = 1;
    for it = 1:60
        mid = (lo + hi) / 2;
        if tail(mid) < 0.05, lo = mid; else, hi = mid; end
    end
    p = (lo + hi) / 2;
end

function c = nchoosek_safe(n, k)
    c = exp(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1));
end

%% ---------------------------------------------------------------- manuscript numbers
function write_numbers(rd, out)
% numbers.tex: one macro per number in the manuscript text. The selections
% are those of table3, so the text and the tables cannot disagree. Refuses
% to write unless the macros are exactly those of numbers_register.csv.
    L = load(fullfile(rd, 'results.mat'), 'cfg', 'res'); cfg = L.cfg; res = L.res;
    H = load(fullfile(rd, 'headline_uncertainty.mat')); Sv = H.Surv; Rs = H.Resc;
    B = load(fullfile(rd, 'buried_survivor_study.mat'));
    C = load(fullfile(rd, 'clutter_study.mat'));
    Qf = load(fullfile(rd, 'sar_study_1.mat')); Qs = load(fullfile(rd, 'sar_study_4.mat'));
    X = load(fullfile(rd, 'sar_model_check.mat')); chk = X.chk;
    R = load(fullfile(rd, 'strip_mission.mat')); K = load(fullfile(rd, 'strip_mission_K.mat'));
    A = load(fullfile(rd, 'a2g_channel_study.mat'));
    n_a2g = 200000;                                          % a2g_channel_study: N draws per case (not saved)
    sg = @(x, n) [repmat('+', 1, double(x > 0 && round(abs(x) * 10^n) > 0)), f(x, n)];   % signed

    % communication
    ns = numel(Sv.seeds);
    fail_r = round(Rs.bler .* Rs.codewords);
    seed_red = 1 - Sv.per_seed(:, 1) ./ Sv.per_seed(:, 2);   % per seed; columns NOMA, OMA
    gp = cfg.code_info_bits / cfg.T_ofdm * (1 - Sv.bler) / 1e6;
    st = res.rate_study;
    ix = find(abs(st.xi - cfg.xi) < 1e-12, 1); ix0 = find(st.xi == 0, 1);
    it = find(abs(st.R2_targets - 1) < 1e-9, 1);
    ip = find(abs(st.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1); [~, ilo] = min(st.ptx_dBm);
    if abs(st.ptx_dBm(ilo) - 7) > 1e-9, error('paper_tables:Numbers', 'The text quotes 7 dBm as the low power.'); end
    gn = @(x, p) sg(100 * st.gain(x, p, it), 1);

    % sensing
    sc = res.scen;
    sw = res.sweep; ips = find(abs(sw.ptx_dBm - cfg.P_tx_dBm) < 1e-9, 1); k1 = find(sw.rcs == 1, 1);
    r90 = last_range(sw.Pd(:, ips, k1), sw.range_m);
    [r90f_near, r90f] = pd_span(sw.Pd_fixed(:, ips, k1), sw.range_m);
    i8 = find(strcmp(C.scr_names, '8 elements'), 1);
    T_list = Qf.T_list; iT = find(abs(T_list - 0.2) < 1e-9); nT = numel(T_list);
    iG = find(Qf.gammas == -15); ia = find(Qf.af_g == -15); i3 = find(abs(Qf.nav_rms - 3e-3) < 1e-9);
    scr02 = [Qf.SCR(1, iT, iG), Qs.SCR(1, iT, iG)];
    if Qf.K ~= Qs.K, error('paper_tables:Numbers', 'The two passes have different interval counts.'); end
    nK = Qf.K;
    det = @(p) num2str(round(nK * p));
    snr_diff = max(arrayfun(@(c) abs(diff(c.snr_dB)), chk));

    % burial
    ds = B.delta_sense(:);
    pa = cellfun(@(s) s.Pd(1), B.sense_alone);
    [d_rule, d_noise] = burial_limits(B, ds, pa);
    bl = @(x) sci_t(B.comm{find(B.delta == x, 1)}.bler(2));
    nX = numel(B.rate_xi); ixb = find(abs(B.rate_xi - B.xi_config) < 1e-12, 1);
    onset = @(r2) onset_delta(B, find(abs(B.rate_R2_targets - r2) < 1e-9, 1), nX, ixb);

    % missions: cued autofocus, gamma = -15 dB; coverage 1 single, 2 double with the single budget
    if ~isequal(R.classes(:).', {'Survivor', 'Vehicle', 'Debris'}) || ~contains(R.cover{2}, '5e-7')
        error('paper_tables:Numbers', 'Unexpected class or coverage order in strip_mission.mat.');
    end
    [dR, nR] = mcount(R); [dk, nk] = mcount(K);
    if ~isequal(nR, nk), error('paper_tables:Numbers', 'The Rayleigh and K missions differ in targets.'); end
    iaR = find(abs(R.af_g + 15) < 1e-9, 1); iaK = find(abs(K.af_g + 15) < 1e-9, 1);
    deb2 = round(R.Pd(3, R.icued, iaR, 2) * nR(3));

    o = A.outage(:, :, 1);                                   % rows: Rescue/Survivor NOMA, Rescue/Survivor OMA

    N = {
        'HeadSeeds', num2str(ns);
        'HeadFramesPerSeed', num2str(Sv.frames / ns);
        'HeadFrames', num2str(Sv.frames);
        'HeadCodewords', sci_t(Sv.codewords);
        'SurvBlerNoma', sci_t(Sv.bler(1));
        'SurvBlerOma', sci_t(Sv.bler(2));
        'SurvReduction', f(100 * (1 - Sv.ratio), 1);
        'SurvReductionLo', f(100 * (1 - Sv.ratio_ci_boot(2)), 1);
        'SurvReductionHi', f(100 * (1 - Sv.ratio_ci_boot(1)), 1);
        'FramesNomaBetter', num2str(round(Sv.frames_noma_better * Sv.frames));   % stored as fractions
        'FramesOmaBetter', num2str(round(Sv.frames_oma_better * Sv.frames));
        'SeedRedMin', f(100 * min(seed_red), 0);
        'SeedRedMax', f(100 * max(seed_red), 0);
        'RescueFailNoma', num2str(fail_r(1));
        'RescueFailOma', num2str(fail_r(2));
        'GoodputNoma', f(gp(1), 2);
        'GoodputOma', f(gp(2), 2);
        'CodedFramesMin', num2str(min(res.coded_frames));
        'CodedFramesMax', num2str(max(res.coded_frames));
        'GainHigh', gn(ix, ip);
        'GainLow', gn(ix, ilo);
        'GainHighPerfect', gn(ix0, ip);
        'GainLowPerfect', gn(ix0, ilo);
        'RateSamples', grouped(cfg.study_fading_samples);
        'OpEbNo', f(res.op.EbNo_dB, 1);
        'BuriedEchoSNR', f(sc.snr_re_dB(1), 1);
        'BuriedIntSNR', f(sc.snr_int_dB(1), 1);
        'BuriedPd', f(sc.Pd(1), 2);
        'BuriedRangeRMSE', f(100 * sc.rmse_range(1), 2);
        'BuriedRangeCRB', f(100 * sc.crb_range(1), 2);
        'BuriedPosRMSE', f(100 * sc.rmse_pos(1), 1);
        'BuriedPosCRB', f(100 * sc.crb_pos(1), 1);
        'ScenFrames', num2str(sc.frames);
        'FalsePerFrame', f(sc.false_per_frame, 2);
        'RangeSteered', f(r90, 0);
        'RangeFixedNear', f(r90f_near, 0);
        'RangeFixed', f(r90f, 0);
        'SweepFrames', num2str(cfg.sense_sweep_frames);
        'SCROneFrame', f(C.SCR_dB(i8, 1), 1);
        'SCRFocusedLo', f(min(scr02), 1);
        'SCRFocusedHi', f(max(scr02), 1);
        'DetIdealFwd', det(Qf.Pd(1, iT, iG));
        'DetIdealSide', det(Qs.Pd(1, iT, iG));
        'DetNoAFFwd', det(Qf.Pd(1, nT + i3, iG));
        'DetNoAFSide', det(Qs.Pd(1, nT + i3, iG));
        'DetAFFwd', det(Qf.Pd_af(i3, ia));
        'DetAFSide', det(Qs.Pd_af(i3, ia));
        'SARIntervals', num2str(nK);
        'ModelCheckPeak', f(max(abs([chk.peak_dB])), 2);
        'ModelCheckSNR', f(snr_diff, 1);
        'DeltaRule', f(d_rule, 1);
        'DeltaNoise', f(d_noise, 1);
        'BurialFrames', num2str(B.sense{1}.frames);
        'BlerZero', bl(0);
        'BlerFive', bl(5);
        'BlerTen', bl(10);
        'OnsetROne', f(onset(1), 0);
        'OnsetRTwo', f(onset(2), 0);
        'Missions', num2str(numel(R.missions));
        'SearchArea', f(R.area1 / 1e6, 2);
        'SurvTotal', num2str(nR(1));
        'VehTotal', num2str(nR(2));
        'DebrisTotal', num2str(nR(3));
        'SurvFoundR', num2str(dR(1));
        'VehFoundR', num2str(dR(2));
        'DebrisFoundR', num2str(dR(3));
        'FAkmR', f(R.fa_km2(R.icued, iaR, 1), 0);
        'SurvLowerR', f(100 * betainv_lower(dR(1), nR(1)), 0);
        'SurvFoundK', num2str(dk(1));
        'VehFoundK', num2str(dk(2));
        'DebrisFoundK', num2str(dk(3));
        'FAkmK', f(K.fa_km2(K.icued, iaK, 1), 0);
        'DebrisFoundDouble', num2str(deb2);
        'OutageFree', f(o(2, 1), 4);
        'OutageRMa', f(o(2, 2), 3);
        'OutageUMa', f(o(2, 3), 2);
        'OutageRMaOma', f(o(4, 2), 3);
        'OutageDraws', sci_t(n_a2g)};

    % the register and the generated set must agree, in both directions
    reg = regexp(fileread(fullfile(out, 'numbers_register.csv')), '(?m)^(\w+),', 'tokens');
    reg = setdiff(cellfun(@(c) c{1}, reg, 'UniformOutput', false), {'macro'});
    missing = setdiff(reg, N(:, 1)); extra = setdiff(N(:, 1), reg);
    if ~isempty(missing) || ~isempty(extra)
        error('paper_tables:Register', 'numbers_register.csv and the generator differ. Missing: %s. Unregistered: %s.', ...
            strjoin(missing, ', '), strjoin(extra, ', '));
    end
    man = dir(fullfile(rd, 'final_suite_manifest.json'));
    stamp = 'no final-suite manifest';
    if ~isempty(man), stamp = ['final-suite manifest of ', man.date]; end
    Lt = {['% generated by paper_tables.m from results/ (', stamp, '); do not edit.'], ...
        '% The source of each macro (dataset, field, units, scenario) is in numbers_register.csv.'};
    for k = 1:size(N, 1)
        Lt{end + 1} = ['\newcommand{\', N{k, 1}, '}{', N{k, 2}, '}']; %#ok<AGROW>
    end
    write_lines(fullfile(out, 'numbers.tex'), Lt, false);
    fprintf('numbers.tex: %d macros written to %s\n', size(N, 1), out);
end

function d = onset_delta(B, q, nX, ixb)
% The smallest extra burial loss with a NOMA rate gain of at least 5 % (xi of the config).
    j = find(B.gain(:, (q - 1) * nX + ixb) >= 0.05, 1);
    if isempty(j)
        error('paper_tables:Numbers', 'No 5 %% gain onset for R2 = %g; the text assumes one.', B.rate_R2_targets(q));
    end
    d = B.delta_fine(j);
end

function s = grouped(x)
% an integer with thin-space thousands groups, as in 20\,000
    s = sprintf('%d', round(x));
    if numel(s) > 4, s = regexprep(s, '(\d)(?=(\d{3})+$)', '$1\\,'); end
end

%% ---------------------------------------------------------------- formatting
function s = f(x, n)
% fixed point, halves rounded away from zero (sprintf alone prints 19/40 as 0.47)
    r = round(abs(x) * 10^n) / 10^n;
    s = sprintf(['%.', num2str(n), 'f'], r);
    if x < 0 && r > 0, s = ['$-$', s]; end
end

function s = pc(x)
% a relative change as a signed percentage
    if x < 0, s = ['$-$', sprintf('%.1f', -100 * x), '\%'];
    else, s = ['+', sprintf('%.1f', 100 * x), '\%']; end
end

function s = rng2(v, n)
    v = sort(v);
    if abs(v(1) - v(end)) < 10^(-n) / 2, s = f(v(1), n); else, s = [f(v(1), n), '--', f(v(end), n)]; end
end

function s = sci_m(x)
% scientific notation, math-mode body (no dollars)
    e = floor(log10(x)); m = x / 10^e;
    if abs(m - 1) < 1e-9, s = ['10^{', num2str(e), '}'];
    else, s = [sprintf('%.2f', m), '\times10^{', num2str(e), '}']; end
end

function s = sci_t(x)
% scientific notation in running text; integers below 1e4 stay plain
    if x == round(x) && x < 1e4, s = num2str(x); return; end
    e = floor(log10(x)); m = x / 10^e;
    if x == round(x), mm = regexprep(sprintf('%.3f', m), '\.?0+$', ''); else, mm = sprintf('%.2f', m); end
    if strcmp(mm, '1'), s = ['$10^{', num2str(e), '}$']; else, s = ['$', mm, '\times10^{', num2str(e), '}$']; end
end

%% ---------------------------------------------------------------- writers
function write_table(out, name, T)
    tc = T.tex_cols; nt = numel(tc);
    % LaTeX ---------------------------------------------------------
    if T.wide, env = 'table*'; else, env = 'table'; end
    colspec = strrep(T.colspec, 'p{', '>{\raggedright\arraybackslash}p{');     % ragged right: no gappy narrow cells
    L = {'% generated by paper_tables.m; needs \usepackage{array}', ...
        ['\begin{', env, '}[!t]'], '\centering', ['\caption{', T.caption, '}'], ['\label{', T.label, '}'], ...
        '\footnotesize', '\setlength{\tabcolsep}{3pt}', '\renewcommand{\arraystretch}{1.15}', ...
        ['\begin{tabular}{', colspec, '}'], '\hline', ...
        [strjoin(cellfun(@(s) ['\textbf{', s, '}'], T.head(tc), 'UniformOutput', false), ' & '), ' \\'], '\hline'};
    for r = 1:size(T.rows, 1)
        row = T.rows(r, :);
        if startsWith(row{1}, '#')
            if r > 1, L{end + 1} = '\hline'; end %#ok<AGROW>
            L{end + 1} = ['\multicolumn{', num2str(nt), '}{l}{\textit{', row{1}(2:end), '}} \\']; %#ok<AGROW>
        else
            L{end + 1} = [strjoin(row(tc), ' & '), ' \\']; %#ok<AGROW>
        end
    end
    L = [L, {'\hline', '\end{tabular}'}];
    if ~isempty(T.note)
        L{end + 1} = ['\par\vspace{2pt}{\scriptsize\raggedright ', T.note, '\par}'];
    end
    L{end + 1} = ['\end{', env, '}'];
    write_lines(fullfile(out, [name, '.tex']), L, false);
    % Markdown ------------------------------------------------------
    nc = numel(T.head);
    head = cellfun(@tex2txt, T.head, 'UniformOutput', false);
    M = {['**', tex2txt(T.caption), '**'], '', ['| ', strjoin(head, ' | '), ' |'], ['|', repmat('---|', 1, nc)]};
    for r = 1:size(T.rows, 1)
        row = cellfun(@tex2txt, T.rows(r, :), 'UniformOutput', false);
        if startsWith(row{1}, '#'), row{1} = ['**', row{1}(2:end), '**']; end
        M{end + 1} = ['| ', strjoin(row, ' | '), ' |']; %#ok<AGROW>
    end
    if ~isempty(T.note), M = [M, {'', tex2txt(T.note)}]; end
    write_lines(fullfile(out, [name, '.md']), M, false);
    % CSV (UTF-8 with BOM, so spreadsheet programs read the symbols) --
    q = @(c) ['"', strrep(c, '"', '""'), '"'];
    V = {strjoin(cellfun(q, head, 'UniformOutput', false), ',')};
    for r = 1:size(T.rows, 1)
        row = cellfun(@tex2txt, T.rows(r, :), 'UniformOutput', false);
        if startsWith(row{1}, '#'), row{1} = row{1}(2:end); end
        V{end + 1} = strjoin(cellfun(q, row, 'UniformOutput', false), ','); %#ok<AGROW>
    end
    write_lines(fullfile(out, [name, '.csv']), V, true);
end

function write_lines(file, lines, bom)
    fid = fopen(file, 'w', 'n', 'UTF-8');
    if fid < 0, error('paper_tables:Write', 'Cannot write %s.', file); end
    cleanup = onCleanup(@() fclose(fid));
    if bom, fwrite(fid, char(65279), 'char'); end
    fwrite(fid, strjoin(lines, newline), 'char');
    fwrite(fid, newline, 'char');
end

%% ---------------------------------------------------------------- LaTeX to text
function s = tex2txt(s)
% LaTeX cell to Unicode text for the Markdown and CSV copies.
    [tok, parts] = regexp(s, '\$([^$]*)\$', 'tokens', 'split');
    out = txt(parts{1});
    for i = 1:numel(tok)
        out = [out, math2txt(tok{i}{1}), txt(parts{i + 1})]; %#ok<AGROW>
    end
    s = out;
end

function s = txt(s)
    s = rep(s, '\\textit\{([^}]*)\}', @(t) ['*', t, '*']);
    s = rep(s, '\\textbf\{([^}]*)\}', @(t) ['**', t, '**']);
    s = rep(s, '\\cite\{([^}]*)\}', @(t) ['[', t, ']']);
    s = strrep(s, '\%', '%'); s = strrep(s, '\&', '&'); s = strrep(s, '\_', '_');
    s = strrep(s, '\ ', ' ');
    s = strrep(s, '---', char(8212)); s = strrep(s, '--', char(8211)); s = strrep(s, '~', ' ');
end

function s = math2txt(s)
    s = strrep(s, '^\circ', char(176));
    cmd = {'\times', char(215); '\xi', char(958); '\Delta', char(916); '\alpha', char(945); ...
           '\gamma', char(947); '\nu', char(957); '\geq', char(8805); '\leq', char(8804); ...
           '\mu', char(181); '\pm', char(177); '\,', ' '};
    for k = 1:size(cmd, 1), s = strrep(s, cmd{k, 1}, cmd{k, 2}); end
    s = rep(s, '\^\{([^}]*)\}', @sup);
    s = rep(s, '\^(\w)', @sup);
    s = rep(s, '_\{([^}]*)\}', @sub);
    s = rep(s, '_(\w)', @sub);
    s = strrep(s, '-', char(8722));
    s = strrep(strrep(s, '{', ''), '}', '');
end

function s = sup(t)
    from = '0123456789-+'; to = char([8304 185 178 179 8308:8313 8315 8314]);
    [ok, i] = ismember(t, from);
    if all(ok), s = to(i); else, s = ['^(', t, ')']; end
end

function s = sub(t)
    from = '0123456789'; to = char(8320:8329);
    [ok, i] = ismember(t, from);
    s = t; s(ok) = to(i(ok));            % digits as subscripts, letters inline
end

function s = rep(s, pat, fun)
    [tok, parts] = regexp(s, pat, 'tokens', 'split');
    out = parts{1};
    for i = 1:numel(tok)
        out = [out, fun(tok{i}{1}), parts{i + 1}]; %#ok<AGROW>
    end
    s = out;
end
