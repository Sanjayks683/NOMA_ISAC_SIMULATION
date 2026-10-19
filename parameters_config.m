function cfg = parameters_config(overrides)
% PARAMETERS_CONFIG Initialize system parameters for 6G NOMA-ISAC UAV simulation.
% Returns a struct containing all configuration parameters.
%
%   cfg = parameters_config(overrides) replaces the defaults of the fields
%   named in the struct overrides BEFORE anything is derived from them, so
%   derived quantities stay consistent. Honoured: window_type,
%   window_sll_dB, taylor_nbar, num_symbols, N_doppler, num_rx,
%   num_range_gates, clutter_on, clutter_gamma_dB, pa_ibo_dB, pn_uav_dBc,
%   pn_ue_dBc, si_isolation_dB, si_cancel, si_ref, delay_spread_ns,
%   code_type, interleave, waveform, cfar_mode (used by the study scripts).
    if nargin < 1
        overrides = struct();
    end

    % 1. System & OFDM Parameters
    cfg.fc = 28e9; % 28 GHz mmWave carrier for the 6G-oriented ISAC study
    cfg.c = 299792458; % Speed of light (m/s); literal avoids a toolbox dependency
    cfg.lambda = cfg.c / cfg.fc;
    cfg.B = 100e6; % Bandwidth B = 100 MHz
    cfg.N_fft = 512; % FFT size
    % The CP must cover the longest two-way radar delay, otherwise the FFT-based
    % range processing in Phase IV loses its circular-convolution assumption.
    % N_cp = 128 -> c*N_cp/(2*fs) = 191.87 m, which matches the comb limit below.
    cfg.N_cp = 128; % Cyclic Prefix length
    cfg.delta_f = cfg.B / cfg.N_fft; % Subcarrier spacing
    cfg.T_sym = 1 / cfg.delta_f; % OFDM symbol duration (without CP)
    cfg.T_ofdm = (cfg.N_fft + cfg.N_cp) / cfg.B; % Total OFDM symbol duration
    % The slow-time aperture sets Doppler resolution, lambda/(2*num_symbols*T_ofdm).
    % 256 symbols -> 3.27 m/s, enough to resolve the 12-14 m/s target set.
    cfg.num_symbols = get_opt(overrides, 'num_symbols', 256); % OFDM symbols per frame (slow-time samples)
    cfg.fs = cfg.B; % Sampling rate

    % 2. NOMA Power Allocation
    cfg.P_total = 1; % Normalized total power
    cfg.alpha1 = 0.2; % Strong User (Rescue Team) power allocation
    cfg.alpha2 = 0.8; % Weak User (Survivor) power allocation
    cfg.xi = 0.01; % Imperfect SIC residual interference factor (1%)

    % 3. Modulation Schemes
    cfg.mod_order_user1 = 4; % QPSK for Strong User
    cfg.mod_order_user2 = 4; % QPSK for Weak User (robust to NOMA interference)

    % OMA baseline modulation, chosen for THROUGHPUT PARITY rather than to
    % match NOMA's constellation. NOMA gives each user every data subcarrier;
    % OMA splits them in half. With both on QPSK the OMA baseline carries half
    % the payload, so any BER comparison is between a scheme with twice the
    % data rate and one with half -- OMA wins on BER by construction and the
    % comparison says nothing. Raising OMA to 16-QAM on its half of the
    % subcarriers equalises the payload (see the assertion at the end of this
    % file) and makes the BER curves directly comparable.
    cfg.mod_order_oma = 16; % 16-QAM per OMA user

    % 4. Pilot Subcarrier Allocation
    cfg.pilot_spacing = 4; % Comb-type: one pilot every 4 subcarriers
    cfg.num_guard_bands = [28; 27]; % Left and right guard bands
    cfg.dc_null = true;

    % Compute subcarrier indices
    usable_start = cfg.num_guard_bands(1) + 1;
    usable_end = cfg.N_fft - cfg.num_guard_bands(2);
    usable_sc = (usable_start:usable_end)';

    dc_idx = (cfg.N_fft/2) + 1;
    if cfg.dc_null
        usable_sc(usable_sc == dc_idx) = [];
    end

    cfg.usable_sc = usable_sc;

    % Pilot indices are defined directly on the subcarrier grid, NOT by indexing
    % into the DC-punctured list. Indexing the punctured list shifts every entry
    % above DC by one, leaving a single gap of (pilot_spacing + 1) in an
    % otherwise uniform comb. The Phase IV range IFFT assumes a uniform comb, so
    % that one gap injects a phase discontinuity across half the aperture: it
    % biases range by ~1 m and lifts range sidelobes from -30 dB to -12 dB,
    % defeating the 60 dB Chebyshev window entirely.
    % Offsetting the comb start so it can never land on the nulled DC bin keeps
    % the spacing exactly uniform.
    pilot_start = usable_start;
    if cfg.dc_null && cfg.pilot_spacing > 1
        % At most pilot_spacing-1 shifts are ever needed; bounded so that a
        % degenerate pilot_spacing of 1 cannot spin forever.
        for shift = 1:(cfg.pilot_spacing - 1)
            if mod(dc_idx - pilot_start, cfg.pilot_spacing) ~= 0
                break;
            end
            pilot_start = pilot_start + 1;
        end
    end
    cfg.pilot_indices = (pilot_start:cfg.pilot_spacing:usable_end)';
    % Data indices
    cfg.data_indices = setdiff(usable_sc, cfg.pilot_indices);

    cfg.num_data_sc = length(cfg.data_indices);
    cfg.num_pilot_sc = length(cfg.pilot_indices);
    % OMA baseline: the data subcarriers split into two contiguous halves
    half_sc = floor(cfg.num_data_sc / 2);
    cfg.oma_sc_u1 = cfg.data_indices(1:half_sc);
    cfg.oma_sc_u2 = cfg.data_indices(half_sc+1:2*half_sc);

    % 4b. Channel coding: rate-1/2, constraint-length-7 convolutional code
    % (generators 133/171 octal, the IEEE 802.11a code), soft-decision Viterbi.
    % One codeword per user per OFDM symbol: 684 coded bits = 336 information
    % bits + 6 tail bits, rate 1/2. NOMA (QPSK on 342 subcarriers) and OMA
    % (16-QAM on 171) both carry exactly one codeword per user per symbol.
    % Fading is flat within a symbol, so each codeword sees a single channel
    % gain and coding cannot average over fades: the block error rate then
    % follows the outage probability (link_outage.m) rather than falling
    % steeply like a coded AWGN curve.
    cfg.code_generators = [133 171];
    cfg.code_constraint = 7;
    cfg.trellis = conv_trellis(cfg.code_constraint, cfg.code_generators);
    cfg.code_coded_bits = cfg.num_data_sc * log2(cfg.mod_order_user1);
    cfg.code_info_bits = cfg.code_coded_bits / cfg.trellis.n - (cfg.code_constraint - 1);
    if cfg.num_data_sc * log2(cfg.mod_order_user2) ~= cfg.code_coded_bits || ...
            floor(cfg.num_data_sc / 2) * log2(cfg.mod_order_oma) ~= cfg.code_coded_bits
        error('parameters_config:CodewordSize', ...
            'Every user must carry exactly one %d-bit codeword per OFDM symbol.', cfg.code_coded_bits);
    end
    % Code, interleaving and waveform options, compared in link_study.m.
    %   code_type  'conv' - the K = 7 convolutional code above
    %              'ldpc' - a rate-1/2 LDPC code of the same length and payload
    %                       (684 coded / 336 information bits), normalised
    %                       min-sum decoding (ldpc_code.m)
    %   interleave 'symbol' - one codeword per OFDM symbol (sees one fade)
    %              'frame'  - every codeword's bits spread over all symbols of
    %                         the frame, which spans about five coherence
    %                         times of the Jakes fading (see fd_max_nlos)
    %   waveform   'ofdm' - data symbols placed directly on the subcarriers
    %              'otfs' - ISFFT (delay-Doppler) spreading over the whole
    %                       data grid of the frame, LMMSE detection
    %              'afdm' - discrete affine Fourier (chirp) spreading over each
    %                       symbol's data subcarriers, LMMSE detection
    % The default is the conservative case the main results use.
    cfg.code_type = get_opt(overrides, 'code_type', 'conv');
    cfg.interleave = get_opt(overrides, 'interleave', 'symbol');
    cfg.waveform = get_opt(overrides, 'waveform', 'ofdm');
    % Detector for OTFS / AFDM (waveform_detect): 'lmmse' (one-shot linear,
    % the main results) or 'vamp' (iterative, cfg.detector_iters iterations).
    cfg.detector = get_opt(overrides, 'detector', 'lmmse');
    cfg.detector_iters = get_opt(overrides, 'detector_iters', 6);
    if strcmp(cfg.code_type, 'ldpc')
        cfg.ldpc = ldpc_code(cfg.code_coded_bits, cfg.code_info_bits, 7);
    end

    % 5. UAV & Target Kinematics
    cfg.uav_pos = [0; 0; 50]; % UAV position [x; y; z] (m)
    cfg.uav_velocity = [15; 0; 0]; % UAV velocity [vx; vy; vz] (m/s)

    % Multi-Target Setup
    cfg.num_targets = 3;
    cfg.target_labels = {'Survivor', 'Vehicle', 'Debris'};
    cfg.targets = struct('pos', {}, 'rcs', {}, 'range_vec', {}, 'target_range', {}, 'los_unit_vec', {}, 'v_radial', {}, 'fd_target', {});

    % Target 1 (Trapped Survivor)
    cfg.targets(1).pos = [100; 50; 0];
    cfg.targets(1).rcs = 1.0;

    % Target 2 (Rescue Vehicle)
    cfg.targets(2).pos = [80; -30; 0];
    cfg.targets(2).rcs = 5.0;

    % Target 3 (Debris/Rubble)
    cfg.targets(3).pos = [150; 20; 0];
    cfg.targets(3).rcs = 0.3;

    for t_idx = 1:cfg.num_targets
        range_vec = cfg.targets(t_idx).pos - cfg.uav_pos;
        cfg.targets(t_idx).range_vec = range_vec;
        cfg.targets(t_idx).target_range = norm(range_vec);
        cfg.targets(t_idx).los_unit_vec = range_vec / cfg.targets(t_idx).target_range;
        cfg.targets(t_idx).v_radial = dot(cfg.uav_velocity, cfg.targets(t_idx).los_unit_vec);
        cfg.targets(t_idx).fd_target = 2 * cfg.targets(t_idx).v_radial * cfg.fc / cfg.c;
    end

    % 5b. Receive array
    % The UAV radar receives on a uniform linear array of num_rx elements,
    % half a wavelength apart, lying horizontally and perpendicular to the
    % sector's boresight azimuth. Digital beams across the sector give each
    % detection an angle, and with the known altitude a ground position; they
    % also add num_rx of coherent receive gain and suppress clutter from other
    % directions. num_rx = 1 restores the single sector receive antenna.
    % The transmitter keeps the one fixed sector beam (section 6b).
    cfg.num_rx = get_opt(overrides, 'num_rx', 8);
    cfg.rx_spacing_wl = 0.5;                  % element spacing (wavelengths)
    cfg.sector_center_deg = [3, 24];          % sector boresight [azimuth, depression] (deg)
    az0 = cfg.sector_center_deg(1);
    cfg.array_axis = [-sind(az0); cosd(az0); 0];   % horizontal, normal to boresight
    cfg.array_boresight = [cosd(az0); sind(az0); 0];
    for t_idx = 1:cfg.num_targets
        % Direction cosine along the array axis; for a ground point it is the
        % cross-boresight offset over the slant range.
        cfg.targets(t_idx).u = dot(cfg.targets(t_idx).los_unit_vec, cfg.array_axis);
    end
    % Detection beams: a Chebyshev taper holds the array sidelobes at
    % -array_taper_sll_dB (clutter from other directions, and one target's
    % sidelobes on another), and the beams are spaced 1/num_rx apart in u,
    % about half the tapered beamwidth, across the sector plus half a beam.
    cfg.array_taper_sll_dB = 30;
    if cfg.num_rx > 1
        taper = sense_window(struct('window_type', 'chebwin', 'window_sll_dB', cfg.array_taper_sll_dB), cfg.num_rx);
        cfg.beam_u = (floor(-0.45 * cfg.num_rx):ceil(0.55 * cfg.num_rx)) / cfg.num_rx;
        cfg.beam_weights = (taper .* array_steering(cfg, cfg.beam_u)) / norm(taper);   % unit norm
        % Mainlobe half-width in beams, and the array's peak sidelobe. A u offset
        % of du is du*spacing cycles per element, so an M-point spatial FFT bin
        % is 1/(M*spacing) in u.
        [hw_bins, psl_arr] = window_metrics(taper, 1024);
        cfg.beam_guard = ceil(hw_bins / (1024 * cfg.rx_spacing_wl) * cfg.num_rx);
        cfg.array_psl_dB = psl_arr;
        cfg.array_reject_dB = -psl_arr - 10;
    else
        cfg.beam_u = 0;
        cfg.beam_weights = 1;
        cfg.beam_guard = 0;
        cfg.array_psl_dB = -Inf;
        cfg.array_reject_dB = Inf;
    end

    % NOMA user to radar target association. The two comm users are physically
    % co-located with two of the sensed targets, so each one sees that target's
    % LoS Doppler.
    cfg.user1_target_idx = 2; % Strong user = Rescue Team, riding the Rescue Vehicle
    cfg.user2_target_idx = 1; % Weak user   = Survivor, who is also radar Target 1
    % The comm link is one-way (UAV -> user), so its Doppler is v/lambda. The
    % radar fd_target above is two-way (2v/lambda) and must not be reused here.
    cfg.fd_user1 = cfg.targets(cfg.user1_target_idx).v_radial / cfg.lambda;
    cfg.fd_user2 = cfg.targets(cfg.user2_target_idx).v_radial / cfg.lambda;

    % Convenience aliases for the primary sensing target (Target 1)
    cfg.target_pos = cfg.targets(1).pos;
    cfg.target_range = cfg.targets(1).target_range;
    cfg.v_radial = cfg.targets(1).v_radial;
    cfg.fd_target = cfg.targets(1).fd_target;

    % 6. A2G Channel Parameters
    cfg.K_factor_dB_strong = 10; % Rician K-factor for Strong user (dB)
    cfg.K_factor_dB_weak = 5; % Rician K-factor for Weak user (dB)
    cfg.weak_user_penalty_dB = 10; % Extra path loss for weak user (rubble/distance)
    % The Survivor is buried. weak_user_penalty_dB is its link's loss against
    % the Rescue Team: the free-space loss of its greater distance plus one
    % pass through the rubble. Its radar echo crosses the same rubble twice,
    % so the Survivor target carries twice the rubble part as echo_loss_dB
    % (the distance part is already in the radar equation). Studies of
    % targets on the surface (clutter_study, the focused-mode studies and the
    % missions) set survivor_buried = false. target_echo_snr applies it.
    cfg.survivor_buried = get_opt(overrides, 'survivor_buried', true);
    R_users = [cfg.targets([cfg.user1_target_idx, cfg.user2_target_idx]).target_range];
    cfg.survivor_rubble_dB = cfg.weak_user_penalty_dB - 20*log10(R_users(2) / R_users(1));   % one way
    [cfg.targets.echo_loss_dB] = deal(0);
    if cfg.survivor_buried
        cfg.targets(cfg.user2_target_idx).echo_loss_dB = 2 * cfg.survivor_rubble_dB;
    end
    cfg.target_rcs = cfg.targets(1).rcs; % Radar Cross Section (m^2)
    % Time correlation of the NLoS (scattered) component. The scatterers around
    % a ground user see the full UAV speed, so the maximum Doppler is |v|/lambda
    % (1.40 kHz at 15 m/s and 28 GHz). Phase II draws it with Clarke/Jakes
    % correlation J0(2*pi*fD*k*T_ofdm) at every lag k (jakes_process.m): 0.5
    % after 27 symbols, zero at 43, and a coherence time of 0.423/fD = 302 us,
    % about 47 OFDM symbols, so a 256-symbol frame spans about five of them.
    cfg.fd_max_nlos = norm(cfg.uav_velocity) / cfg.lambda;

    % 6b. Link budget
    % The radar SNR follows the radar equation (radar_snr.m) with thermal
    % noise kT0*F*fs, so no gain is tuned to the results, and the same
    % transmit power sets where the comm users sit on the Eb/No axis
    % (comm_operating_point.m).
    cfg.P_tx_dBm = 27;   % UAV transmit power: 0.5 W, the P_max of Lyu et al., IEEE TWC 2023
    % One fixed sector beam covers the search area: the targets span -21 to
    % +27 deg in azimuth and 18 to 30 deg below the horizon. Gain of a beam
    % with half-power widths theta_az x theta_el (deg): G = eta*41253/(az*el).
    cfg.sector_beamwidth_deg = [50, 15];   % [azimuth, elevation]
    cfg.aperture_efficiency = 0.6;
    cfg.G_tx_dBi = 10*log10(cfg.aperture_efficiency * 41253 / prod(cfg.sector_beamwidth_deg)); % 15.2 dBi
    % Receive gain per array element: patch elements, 100 deg wide in azimuth
    % and shaped like the sector in elevation. Coherent beamforming adds
    % 10*log10(num_rx) on top (9.0 dB for 8 elements). With num_rx = 1 the
    % sector antenna itself receives, as in the monostatic single-antenna model.
    if cfg.num_rx > 1
        cfg.rx_element_beamwidth_deg = [100, cfg.sector_beamwidth_deg(2)];
    else
        cfg.rx_element_beamwidth_deg = cfg.sector_beamwidth_deg;
    end
    cfg.G_rx_dBi = 10*log10(cfg.aperture_efficiency * 41253 / prod(cfg.rx_element_beamwidth_deg));
    % Antenna patterns (sector_gain.m): flat over the beamwidth, which is what
    % the link budget assumes for every target inside the sector, falling
    % linearly in dB over sector_rolloff_deg to a sidelobe floor. They only
    % shape the ground clutter; targets are always inside the sector.
    cfg.sector_sll_dB = -20;
    cfg.sector_rolloff_deg = 5;
    cfg.NF_radar_dB = 7;                   % UAV radar receiver noise figure at 28 GHz
    cfg.L_sys_dB = 3;                      % radar system losses (beam shape, implementation)
    cfg.G_ue_dBi = 5;                      % ground terminal antenna gain
    cfg.NF_ue_dB = 9;                      % ground terminal noise figure (3GPP FR2 UE class)
    cfg.k_B = 1.380649e-23;                % Boltzmann constant (J/K)
    cfg.T0 = 290;                          % reference noise temperature (K)
    % Oxygen and water-vapour absorption at 28 GHz is ~0.1 dB/km, negligible
    % over 200 m, and is left out.

    % 6c. Hardware impairments and multipath (all off by default: the main
    % results are for an ideal radio; impairment_study.m switches them on).
    %  PA: Rapp model of smoothness pa_rapp_p at pa_ibo_dB input back-off from
    %      saturation, applied to the transmitted time signal (pa_model.m).
    %  Phase noise: free-running (Wiener) oscillators specified by their
    %      phase-noise level at 1 MHz offset (phase_noise.m). The radar mixes
    %      with the same oscillator it transmits with, so only the change over
    %      the echo delay remains; the comm link sees UAV + UE noise in full.
    %  Self-interference: direct Tx-to-Rx coupling at si_isolation_dB below
    %      the transmit power, a 3-tap static channel (radar_si.m), removed by
    %      a least-squares digital canceller that references either the
    %      digital waveform ('digital') or an observation of the PA output
    %      ('pa_output').
    %  Multipath: the scattered part of each comm channel spread over delay
    %      with an exponential profile of RMS width delay_spread_ns; the
    %      receiver then estimates the channel over delay (ofdm_demod_ls).
    cfg.pa_ibo_dB = get_opt(overrides, 'pa_ibo_dB', Inf);
    cfg.pa_rapp_p = 2;
    cfg.pn_uav_dBc = get_opt(overrides, 'pn_uav_dBc', -Inf);   % dBc/Hz at 1 MHz
    cfg.pn_ue_dBc = get_opt(overrides, 'pn_ue_dBc', -Inf);
    cfg.si_isolation_dB = get_opt(overrides, 'si_isolation_dB', Inf);
    cfg.si_cancel = get_opt(overrides, 'si_cancel', true);
    cfg.si_ref = get_opt(overrides, 'si_ref', 'digital');
    cfg.si_est_taps = 4;
    cfg.delay_spread_ns = get_opt(overrides, 'delay_spread_ns', 0);
    % Channel taps at the sample spacing out to five RMS widths (one tap for
    % flat fading), which is also the delay span the receiver estimates.
    cfg.ce_taps = 1 + ceil(5 * cfg.delay_spread_ns * 1e-9 * cfg.fs * (cfg.delay_spread_ns > 0));
    if cfg.ce_taps > cfg.N_cp
        error('parameters_config:DelaySpread', 'Delay spread exceeds the cyclic prefix.');
    end

    % 6d. Ground clutter (radar_clutter.m; off in the main results, swept in
    % clutter_study.m). Constant-gamma model sigma0 = gamma*sin(grazing),
    % Rayleigh patches of 1 deg x one range sample over the whole ground ring
    % out to the processed range, weighted by the two-way antenna pattern,
    % each with the Doppler of its direction relative to the UAV's motion.
    % gamma = -15 dB is typical of rough ground at Ka band; rubble and urban
    % debris run -10 to -15 dB, smooth soil and concrete -20 to -30 dB.
    cfg.clutter_on = get_opt(overrides, 'clutter_on', false);
    cfg.clutter_gamma_dB = get_opt(overrides, 'clutter_gamma_dB', -15);
    cfg.clutter_az_step_deg = 1;

    % 6e. Stationary-target mode: focused long integration (sar_tile.m,
    % sar_study.m). A 1.6 ms frame cannot separate a stationary target from
    % the ground around it: both have the Doppler of the UAV's motion, and
    % the Doppler cell spans ~30 deg of azimuth. Integrating coherently over
    % sar_T_cpi seconds of flight (a synthetic aperture v*T long) and
    % focusing by backprojection onto a ground grid shrinks the cross-range
    % cell to lambda*R/(2*v*T*|sin(azimuth)|): 0.49 m for the Survivor at
    % T = 0.2 s instead of ~30 m, so the clutter sharing its cell drops by
    % ~17 dB. Near the flight direction the cell is wider (2.2 m for the
    % Debris at 7.6 deg azimuth): forward-looking SAR resolves poorly. Backprojection follows each pixel's exact range history, so
    % range migration (up to 5 m over 0.4 s) and the Doppler rate are
    % handled without approximation. The communication waveform is
    % unchanged; this is a different use of the same echoes.
    %  - slow time is presummed over sar_presum OFDM symbols after
    %    Doppler-centroid correction to the imaged tile (PRF 9.77 kHz; the
    %    ground within +-50 deg of the tile spans +-1 kHz around the
    %    centroid, so the presum loss is < 0.2 dB and nothing aliases);
    %  - each image is a tile of sar_tile_m (ground range x cross range)
    %    around a candidate position, pixels sar_pixel_m;
    %  - clutter patches are sar_patch_m apart (slant range x arc), finer
    %    than the finest resolution cell, over +-sar_az_span_deg around the
    %    tile and +-5 deg around its left/right mirror, which has the same
    %    range history in this near-forward geometry;
    %  - the UAV trajectory is assumed known (GNSS/INS after motion
    %    compensation); sar_nav_rms_mm adds residual path errors to test
    %    how much the focusing tolerates.
    cfg.sar_presum = 16;
    cfg.sar_T_cpi = [0.05, 0.1, 0.2, 0.4];   % integration times imaged (s), nested
    cfg.sar_tile_m = [24, 20];               % tile extent: ground range x cross range (m)
    cfg.sar_pixel_m = [0.25, 0.1];           % pixel spacing (m)
    cfg.sar_patch_m = [0.5, 0.15];           % clutter patch spacing: slant range x arc (m)
    cfg.sar_az_span_deg = 20;                % clutter simulated within +-20 deg of the tile
    cfg.sar_nav_rms_mm = [1, 3, 10];         % residual trajectory error cases
    cfg.sar_nav_T = 0.2;                     % ... applied to this integration time
    % Autofocus (sar_autofocus.m): the error cases are also formed from
    % sar_af_subap sub-apertures (~3 ms each) and refocused by maximising
    % image sharpness, with the phase correction held to a Legendre
    % polynomial of order sar_af_order. Free per-sub-aperture phases sharpen
    % pure speckle into false peaks (+3 dB on a clutter-only tile); order 6
    % follows 0.5-5 Hz sway over 0.2 s and adds < 0.6 dB to speckle.
    cfg.sar_af_subap = 64;
    cfg.sar_af_order = 6;
    cfg.sar_af_gammas = [-20, -15, -10];     % clutter levels at which autofocus is run
    cfg.sar_gamma_ref_dB = -15;              % clutter is simulated at this gamma and rescaled

    % Sensing range sweep (phase5): a single target moved along the Survivor's
    % azimuth, on the ground, for every combination of transmit power and RCS.
    % It is run twice on the same draws: with the sector re-aimed at the
    % target (beyond ~176 m the fixed 15 deg elevation beam would have to be
    % steered down; the power limit) and with the configured fixed sector's
    % patterns (phase5_benchmarking). Either way the target sits in the best
    % of the detection beams: the array is
    % modelled by its beamforming gain towards the target, which is exact for
    % one target in noise.
    cfg.sense_sweep_range_m = 60:20:560;               % slant range (UAV altitude 50 m)
    cfg.sense_sweep_ptx_dBm = cfg.P_tx_dBm + [-20, -10, 0];
    cfg.sense_sweep_rcs = [0.3, 1, 5];                 % Debris, Survivor, Vehicle classes
    cfg.sense_sweep_frames = 100;                      % frames per (range, power, RCS)

    % 7. Radar Processing Parameters
    % Sensing uses EVERY active subcarrier, not just the pilot comb: the ISAC
    % transmitter knows its own data symbols. The fast-time aperture is the
    % contiguous band from the first to the last usable subcarrier (the DC null
    % inside it carries no energy and contributes a zero sample).
    cfg.sense_rows = (usable_start:usable_end)';
    cfg.N_range = 1024;  % Range IFFT length over the 457-row band (2.24x zero-padding)
    cfg.N_doppler = get_opt(overrides, 'N_doppler', 2 * cfg.num_symbols); % Zero-padded Doppler FFT length
    % Taper for range and Doppler processing (sense_window.m).
    % Taylor 40 dB (nbar = 4). With the single sector antenna a 60 dB
    % Chebyshev was needed: the Taylor's sidelobes more than doubled the
    % Survivor's range RMSE, because the Survivor shares a Doppler row with
    % the 10.7 dB stronger Vehicle 23 m away. With the 8-element array the two
    % fall in different beams, 30 dB of array sidelobe apart, and
    % window_study.m favours the Taylor 40 dB taper: RMSE 1.6-1.8x the CRB
    % instead of 2.0-2.2x and 20 m more detection range, at the same ghost
    % and false-alarm rates. Taylor 30 dB loses the Debris.
    cfg.window_type = get_opt(overrides, 'window_type', 'taylorwin'); % 'chebwin' | 'taylorwin' | 'hann' | 'rect'
    cfg.window_sll_dB = get_opt(overrides, 'window_sll_dB', 40);      % sidelobe level for chebwin / taylorwin
    cfg.taylor_nbar = get_opt(overrides, 'taylor_nbar', 4);          % near-in sidelobes held at the level
    % CFAR guard cells must cover the window's mainlobe, or the target's own
    % mainlobe skirt lands in the training cells and raises its threshold (a
    % guard of 2 once left 4 training cells on a 60 dB Chebyshev mainlobe). The
    % first-null half-width, in zero-padded bins, is measured from the window's
    % own spectrum, so the guard follows whichever window is chosen.
    w_rng = sense_window(cfg, numel(cfg.sense_rows));
    w_dop = sense_window(cfg, cfg.num_symbols);
    [hw_rng, psl_rng] = window_metrics(w_rng, cfg.N_range);
    [hw_dop, psl_dop] = window_metrics(w_dop, cfg.N_doppler);
    cfg.cfar_guard = [hw_rng, hw_dop];   % [range, doppler]
    cfg.window_psl_dB = max(psl_rng, psl_dop);
    cfg.cfar_train = [4, 4];   % [range, doppler] training cells
    % Peak extraction claims a mainlobe box of this size around each peak
    % (non-maximum suppression); it is the CFAR guard unless the CFAR changes.
    cfg.nms_box = cfg.cfar_guard;
    % cfar_mode 'range': training cells along range only (16 each side, in the
    % same Doppler bin). Ground clutter piles up in a narrow band of Doppler
    % bins, so a 2D window straddles its edges, underestimates it at its
    % centre and fires on clutter; along range at one Doppler bin the clutter
    % is close to homogeneous (clutter_study.m compares the two).
    cfg.cfar_mode = get_opt(overrides, 'cfar_mode', 'ca2d');
    if strcmp(cfg.cfar_mode, 'range')
        cfg.cfar_guard = [hw_rng, 0];
        cfg.cfar_train = [16, 0];
    end
    cfg.cfar_Pfa = 1e-6;       % Design probability of false alarm per cell
    % The threshold factor is calibrated on noise-only frames (cfar_calibrate.m)
    % because zero-padding correlates neighbouring cells and the textbook
    % factor then gives several times the design Pfa.
    cfg.cfar_calib_frames = 20;
    % A detection on the same range row or Doppler column as a stronger one, and
    % more than cfg.sidelobe_reject_dB below it, is taken to be a processing
    % artefact of that peak rather than a target. Two artefacts set the level:
    %  - the DC null, a missing frequency sample inside the sensing band. Its
    %    error term is flat in range and coherent in Doppler, so every strong
    %    return carries a pedestal 20*log10(w_dc/sum(w)) below it along its
    %    whole Doppler row (-46.8 dB for the 60 dB Chebyshev);
    %  - the window's own peak sidelobe (cfg.window_psl_dB).
    % The margins (12 dB on the pedestal, 10 dB on the sidelobe) cover their
    % noise-like peaks and the sum of several targets' artefacts. The matched
    % filter's data-dependent floor (about -54 dB, white) is handled by the CFAR
    % like noise. The threshold caps the same-row dynamic range; the targets
    % here span 20.5 dB.
    if cfg.dc_null
        cfg.dc_pedestal_dB = 20*log10(w_rng(cfg.sense_rows == dc_idx) / sum(w_rng));
    else
        cfg.dc_pedestal_dB = -Inf;
    end
    cfg.sidelobe_reject_dB = min(-cfg.dc_pedestal_dB - 12, -cfg.window_psl_dB - 10);
    cfg.max_target_speed = 50; % Velocity blanking threshold (m/s)
    % Association gates. A detection is credited to a target only if it falls
    % inside BOTH gates; a range-only gate let noise hits with arbitrary
    % velocity count as detections at low SNR.
    cfg.detection_gate_m = 3;    % ~2 range resolution cells
    cfg.detection_gate_mps = 3;  % ~1 velocity resolution cell
    % RMSE is only reported (printed and plotted) where P_d reaches this value;
    % below it the handful of detections says little about the estimator.
    cfg.rmse_min_pd = 0.5;

    % 8. Simulation Parameters
    cfg.EbNo_dB_range = 0:2:30;
    % Monte Carlo iterations per Eb/No point.
    %   20  -> quick iteration while developing (P_d resolution 0.05)
    %   200 -> publication figures
    % Fading is flat across the band and correlated over ~47 symbols, so bit
    % errors arrive in bursts: a frame holds about five coherence times, not
    % 35M independent bits. Phase V therefore treats the frame as the
    % independent trial: 95% confidence intervals are frame-level, and a point
    % with no errors is reported as "0 in N" with its 95% upper bounds (see
    % zero_error_bound.m), never as 1/(total bits).
    cfg.num_monte_carlo = 200;
    % Comm points keep adding frames until every BER interval is within 25% of
    % its value, up to a cap; points with no errors run to the cap. 200 frames
    % do not resolve the high-SNR OMA points (BER ~1e-7), hence the cap of 2000.
    cfg.mc_max_frames = 2000;
    cfg.ber_ci_rel_target = 0.25;
    cfg.mc_check_every = 50;
    % Channel decoding costs ~0.2 s per frame, so it has its own stopping rule
    % (the same 25% target on the block error rates) and a lower cap. The
    % exact outage probability covers the region below what it resolves.
    cfg.coded_max_frames = 600;

    % 8b. NOMA vs OMA rate study (noma_rate_study.m): both schemes optimised,
    % compared by the strong user's rate at a guaranteed weak-user rate.
    cfg.study_xi = [0, 1e-3, 1e-2, 3e-2, 1e-1];   % SIC residual factors
    cfg.study_ptx_dBm = cfg.sense_sweep_ptx_dBm;   % transmit powers (dBm)
    cfg.study_R2_targets = [0.5, 1, 2];            % Survivor rates (bit/s/Hz)
    cfg.study_fading_samples = 20000;

    % 9. Pilot sequence
    % Fixed QPSK pilots, a DIFFERENT sequence in every OFDM symbol
    % [num_pilot_sc x num_symbols], as 5G reference signals are scrambled per
    % symbol. With the same pilots in every symbol, part of a symbol's
    % neighbour correlated with it through the pilot comb, and a comb of
    % spacing 4 repeats every N_fft/4 = 128 samples = one range gate: any echo
    % that straddled two symbols (every echo, in the later gates) left a
    % coherent ghost exactly 191.87 m from the target, 20 dB down.
    % The pilots and the bit interleaver come from a private stream (seed 42),
    % so building a configuration never touches the global random stream:
    % each study's own seed (reproducibility_seed, or its scene seeds) governs
    % its draws.
    fixed = RandStream('mt19937ar', 'Seed', 42);
    pilot_bits = randi(fixed, [0 1], cfg.num_pilot_sc * log2(4) * cfg.num_symbols, 1);
    cfg.pilot_sequence = reshape(qam_modulate(pilot_bits, 4), cfg.num_pilot_sc, cfg.num_symbols);
    % Fixed random bit interleaver for every codeword (see channel_encode)
    cfg.interleaver = randperm(fixed, cfg.code_coded_bits).';
    % Frame interleaver (interleave = 'frame'), also from its own stream.
    if strcmp(cfg.interleave, 'frame')
        cfg.frame_interleaver = randperm(RandStream('mt19937ar', 'Seed', 11), ...
            cfg.code_coded_bits * cfg.num_symbols).';
    end
    % Delay-domain LS channel estimator: projects the pilot LS estimates onto
    % the first ce_taps delay taps and evaluates them on every subcarrier.
    % With one tap this is the plain average over the comb.
    f_pilot = (cfg.pilot_indices - cfg.N_fft/2 - 1) * cfg.delta_f;
    f_all = ((1:cfg.N_fft).' - cfg.N_fft/2 - 1) * cfg.delta_f;
    taps = 0:cfg.ce_taps-1;
    cfg.ce_proj = exp(-1i * 2 * pi * f_all * taps / cfg.fs) * ...
        pinv(exp(-1i * 2 * pi * f_pilot * taps / cfg.fs));

    % Derived limits, printed so that violations are obvious.
    % With all subcarriers in use the frequency sampling interval is delta_f, so
    % the grid limit c/(2*delta_f) is 767 m. On its own the CP (191.87 m) would
    % be the binding constraint: an echo delayed by more than the CP spills into
    % the next symbol's FFT window. Phase IV therefore processes num_range_gates range
    % gates, the g-th with its FFT window delayed by g*N_cp samples, so that
    % echoes with delays in [g*N_cp, (g+1)*N_cp] are again cyclic shifts inside
    % that window (range_gates in phase4). The gates are stitched into one
    % map covering num_range_gates CP lengths, with the overhead unchanged; a
    % longer CP would buy the same range at 20 % -> 33 % overhead. The
    % receiver records (num_range_gates - 1)*N_cp samples past the end of the
    % frame so that the last symbol's late gates are complete. The map keeps
    % one CFAR half-window beyond the last gate as training cells.
    cfg.num_range_gates = get_opt(overrides, 'num_range_gates', 3);
    cp_range_limit = cfg.c * cfg.N_cp / (2 * cfg.fs);
    grid_range_limit = cfg.c / (2 * cfg.delta_f);
    cfg.range_gate_bins = cfg.N_cp * cfg.N_range / cfg.N_fft;   % range bins per gate
    if cfg.range_gate_bins ~= round(cfg.range_gate_bins)
        error('parameters_config:GateBins', 'N_cp*N_range/N_fft must be an integer.');
    end
    cfg.sense_range_limit = min(cfg.num_range_gates * cp_range_limit, grid_range_limit);
    range_bin = grid_range_limit / cfg.N_range;
    cfg.N_range_keep = cfg.num_range_gates * cfg.range_gate_bins ...
        + cfg.cfar_guard(1) + cfg.cfar_train(1);
    if cfg.N_range_keep > cfg.N_range
        error('parameters_config:TooManyGates', 'The range gates exceed the range grid.');
    end
    cfg.num_rx_samples = (cfg.N_fft + cfg.N_cp) * cfg.num_symbols + (cfg.num_range_gates - 1) * cfg.N_cp;
    range_resolution = cfg.c / (2 * numel(cfg.sense_rows) * cfg.delta_f);
    vel_resolution = cfg.lambda / (2 * cfg.num_symbols * cfg.T_ofdm);
    max_range = max([cfg.targets.target_range]);

    % Summary print
    fprintf('=== NOMA-ISAC Simulation Parameters ===\n');
    fprintf('Carrier Freq: %.2f GHz, Bandwidth: %.1f MHz\n', cfg.fc/1e9, cfg.B/1e6);
    fprintf('N_fft: %d, N_cp: %d, Symbols: %d\n', cfg.N_fft, cfg.N_cp, cfg.num_symbols);
    fprintf('Data SCs: %d, Pilot SCs: %d (comb spacing %d, uniform)\n', ...
        cfg.num_data_sc, cfg.num_pilot_sc, cfg.pilot_spacing);
    fprintf('NOMA Power - Strong (a1): %.2f, Weak (a2): %.2f\n', cfg.alpha1, cfg.alpha2);
    fprintf('Sensing band: %d subcarriers; range %.2f m (%d gates of %.2f m CP) / %.2f m (grid); furthest target %.2f m\n', ...
        numel(cfg.sense_rows), cfg.sense_range_limit, cfg.num_range_gates, cp_range_limit, grid_range_limit, max_range);
    if cfg.num_rx > 1
        fprintf('Receive array: %d elements (%.1f dBi each, +%.1f dB beamforming), %d beams, taper %d dB, beam guard %d\n', ...
            cfg.num_rx, cfg.G_rx_dBi, 10*log10(cfg.num_rx), numel(cfg.beam_u), cfg.array_taper_sll_dB, cfg.beam_guard);
    end
    fprintf('Range resolution c/2B: %.2f m (bin %.2f m); velocity resolution: %.2f m/s (bin %.2f m/s)\n', ...
        range_resolution, range_bin, vel_resolution, ...
        cfg.lambda / (2 * cfg.N_doppler * cfg.T_ofdm));
    fprintf('Window %s: peak sidelobe %.1f dB, CFAR guard [range doppler] = [%d %d] cells, artefact rejection %.1f dB\n', ...
        cfg.window_type, cfg.window_psl_dB, cfg.cfar_guard(1), cfg.cfar_guard(2), cfg.sidelobe_reject_dB);
    fprintf('Target Range: %.2f m, Radial Vel: %.2f m/s, Doppler: %.2f Hz\n', ...
        cfg.target_range, cfg.v_radial, cfg.fd_target);
    fprintf('Link budget: P_tx %.1f dBm, Tx sector %.1f dBi, Rx %.1f dBi per element, radar NF %.1f dB, losses %.1f dB\n', ...
        cfg.P_tx_dBm, cfg.G_tx_dBi, cfg.G_rx_dBi, cfg.NF_radar_dB, cfg.L_sys_dB);
    fprintf('Survivor: buried %d; rubble %.2f dB one way (link), echo loss %.2f dB (two way)\n', ...
        cfg.survivor_buried, cfg.survivor_rubble_dB, cfg.targets(cfg.user2_target_idx).echo_loss_dB);
    fprintf('=======================================\n');

    % Fail loudly rather than producing quietly wrong range estimates
    if max(max_range, max(cfg.sense_sweep_range_m)) > cfg.sense_range_limit
        error('parameters_config:RangeAmbiguity', ...
            ['Target or sweep point at %.2f m exceeds the processed range (%.2f m). ' ...
             'Increase num_range_gates.'], max(max_range, max(cfg.sense_sweep_range_m)), ...
            cfg.sense_range_limit);
    end
    if min(cfg.sense_sweep_range_m) <= cfg.uav_pos(3)
        error('parameters_config:SweepBelowAltitude', ...
            'Sweep ranges must exceed the UAV altitude (%.0f m) for a ground target.', cfg.uav_pos(3));
    end
    % The LS estimator in ofdm_demod_ls only needs pilots, but a uniform comb
    % keeps the option of frequency-domain interpolation open, and a punctured
    % comb here was once the cause of a 1 m range bias.
    if any(diff(cfg.pilot_indices) ~= cfg.pilot_spacing)
        error('parameters_config:NonUniformComb', 'Pilot comb is not uniformly spaced.');
    end

    % Throughput parity between NOMA and the OMA baseline. Without this the BER
    % comparison is meaningless: NOMA would be carrying twice the payload.
    half_sc = floor(cfg.num_data_sc / 2);
    bits_noma_u1 = cfg.num_data_sc * log2(cfg.mod_order_user1);
    bits_noma_u2 = cfg.num_data_sc * log2(cfg.mod_order_user2);
    bits_oma_per_user = half_sc * log2(cfg.mod_order_oma);
    fprintf('Payload per OFDM symbol: NOMA %d + %d bits | OMA %d + %d bits\n', ...
        bits_noma_u1, bits_noma_u2, bits_oma_per_user, bits_oma_per_user);
    if bits_oma_per_user ~= bits_noma_u1 || bits_oma_per_user ~= bits_noma_u2
        warning('parameters_config:ThroughputMismatch', ...
            ['OMA baseline carries %d bits/user/symbol vs NOMA %d and %d. The BER ' ...
             'comparison is not like-for-like. Pick mod_order_oma so that ' ...
             'floor(num_data_sc/2)*log2(mod_order_oma) equals num_data_sc*log2(mod_order_userX).'], ...
            bits_oma_per_user, bits_noma_u1, bits_noma_u2);
    end
end

function [halfwidth, psl_dB] = window_metrics(w, N_pad)
% WINDOW_METRICS Mainlobe first-null half-width (in bins of an N_pad-point
%   transform, rounded up) and peak sidelobe level (dB) of window w, measured
%   from its spectrum on a grid 16x finer than the N_pad bins.
    M = max(16 * N_pad, 8 * numel(w));
    W = abs(fft(w(:), M));
    W = W / W(1);
    k = 2;
    while k < M/2 && ~(W(k) < W(k-1) && W(k) <= W(k+1))
        k = k + 1;
    end
    halfwidth = ceil((k - 1) / M * N_pad);
    psl_dB = 20*log10(max(W(k:floor(M/2))));
end

function v = get_opt(overrides, name, default)
% GET_OPT overrides.(name) if present, otherwise the default.
    if isfield(overrides, name)
        v = overrides.(name);
    else
        v = default;
    end
end
