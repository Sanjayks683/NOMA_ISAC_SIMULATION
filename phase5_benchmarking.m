function res = phase5_benchmarking(cfg)
% PHASE5_BENCHMARKING Implements Phase V: Quantitative Validation and Benchmarking
%
%   res = phase5_benchmarking(cfg) returns a struct with three parts.
%
%   Communications, swept over cfg.EbNo_dB_range (column vectors):
%     ber_u1_noma, ber_u2_noma, ber_u1_oma, ber_u2_oma  - uncoded BER
%     ber_ci_u1_noma, ... (same names with _ci_)        - 95% CI half-widths
%     rate_u1_noma, rate_u2_noma, sumrate_noma          - ergodic achievable rates
%     rate_u1_oma, rate_u2_oma, sumrate_oma               on the simulated channels
%     frames_used, ber_bits                             - frames and bits per point
%     ber_ub_indep, ber_ub_frame                        - 95% upper bounds for a point
%                                                         with no errors (zero_error_bound)
%     ber_plot_floor                                    - 1/bits, where such a point is drawn
%     bler, bler_ci, coded_ber, coded_frames            - coded results [num_EbNo x 4],
%                                                         columns per res.coded_links
%     bler_codewords, bler_ub_indep, bler_ub_frame,
%     bler_plot_floor                                   - the same for the coded BLER
%     outage, outage_rate                               - exact outage probability [num_EbNo x 4]
%     analytic                                          - exact average BER (analytic_ber)
%     op                                                - comm_operating_point at cfg.P_tx_dBm
%     rate_study                                        - noma_rate_study (optimised NOMA vs OMA)
%
%   res.scen - the three-target scenario at cfg.P_tx_dBm (sensing_scenario):
%     snr_re_dB, Pd, rmse_range, rmse_vel, rmse_u, rmse_pos, bias_*, crb_range,
%     crb_vel, crb_u, crb_pos, snr_int_dB, false_per_frame, est_xy
%
%   res.sweep - one target moved along the Survivor's azimuth, for every
%     combination of range x transmit power x RCS ([nR x nP x nS] arrays):
%     range_m, ptx_dBm, rcs, Pd, rmse_range, rmse_vel, crb_range, crb_vel,
%     false_per_frame
%
%   The radar SNR follows the link budget (radar_snr), so it does not depend on
%   the comm Eb/No axis; sensing is therefore evaluated against range and
%   transmit power instead. comm_operating_point marks where the same
%   transmit power puts the comm users on the Eb/No axis.

    res = comm_sweep(cfg);
    res.analytic = analytic_ber(cfg, res.EbNo);
    res.op = comm_operating_point(cfg, cfg.P_tx_dBm);
    res.rate_study = noma_rate_study(cfg);
    res.scen = sensing_scenario(cfg);
    res.sweep = sensing_range_sweep(cfg);
end

function sweep = sensing_range_sweep(cfg)
% SENSING_RANGE_SWEEP P_d and RMSE against range, transmit power and RCS.
%   One target is placed on the ground along the Survivor's azimuth at each
%   slant range. Per range and frame, one waveform and one unit-amplitude
%   echo are generated and reused for every (power, RCS) pair, each with its
%   own noise draw, so the curves differ only through the link budget.
%   Two antenna assumptions, on the same echo and noise draws (paired):
%     steered - the transmit sector and receive elements re-aimed at the
%               target (their peak gain at every range): the power limit,
%               the original sweep (fields Pd, rmse_range, ...)
%     fixed   - the configured fixed sector, which only covers about
%               96-176 m slant range from 50 m: its transmit and receive
%               element patterns (sector_gain) at the target's direction
%               (fields *_fixed, and sector_loss_dB per range)
%   The array enters through its beamforming gain towards the target
%   (beam_gain: the best detection beam, with its taper and straddle loss);
%   for one target in noise, one channel carrying the beamformed SNR is
%   statistically the same as the full array, at an eighth of the cost. The
%   CRB is the full array's (every element combined optimally).
    ranges = cfg.sense_sweep_range_m(:);
    ptx = cfg.sense_sweep_ptx_dBm(:).';
    rcs = cfg.sense_sweep_rcs(:).';
    num_frames = cfg.sense_sweep_frames;
    nR = numel(ranges); nP = numel(ptx); nS = numel(rcs);

    cfg1 = cfg;             % one channel standing in for the steered beam
    cfg1.num_rx = 1;
    cfg1.beam_u = 0;
    cfg1.beam_weights = 1;
    cfg1.beam_guard = 0;
    cfg1.array_reject_dB = Inf;

    az_dir = cfg.targets(1).pos(1:2) - cfg.uav_pos(1:2);
    az_dir = az_dir / norm(az_dir);
    height = cfg.uav_pos(3) - cfg.targets(1).pos(3);

    err_r = nan(nR, nP, nS, num_frames, 2);     % last index: steered, fixed sector
    err_v = nan(nR, nP, nS, num_frames, 2);
    false_count = zeros(nR, nP, nS, 2);
    v_true = zeros(nR, 1);
    u_true = zeros(nR, 1);
    g_sec = zeros(nR, 1);                       % fixed sector: two-way pattern gain (<= 1)

    fprintf('Phase V (sensing range sweep): %d ranges x %d powers x %d RCS x %d frames...\n', ...
        nR, nP, nS, num_frames);
    t_start = tic;
    for ir = 1:nR
        R = ranges(ir);
        pos = [cfg.uav_pos(1:2) + sqrt(R^2 - height^2) * az_dir; cfg.targets(1).pos(3)];
        tgt.target_range = R;
        tgt.v_radial = dot(cfg.uav_velocity, (pos - cfg.uav_pos) / R);
        tgt.u = dot((pos - cfg.uav_pos) / R, cfg.array_axis);
        v_true(ir) = tgt.v_radial;
        u_true(ir) = tgt.u;
        amp = sqrt(radar_snr(cfg, R, rcs, ptx.') * beam_gain(cfg, tgt.u));   % [nP x nS], steered
        az = atan2d(pos(2) - cfg.uav_pos(2), pos(1) - cfg.uav_pos(1));
        dep = asind((cfg.uav_pos(3) - pos(3)) / R);
        g_sec(ir) = sector_gain(cfg, az, dep, 'tx') * sector_gain(cfg, az, dep, 'rx');
        amps = cat(3, amp, amp * sqrt(g_sec(ir)));                         % [nP x nS x 2]

        for f = 1:num_frames
            tx_time = phase1_waveform(cfg1);
            echo_unit = radar_echo(tx_time, cfg1, tgt, 1);
            for ip = 1:nP
                for is = 1:nS
                    noise = radar_noise(cfg1);          % the same draw for both assumptions
                    for iv = 1:2
                        rx = amps(ip, is, iv) * echo_unit + noise;
                        [~, ~, ~, ~, det_r, det_v] = phase4_radar_processor(rx, tx_time, cfg1);
                        [err_r(ir, ip, is, f, iv), err_v(ir, ip, is, f, iv), n_false] = ...
                            associate_detections(det_r, det_v, R, tgt.v_radial, cfg1);
                        false_count(ir, ip, is, iv) = false_count(ir, ip, is, iv) + n_false;
                    end
                end
            end
        end
        if ir == 1
            fprintf('  (first range: %.1f s -> estimated %.1f min for the sweep)\n', ...
                toc(t_start), toc(t_start) * nR / 60);
        end
    end

    sweep.range_m = ranges;
    sweep.ptx_dBm = ptx;
    sweep.rcs = rcs;
    sweep.v_radial = v_true;
    sweep.u = u_true;
    Pd = sum(~isnan(err_r), 4) / num_frames;
    rmse_r = sqrt(mean(err_r.^2, 4, 'omitnan'));
    rmse_v = sqrt(mean(err_v.^2, 4, 'omitnan'));
    sweep.Pd = Pd(:, :, :, 1, 1);               % steered (the power limit)
    sweep.rmse_range = rmse_r(:, :, :, 1, 1);
    sweep.rmse_vel = rmse_v(:, :, :, 1, 1);
    sweep.Pd_fixed = Pd(:, :, :, 1, 2);         % the configured fixed sector
    sweep.rmse_range_fixed = rmse_r(:, :, :, 1, 2);
    sweep.rmse_vel_fixed = rmse_v(:, :, :, 1, 2);
    sweep.sector_loss_dB = -10 * log10(g_sec);
    snr_re = radar_snr(cfg, ranges, reshape(rcs, 1, 1, []), ptx);   % [nR x nP x nS], per element
    [sweep.crb_range, sweep.crb_vel] = sensing_crb(cfg, snr_re);
    [sweep.crb_range_fixed, sweep.crb_vel_fixed] = sensing_crb(cfg, snr_re .* g_sec);
    sweep.false_per_frame = false_count(:, :, :, 1) / num_frames;
    sweep.false_per_frame_fixed = false_count(:, :, :, 2) / num_frames;
    fprintf('Phase V (sensing range sweep) complete (%.1f min).\n', toc(t_start) / 60);
end
