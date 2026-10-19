function scen = sensing_scenario(cfg, num_frames, P_tx_dBm, quiet)
% SENSING_SCENARIO The three targets at their true positions.
%
%   scen = sensing_scenario(cfg, num_frames, P_tx_dBm) runs num_frames frames
%   (default cfg.num_monte_carlo) at P_tx_dBm (default cfg.P_tx_dBm) through
%   radar_frame (echoes, noise, and clutter / self-interference / hardware
%   impairments if cfg switches them on) and phase4_radar_processor.
%   Returned per target (1 x num_targets):
%     snr_re_dB, Pd, rmse_range, rmse_vel, rmse_u, rmse_pos, bias_range,
%     bias_vel, crb_range, crb_vel, crb_u, crb_pos, snr_int_dB
%   and false_per_frame, plus est_xy [2 x num_targets x num_frames], the
%   estimated ground positions, and err_r / err_v / err_pos [num_frames x
%   num_targets], the per-frame range, velocity and position errors (NaN
%   when missed).
%   Ground positions come from range and angle with the altitude known
%   (ground_position); they need an array (cfg.num_rx > 1).
    if nargin < 2 || isempty(num_frames)
        num_frames = cfg.num_monte_carlo;
    end
    if nargin < 3 || isempty(P_tx_dBm)
        P_tx_dBm = cfg.P_tx_dBm;
    end
    if nargin < 4
        quiet = false;
    end
    num_tgt = cfg.num_targets;
    truth_r = [cfg.targets.target_range];
    truth_v = [cfg.targets.v_radial];
    truth_u = [cfg.targets.u];
    pos = [cfg.targets.pos];
    truth_xy = pos(1:2, :);
    snr_re = target_echo_snr(cfg, P_tx_dBm);      % includes a buried target's rubble loss
    amp = sqrt(snr_re);

    err_r = nan(num_frames, num_tgt);
    err_v = nan(num_frames, num_tgt);
    err_u = nan(num_frames, num_tgt);
    err_pos = nan(num_frames, num_tgt);
    est_xy = nan(2, num_tgt, num_frames);
    false_count = 0;
    if ~quiet
        fprintf('Phase V (sensing scenario): %d frames at %.1f dBm...\n', num_frames, P_tx_dBm);
    end
    t_start = tic;
    for f = 1:num_frames
        [rx, tx_time, si_ref] = radar_frame(cfg, cfg.targets, amp, P_tx_dBm);
        [~, ~, ~, ~, det_r, det_v, ~, det_u] = phase4_radar_processor(rx, tx_time, cfg, si_ref);
        [err_r(f, :), err_v(f, :), n_false, match] = associate_detections(det_r, det_v, truth_r, truth_v, cfg);
        false_count = false_count + n_false;
        if cfg.num_rx > 1
            for t = find(~isnan(match))
                j = match(t);
                err_u(f, t) = det_u(j) - truth_u(t);
                est_xy(:, t, f) = ground_position(cfg, det_r(j), det_u(j));
                err_pos(f, t) = norm(est_xy(:, t, f) - truth_xy(:, t));
            end
        end
    end

    scen.snr_re_dB = 10*log10(snr_re);
    scen.Pd = sum(~isnan(err_r), 1) / num_frames;
    scen.rmse_range = sqrt(mean(err_r.^2, 1, 'omitnan'));
    scen.rmse_vel = sqrt(mean(err_v.^2, 1, 'omitnan'));
    scen.rmse_u = sqrt(mean(err_u.^2, 1, 'omitnan'));
    scen.rmse_pos = sqrt(mean(err_pos.^2, 1, 'omitnan'));
    scen.bias_range = mean(err_r, 1, 'omitnan');
    scen.bias_vel = mean(err_v, 1, 'omitnan');
    scen.bias_u = mean(err_u, 1, 'omitnan');
    [scen.crb_range, scen.crb_vel, scen.snr_int_dB, scen.crb_u, scen.crb_pos] = ...
        sensing_crb(cfg, snr_re, cfg.targets);
    scen.false_per_frame = false_count / num_frames;
    scen.est_xy = est_xy;
    scen.err_r = err_r;          % per frame and target (NaN when missed)
    scen.err_v = err_v;
    scen.err_pos = err_pos;
    scen.frames = num_frames;
    if ~quiet
        fprintf('Phase V (sensing scenario) complete (%.1f min).\n', toc(t_start) / 60);
    end
end
