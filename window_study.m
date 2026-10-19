% WINDOW_STUDY Trade-off between range/Doppler tapers for the sensing chain.
%
% For each candidate window this script recalibrates the CFAR, then measures
% at cfg.P_tx_dBm:
%   - P_d and RMSE / CRB for the three scenario targets (200 frames)
%   - false targets per frame, and missed + false targets with 40 dB of extra
%     echo power (40 frames), which exposes sidelobe artefacts
%   - the farthest range with P_d >= 0.9 for a 0.3 m^2 target at 7 and 17 dBm
%     and a 1 m^2 target at 7 dBm (50 frames per range)
% A lighter taper loses less integration gain and brings an isolated target's
% RMSE closer to the CRB, but its higher sidelobes bias or mask a weaker
% target on a stronger one's range row or Doppler column. Here the Survivor
% shares a Doppler row with the Vehicle, 10.7 dB stronger and 23 m away.
%
% With the receive array the Survivor and the Vehicle fall in different
% beams, 30 dB of array sidelobe apart, which may favour a lighter taper;
% the scenario part therefore runs through the full array, and the
% detection-range part through one channel carrying the beamformed SNR (as
% the range sweep in phase5).
%
% Results go to results/window_study.mat and the console. Takes ~15 minutes.

rehash toolboxreset;
run_meta = reproducibility_seed('window');
maxNumCompThreads(2);
cfg0 = parameters_config();
cases = {'chebwin', 60; 'taylorwin', 40; 'taylorwin', 35; 'taylorwin', 30; 'hann', 0};
num_frames = 200; ghost_frames = 40; det_frames = 50;
truth_r = [cfg0.targets.target_range];
truth_v = [cfg0.targets.v_radial];
det_cases = [7 0.3; 17 0.3; 7 1];               % [P_tx dBm, RCS m^2]
det_ranges = 60:20:560;

az_dir = cfg0.targets(1).pos(1:2) - cfg0.uav_pos(1:2);
az_dir = az_dir / norm(az_dir);
height = cfg0.uav_pos(3) - cfg0.targets(1).pos(3);

study = struct('window', {}, 'sll_dB', {}, 'psl_dB', {}, 'guard', {}, ...
    'reject_dB', {}, 'Pd', {}, 'ratio_range', {}, 'ratio_vel', {}, ...
    'false_per_frame', {}, 'errors_plus40', {}, 'det_range_m', {});

for ic = 1:size(cases, 1)
    t0 = tic;
    % parameters_config derives the guard band, rejection threshold and range
    % crop from the window, so pass the window in rather than patching cfg.
    cfg = parameters_config(struct('window_type', cases{ic, 1}, 'window_sll_dB', cases{ic, 2}));
    reproducibility_seed('window');           % every window on the same draws (paired)
    cfg = cfar_calibrate(cfg);

    amp = sqrt(target_echo_snr(cfg, cfg.P_tx_dBm));      % the scenario: the Survivor buried
    err_r = nan(num_frames, 3); err_v = nan(num_frames, 3); n_false = 0;
    for f = 1:num_frames
        tx = phase1_waveform(cfg);
        [~, ~, ~, ~, dr, dv] = phase4_radar_processor(radar_echo(tx, cfg, cfg.targets, amp) + radar_noise(cfg), tx, cfg);
        [err_r(f, :), err_v(f, :), nf] = associate_detections(dr, dv, truth_r, truth_v, cfg);
        n_false = n_false + nf;
    end
    [crb_r, crb_v] = sensing_crb(cfg, amp.^2);

    n_err40 = 0;
    for f = 1:ghost_frames
        tx = phase1_waveform(cfg);
        [~, ~, ~, ~, dr, dv] = phase4_radar_processor(radar_echo(tx, cfg, cfg.targets, 100 * amp) + radar_noise(cfg), tx, cfg);
        [e, ~, nf] = associate_detections(dr, dv, truth_r, truth_v, cfg);
        n_err40 = n_err40 + nf + sum(isnan(e));
    end

    cfg1 = cfg;             % one channel standing in for the steered beam
    cfg1.num_rx = 1; cfg1.beam_u = 0; cfg1.beam_weights = 1; cfg1.beam_guard = 0; cfg1.array_reject_dB = Inf;

    det_range = nan(1, size(det_cases, 1));
    for id = 1:size(det_cases, 1)
        pd = zeros(size(det_ranges));
        for ir = 1:numel(det_ranges)
            R = det_ranges(ir);
            pos = [cfg.uav_pos(1:2) + sqrt(R^2 - height^2) * az_dir; cfg.targets(1).pos(3)];
            tgt.target_range = R;
            tgt.v_radial = dot(cfg.uav_velocity, (pos - cfg.uav_pos) / R);
            tgt.u = dot((pos - cfg.uav_pos) / R, cfg.array_axis);
            a = sqrt(radar_snr(cfg, R, det_cases(id, 2), det_cases(id, 1)) * beam_gain(cfg, tgt.u));
            hits = 0;
            for f = 1:det_frames
                tx = phase1_waveform(cfg1);
                [~, ~, ~, ~, dr, dv] = phase4_radar_processor(a * radar_echo(tx, cfg1, tgt, 1) + radar_noise(cfg1), tx, cfg1);
                e = associate_detections(dr, dv, R, tgt.v_radial, cfg1);
                hits = hits + ~isnan(e);
            end
            pd(ir) = hits / det_frames;
        end
        ok = det_ranges(pd >= 0.9);
        if ~isempty(ok), det_range(id) = max(ok); end
    end

    s.window = cases{ic, 1}; s.sll_dB = cases{ic, 2}; s.psl_dB = cfg.window_psl_dB;
    s.guard = cfg.cfar_guard; s.reject_dB = cfg.sidelobe_reject_dB;
    s.Pd = sum(~isnan(err_r), 1) / num_frames;
    s.ratio_range = sqrt(mean(err_r.^2, 1, 'omitnan')) ./ crb_r;
    s.ratio_vel = sqrt(mean(err_v.^2, 1, 'omitnan')) ./ crb_v;
    s.false_per_frame = n_false / num_frames;
    s.errors_plus40 = n_err40 / ghost_frames;
    s.det_range_m = det_range;
    study(end+1) = s; %#ok<SAGROW>
    fprintf(['%-9s %3d dB | PSL %6.1f dB | RMSE/CRB range %s vel %s | Pd %s | false %.3f | ' ...
             'errors@+40dB %.2f | P_d>=0.9 to %s m (%.1f s)\n'], s.window, s.sll_dB, s.psl_dB, ...
        mat2str(s.ratio_range, 3), mat2str(s.ratio_vel, 3), mat2str(s.Pd, 3), ...
        s.false_per_frame, s.errors_plus40, mat2str(s.det_range_m), toc(t0));
end

out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
save(fullfile(out_dir, 'window_study.mat'), 'study', 'run_meta');
