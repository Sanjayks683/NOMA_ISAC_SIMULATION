% CLUTTER_STUDY Stationary ground targets against ground clutter.
%
% The targets lie on the surface here (survivor_buried = false): the study
% is about clutter, so the Survivor's echo carries no rubble loss.
%
% The three targets do not move: their Doppler comes only from the UAV's
% motion, so each one shares its range, Doppler and direction with the
% ground around it. Doppler cannot separate them from clutter; only a
% smaller resolution cell raises the signal-to-clutter ratio (SCR): finer
% range (bandwidth), a narrower beam (array size), or a finer Doppler cell
% (a longer coherent frame). This script measures:
%   A. the SCR in each target's own range-Doppler-beam cell, clutter at
%      gamma = -15 dB, for 1, 8 and 16 receive elements and for a 4x longer
%      frame (1024 symbols) with 8 elements (SCR scales as 1/gamma);
%   B. P_d, RMSE / CRB and false targets per frame against gamma for four
%      receivers: 1 element with the 2D CA-CFAR, 8 elements with the 2D
%      CA-CFAR, 8 and 16 elements with a range-only CA-CFAR. In clutter a
%      detection inside the association gates (3 m, 3 m/s) is often a
%      clutter peak next to the target, so P_d is also reported "on target":
%      counting only detections within 0.5 m and 1 m/s of it, about a third
%      of a resolution cell. The target's own peak, even at an SCR of 10 dB,
%      lies well inside that; a clutter peak rarely does;
%   C. one range-Doppler map with clutter, for the figure.
% Results: results/clutter_study.mat, results/clutter_study_log.txt (via
% -logfile), figure x6GNOMA_ISAC_ClutterStudy.png. About 20 minutes.

rehash toolboxreset;
run_meta = reproducibility_seed('clutter');
maxNumCompThreads(2);
out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
gam_ref = -15;
t_all = tic;

%% A. SCR per target cell
scr_cases = {struct('num_rx', 1), struct('num_rx', 8), struct('num_rx', 16), ...
             struct('num_rx', 8, 'num_symbols', 1024)};
scr_names = {'1 element', '8 elements', '16 elements', '8 el., 1024 symbols'};
scr_frames = [10, 10, 10, 4];
SCR_dB = nan(numel(scr_cases), 3);
CNR_dB = nan(numel(scr_cases), 3);
for ic = 1:numel(scr_cases)
    o = scr_cases{ic};
    o.clutter_on = true;
    o.clutter_gamma_dB = gam_ref;
    o.survivor_buried = false;                % surface targets (see the header)
    cfg = parameters_config(o);
    reproducibility_seed('clutter');          % every case from the same seed; receivers with more elements or symbols draw more numbers, so cases are not paired
    cfg.cfar_alpha = 10^(12.8 / 10);          % detection not used here
    amp = sqrt(target_echo_snr(cfg, cfg.P_tx_dBm));
    tx = phase1_waveform(cfg);
    [~, ~, r_ax, v_ax, ~, ~, info] = phase4_radar_processor(radar_echo(tx, cfg, cfg.targets, amp), tx, cfg);
    Pt = info.power;
    cell_idx = zeros(3, 3);
    for t = 1:3
        % the target's own peak cell (range, Doppler, beam)
        [~, ir] = min(abs(r_ax - cfg.targets(t).target_range));
        [~, id] = min(abs(v_ax - cfg.targets(t).v_radial));
        rr = max(ir-3, 1):min(ir+3, numel(r_ax));
        dd = max(id-3, 1):min(id+3, numel(v_ax));
        box = Pt(rr, dd, :);
        [pk, k] = max(box(:));
        [a, b, c] = ind2sub(size(box), k);
        cell_idx(t, :) = [rr(a), dd(b), c];
        SCR_dB(ic, t) = pk;   % target power for now
    end
    % Clutter power in the target cell: averaged over frames and over the
    % +-2 range bins and +-1 Doppler bin around it (same beam), where the
    % clutter statistics are the same, since one cell of one frame is an
    % exponential variable.
    Pc = zeros(3, 1);
    for f = 1:scr_frames(ic)
        tx = phase1_waveform(cfg);
        [~, ~, ~, ~, ~, ~, info] = phase4_radar_processor(radar_clutter(tx, cfg, cfg.P_tx_dBm), tx, cfg);
        for t = 1:3
            nb = info.power(cell_idx(t, 1) + (-2:2), cell_idx(t, 2) + (-1:1), cell_idx(t, 3));
            Pc(t) = Pc(t) + mean(nb(:)) / scr_frames(ic);
        end
    end
    [~, ~, ~, ~, ~, ~, info] = phase4_radar_processor(radar_noise(cfg), tx, cfg);
    Pn = mean(info.power(:));
    SCR_dB(ic, :) = 10*log10(SCR_dB(ic, :) ./ Pc.');
    CNR_dB(ic, :) = 10*log10(Pc.' / Pn);
    fprintf('SCR at gamma %d dB, %-20s: Survivor %5.1f, Vehicle %5.1f, Debris %5.1f dB | CNR %s dB (%.0f s)\n', ...
        gam_ref, scr_names{ic}, SCR_dB(ic, :), mat2str(round(CNR_dB(ic, :), 1)), toc(t_all));
end

%% B. Detection against gamma
gammas = [-30, -25, -20, -15, -10];
det_cases = {struct('num_rx', 1), struct('num_rx', 8), ...
             struct('num_rx', 8, 'cfar_mode', 'range'), struct('num_rx', 16, 'cfar_mode', 'range')};
det_names = {'1 el., 2D CFAR', '8 el., 2D CFAR', '8 el., range CFAR', '16 el., range CFAR'};
num_frames = 40;
Pd = nan(numel(det_cases), numel(gammas), 3);
Pd_acc = nan(numel(det_cases), numel(gammas), 3);
med_pos = nan(numel(det_cases), numel(gammas), 3);     % median position error, on-target detections
errs = cell(numel(det_cases), numel(gammas));          % per-frame errors [range, velocity, position]
ratio_range = nan(numel(det_cases), numel(gammas), 3);
rmse_pos = nan(numel(det_cases), numel(gammas), 3);
false_pf = nan(numel(det_cases), numel(gammas));
for ic = 1:numel(det_cases)
    o0 = det_cases{ic};
    o0.survivor_buried = false;
    cfg0 = parameters_config(o0);
    reproducibility_seed('clutter');
    cfg0 = cfar_calibrate(cfg0);
    for ig = 1:numel(gammas)
        o = det_cases{ic};
        o.clutter_on = true;
        o.clutter_gamma_dB = gammas(ig);
        o.survivor_buried = false;
        cfg = parameters_config(o);
        reproducibility_seed('clutter');      % every clutter level on the same draws
        cfg.cfar_alpha = cfg0.cfar_alpha;
        sc = sensing_scenario(cfg, num_frames, [], true);
        Pd(ic, ig, :) = sc.Pd;
        on_tgt = abs(sc.err_r) < 0.5 & abs(sc.err_v) < 1;
        Pd_acc(ic, ig, :) = mean(on_tgt, 1);
        ep = sc.err_pos;
        ep(~on_tgt) = NaN;
        med_pos(ic, ig, :) = median(ep, 1, 'omitnan');
        errs{ic, ig} = cat(3, sc.err_r, sc.err_v, sc.err_pos);
        ratio_range(ic, ig, :) = sc.rmse_range ./ sc.crb_range;
        rmse_pos(ic, ig, :) = sc.rmse_pos;
        false_pf(ic, ig) = sc.false_per_frame;
        fprintf(['%-20s gamma %4d dB: Pd %s (on target %s) | range RMSE/CRB %s | position RMSE %s cm, ' ...
                 'median on target %s cm | false %.2f /frame (%.0f s)\n'], ...
            det_names{ic}, gammas(ig), mat2str(sc.Pd, 3), mat2str(squeeze(Pd_acc(ic, ig, :)).', 3), ...
            mat2str(round(sc.rmse_range ./ sc.crb_range, 2)), ...
            mat2str(round(100 * sc.rmse_pos, 1)), mat2str(round(100 * squeeze(med_pos(ic, ig, :)).', 1)), ...
            sc.false_per_frame, toc(t_all));
    end
end

%% C. One map with clutter (8 elements, gamma = -15 dB)
cfg = parameters_config(struct('clutter_on', true, 'clutter_gamma_dB', gam_ref, 'survivor_buried', false));
reproducibility_seed('clutter');
cfg = cfar_calibrate(cfg);
amp = sqrt(target_echo_snr(cfg, cfg.P_tx_dBm));
[rx, tx] = radar_frame(cfg, cfg.targets, amp, cfg.P_tx_dBm);
[map.rd, ~, map.r_axis, map.v_axis, map.det_r, map.det_v] = phase4_radar_processor(rx, tx, cfg);

save(fullfile(out_dir, 'clutter_study.mat'), 'SCR_dB', 'CNR_dB', 'scr_names', 'gam_ref', 'gammas', ...
    'det_names', 'Pd', 'Pd_acc', 'med_pos', 'errs', 'ratio_range', 'rmse_pos', 'false_pf', 'map', 'num_frames', 'run_meta');

%% Figure
plot_studies('clutter');
fprintf('Clutter study complete (%.1f min).\n', toc(t_all) / 60);
