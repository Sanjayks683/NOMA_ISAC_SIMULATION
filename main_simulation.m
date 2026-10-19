% MAIN_SIMULATION Master orchestrator for 6G NOMA-ISAC Simulation
%
% This script coordinates the complete pipeline:
%   Phase I:  NOMA Superposition & OFDM Waveform Generation
%   Phase II: Air-to-Ground Rician Channel (comm) & Radar Echo (link budget)
%   Phase III: Imperfect SIC Decoding & BER Computation
%   Phase IV: Radar Data Cube (Range-Doppler, range gates, digital beams),
%             2D CA-CFAR Detection, angle estimation and ground localisation
%   Phase V:  Benchmarking: NOMA vs OMA over Eb/No (simulated and exact
%             analytic BER, coded BLER, outage, NOMA/RSMA vs optimised OMA);
%             sensing vs range, power and RCS against the Cramer-Rao bound
%   Dashboard: Publication-grade visualization of all results
%
% Clutter, hardware impairments and the code/waveform comparison have their
% own scripts: clutter_study, impairment_study, link_study, window_study.
% Requires: base MATLAB R2020a+ (no toolboxes).
% Usage: Run this script in MATLAB from the noma_isac_simulation directory.

clear; clc; close all;
run_meta = reproducibility_seed('main');
fprintf('============================================================\n');
fprintf('  6G NOMA-ISAC UAV-Assisted Search & Rescue Simulation\n');
fprintf('  Publication-Grade MATLAB Implementation\n');
fprintf('============================================================\n\n');

%% Step 1: Load System Configuration and Calibrate the CFAR Threshold
fprintf('[Step 1/6] Loading system configuration...\n');
cfg = parameters_config();
cfg = cfar_calibrate(cfg);
fprintf('\n');

%% Step 2: Run Full Benchmarking Suite
fprintf('[Step 2/6] Running Phase V benchmarking...\n');
res = phase5_benchmarking(cfg);
fprintf('\n');

%% Step 3: One illustrative sensing frame at the configured transmit power
fprintf('[Step 3/6] Generating an illustrative frame at %.1f dBm...\n', cfg.P_tx_dBm);
amp = sqrt(target_echo_snr(cfg, cfg.P_tx_dBm));
[rx_radar_vis, tx_time, si_ref, vis.tx_grid] = radar_frame(cfg, cfg.targets, amp, cfg.P_tx_dBm);
[vis.rd_map, vis.cfar_det, vis.r_axis, vis.v_axis, vis.det_ranges, vis.det_vels, ~, vis.det_u] = ...
    phase4_radar_processor(rx_radar_vis, tx_time, cfg, si_ref);

for t = 1:cfg.num_targets
    fprintf('  Ground Truth %-9s -> Range: %7.2f m, Radial Velocity: %6.2f m/s, u %6.3f, ground (%.1f, %.1f) m\n', ...
        cfg.target_labels{t}, cfg.targets(t).target_range, cfg.targets(t).v_radial, cfg.targets(t).u, ...
        cfg.targets(t).pos(1), cfg.targets(t).pos(2));
end
if ~isempty(vis.det_ranges)
    for i = 1:length(vis.det_ranges)
        % Label each detection with the target whose range AND velocity gates it falls in
        dist = max(abs([cfg.targets.target_range] - vis.det_ranges(i)) / cfg.detection_gate_m, ...
                   abs([cfg.targets.v_radial] - vis.det_vels(i)) / cfg.detection_gate_mps);
        [d_min, t_near] = min(dist);
        if d_min < 1
            tag = cfg.target_labels{t_near};
        else
            tag = 'unmatched';
        end
        xy = ground_position(cfg, vis.det_ranges(i), vis.det_u(i));
        fprintf('  CFAR Detection %d      -> Range: %7.2f m, Velocity: %6.2f m/s, u %6.3f, ground (%.1f, %.1f) m  [%s]\n', ...
            i, vis.det_ranges(i), vis.det_vels(i), vis.det_u(i), xy(1), xy(2), tag);
    end
else
    fprintf('  CFAR: No targets detected in this frame.\n');
end

% Constellation/EVM at the Eb/No the same transmit power gives the strong
% user, through the same LS-estimating receiver as Phase III.
EbNo_vis = res.op.EbNo_dB;
rx_u1_vis = phase2_a2g_channel(vis.tx_grid, cfg, EbNo_vis);
[~, ~, vis.rx_grid_noisy] = ofdm_demod_ls(rx_u1_vis, cfg);
vis.EbNo_vis = EbNo_vis;
fprintf('\n');

%% Step 4: Generate Dashboard Visualizations
fprintf('[Step 4/6] Generating publication-grade dashboard...\n');
dashboard_visualizer(cfg, res, vis);
fprintf('\n');

%% Step 5: Print Summary Report
fprintf('[Step 5/6] Summary Report\n');
op = res.op;
fprintf('============================================================\n');
fprintf('  LINK BUDGET (P_tx %.1f dBm, Tx sector %.1f dBi, radar Rx %d x %.1f dBi)\n', ...
    cfg.P_tx_dBm, cfg.G_tx_dBi, cfg.num_rx, cfg.G_rx_dBi);
fprintf('------------------------------------------------------------\n');
fprintf('  Rescue Team: path loss %.1f dB, received %.1f dBm, SNR %.1f dB -> Eb/No axis %.1f dB\n', ...
    op.fspl_dB, op.P_rx_u1_dBm, op.snr_u1_dB, op.EbNo_dB);
fprintf('  Survivor:    SNR %.1f dB (%.0f dB rubble/distance penalty)\n', ...
    op.snr_u2_dB, cfg.weak_user_penalty_dB);
for t = 1:cfg.num_targets
    fprintf('  Radar echo %-9s (%.1f m^2 at %.1f m): %.1f dB per RE, %.1f dB integrated\n', ...
        cfg.target_labels{t}, cfg.targets(t).rcs, cfg.targets(t).target_range, ...
        res.scen.snr_re_dB(t), res.scen.snr_int_dB(t));
end
fprintf('------------------------------------------------------------\n');
fprintf('  TELECOMMUNICATIONS at the operating point (%.1f dB, interpolated)\n', op.EbNo_dB);
fprintf('------------------------------------------------------------\n');
% BER is interpolated on a log scale between the two swept points around the
% operating point. If either has no errors there is nothing to interpolate:
% op_txt reports that point as "0 in N" with its two 95% upper bounds
% (independent bits / frames, zero_error_bound), never as 1/N.
ber_txt = @(y) op_txt(res.EbNo, y, res.ber_bits, res.ber_ub_indep, res.ber_ub_frame, op.EbNo_dB, 'bits');
if op.EbNo_dB > max(res.EbNo) || op.EbNo_dB < min(res.EbNo)
    fprintf('  (operating point outside the swept Eb/No range; values extrapolated)\n');
end
an = analytic_ber(cfg, op.EbNo_dB);
fprintf('  BER strong user: NOMA %s | OMA %s   (exact analytic NOMA %.1e | OMA %.1e)\n', ...
    ber_txt(res.ber_u1_noma), ber_txt(res.ber_u1_oma), an.noma_u1, an.oma_u1);
fprintf('  BER weak user:   NOMA %s | OMA %s   (exact analytic NOMA %.1e | OMA %.1e)\n', ...
    ber_txt(res.ber_u2_noma), ber_txt(res.ber_u2_oma), an.noma_u2, an.oma_u2);
dev = abs(log10([res.ber_u1_noma, res.ber_u2_noma, res.ber_u1_oma, res.ber_u2_oma] ./ ...
    [res.analytic.noma_u1, res.analytic.noma_u2, res.analytic.oma_u1, res.analytic.oma_u2]));
dev(~isfinite(dev)) = NaN;
fprintf('  Simulated vs exact analytic BER, all links and points: median deviation %.1f%%, max %.1f%%\n', ...
    100 * (10^median(dev(:), 'omitnan') - 1), 100 * (10^max(dev(:)) - 1));
% Coded block error rate (interpolated like the BER; a zero-error point is
% reported as "0 in N codewords") next to the exact outage probability.
out_op = link_outage(cfg, op.EbNo_dB);
bler_txt = @(c) op_txt(res.EbNo, res.bler(:, c), res.bler_codewords, res.bler_ub_indep, res.bler_ub_frame, ...
    op.EbNo_dB, 'codewords');
fprintf('  Coded BLER strong user: NOMA %s | OMA %s   (outage NOMA %.1e | OMA %.1e)\n', ...
    bler_txt(1), bler_txt(3), out_op.noma_u1, out_op.oma_u1);
fprintf('  Coded BLER weak user:   NOMA %s | OMA %s   (outage NOMA %.1e | OMA %.1e)\n', ...
    bler_txt(2), bler_txt(4), out_op.noma_u2, out_op.oma_u2);
fprintf('  Ergodic sum-rate: NOMA %.2f | OMA %.2f bit/s/Hz\n', ...
    interp1(res.EbNo, res.sumrate_noma, op.EbNo_dB, 'linear', 'extrap'), ...
    interp1(res.EbNo, res.sumrate_oma, op.EbNo_dB, 'linear', 'extrap'));
gain = res.sumrate_noma ./ res.sumrate_oma - 1;
win = res.EbNo(gain > 0);
if isempty(win)
    fprintf('  NOMA does not exceed OMA anywhere in %g-%g dB.\n', min(res.EbNo), max(res.EbNo));
else
    [g_max, i_max] = max(gain);
    fprintf('  NOMA exceeds OMA over Eb/No = %g to %g dB (peak +%.1f%% at %g dB).\n', ...
        min(win), max(win), 100 * g_max, res.EbNo(i_max));
end
fprintf('------------------------------------------------------------\n');
fprintf('  NOMA vs OMA, BOTH OPTIMISED: Rescue Team rate gain at a guaranteed Survivor rate\n');
fprintf('------------------------------------------------------------\n');
st = res.rate_study;
power_labels = arrayfun(@(p) sprintf('%.0f dBm', p), st.ptx_dBm, 'UniformOutput', false);
for it = 1:numel(st.R2_targets)
    fprintf('  R2 = %g bit/s/Hz   ', st.R2_targets(it));
    fprintf('%14s', power_labels{:});
    fprintf('\n');
    for ix = 1:numel(st.xi)
        fprintf('    xi = %-8g      ', st.xi(ix));
        for ip = 1:numel(st.ptx_dBm)
            g = st.gain(ix, ip, it);
            if isnan(g)
                fprintf('%14s', 'infeasible');
            else
                fprintf('%13.1f%%', 100 * g);
            end
        end
        fprintf('\n');
    end
end
[~, it1] = min(abs(st.R2_targets - 1));
fprintf('  RSMA (one-layer rate splitting) at R2 = %g bit/s/Hz, gain over optimised OMA:\n', st.R2_targets(it1));
for ix = 1:numel(st.xi)
    fprintf('    xi = %-8g      ', st.xi(ix));
    fprintf('%13.1f%%', 100 * st.gain_rsma(ix, :, it1));
    fprintf('   (NOMA %s)\n', strjoin(arrayfun(@(g) sprintf('%.1f%%', 100 * g), st.gain(ix, :, it1), 'UniformOutput', false), ' / '));
end
fprintf('------------------------------------------------------------\n');
fprintf('  SENSING at %.1f dBm (%d frames, %d receive elements, %d range gates to %.0f m)\n', ...
    cfg.P_tx_dBm, cfg.num_monte_carlo, cfg.num_rx, cfg.num_range_gates, cfg.sense_range_limit);
fprintf('------------------------------------------------------------\n');
fprintf('  CFAR alpha %.2f dB (calibrated); false targets %.3f / frame\n', ...
    10*log10(cfg.cfar_alpha), res.scen.false_per_frame);
s = res.scen;
for t = 1:cfg.num_targets
    if s.Pd(t) >= cfg.rmse_min_pd
        fprintf('  %-9s P_d %.3f | range %.2f cm (CRB %.2f) | velocity %.3f m/s (CRB %.3f)\n', ...
            cfg.target_labels{t}, s.Pd(t), 100 * s.rmse_range(t), 100 * s.crb_range(t), ...
            s.rmse_vel(t), s.crb_vel(t));
        if cfg.num_rx > 1
            fprintf('  %-9s         angle u %.2e (CRB %.2e) | ground position %.1f cm (CRB %.1f)\n', '', ...
                s.rmse_u(t), s.crb_u(t), 100 * s.rmse_pos(t), 100 * s.crb_pos(t));
        end
    else
        fprintf('  %-9s P_d %.3f (below %.1f, RMSE not reported)\n', ...
            cfg.target_labels{t}, s.Pd(t), cfg.rmse_min_pd);
    end
end
fprintf('  Farthest range with P_d >= 0.9 (sweep %g-%g m):\n', ...
    min(res.sweep.range_m), max(res.sweep.range_m));
for is = 1:numel(res.sweep.rcs)
    row_txt = sprintf('    RCS %.1f m^2:', res.sweep.rcs(is));
    for ip = 1:numel(res.sweep.ptx_dBm)
        ok = res.sweep.range_m(res.sweep.Pd(:, ip, is) >= 0.9);
        if isempty(ok)
            row_txt = [row_txt, sprintf('  %4.1f dBm -> none', res.sweep.ptx_dBm(ip))]; %#ok<AGROW>
        else
            row_txt = [row_txt, sprintf('  %4.1f dBm -> %g m', res.sweep.ptx_dBm(ip), max(ok))]; %#ok<AGROW>
        end
    end
    fprintf('%s\n', row_txt);
end
fprintf('============================================================\n');

%% Step 6: Save results and figures
% results/results.mat holds cfg, res and vis; every dashboard figure is also
% written as a PNG, so a batch run (matlab -batch main_simulation) leaves
% everything on disk.
out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
save(fullfile(out_dir, 'results.mat'), 'cfg', 'res', 'vis', 'run_meta');
num_figs = export_figures(out_dir);
fprintf('\n[Step 6/6] Simulation complete. Results and %d figures saved to %s\n', num_figs, out_dir);

%% Helper functions
function txt = op_txt(x, y, n, ub_indep, ub_frame, x0, unit)
% OP_TXT An error rate at x0, interpolated on a log scale between the two
%   nearest swept points. If either of them has no errors, that point is
%   reported instead: "0 in N <unit> at X dB" with the 95% upper bounds for
%   independent trials and for frames (zero_error_bound).
    [~, order] = sort(abs(x(:) - x0));
    br = sort(order(1:2));
    if all(y(br) > 0)
        txt = sprintf('%.1e', 10^interp1(x(br), log10(y(br)), x0, 'linear', 'extrap'));
        return;
    end
    z = br(y(br) <= 0);
    [~, iz] = min(abs(x(z) - x0));
    k = z(iz);
    txt = sprintf('0 in %s %s at %g dB (95%% bound %.1e indep. / %.1e per frame)', ...
        group_digits(n(k)), unit, x(k), ub_indep(k), ub_frame(k));
end

function s = group_digits(n)
    s = regexprep(sprintf('%d', round(n)), '(\d)(?=(\d{3})+$)', '$1,');
end
