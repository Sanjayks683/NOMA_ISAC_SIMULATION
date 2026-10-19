function S = buried_survivor_study(cfg)
% BURIED_SURVIVOR_STUDY The Survivor buried deeper: NOMA vs OMA as the
%   survivor's link weakens, at the cited 27 dBm operating point.
%
%   S = buried_survivor_study(cfg)   saves results/buried_survivor_study.mat
%   (default cfg = parameters_config()); plot_studies('buried') redraws the
%   figure from it.
%
%   The baseline puts the Survivor's link weak_user_penalty_dB = 10 dB below
%   the Rescue Team's: 1.85 dB of extra free-space distance and about 8.15 dB
%   of rubble, which its echo crosses twice. NOMA's rate advantage grows with the gap between the users'
%   channels, so this study buries the survivor deeper: an extra one-way
%   rubble loss Delta on top of the baseline, with everything else held
%   fixed - positions, sector beam, the 27 dBm transmit power (the P_max of
%   Lyu et al.), the Rescue Team's link, the NOMA power split and SIC
%   residual. Delta = 0 IS the baseline, so every row compares with it.
%
%   Why rubble and not distance: the 15-degree sector beam from 50 m only
%   covers slant ranges of 96-176 m, so a survivor moved much farther would
%   leave the beam and the result would measure the beam model, not the
%   distance. Rubble attenuation needs no change of geometry.
%
%   For each Delta:
%   Communications (Survivor penalty = 10 + Delta dB; the Rescue Team's link
%   is untouched, so its metrics stay at their baseline values):
%     - exact uncoded BER and exact outage (analytic_ber, link_outage) and the
%       optimised NOMA / RSMA / OMA rate regions (noma_rate_study at 27 dBm),
%       on a 1 dB grid of Delta - none of these has Monte Carlo noise;
%     - simulated raw BER, coded BLER and ergodic rates AT the operating
%       point (comm_sweep at that single Eb/No, with the main run's stopping
%       rules) on a coarse grid of Delta.
%   Sensing, on the 1 dB grid: the radar wave crosses the rubble twice. At
%     Delta = 0 the Survivor's echo already carries twice the baseline's
%     rubble (its echo_loss_dB, parameters_config); the extra Delta costs it
%     2*Delta more, applied as an effective RCS of 1 m^2 x 10^(-2*Delta/10).
%     sensing_scenario: cfg.num_monte_carlo (200) frames, all three targets,
%     with the CFAR threshold calibrated exactly as main_simulation does.
%     The same frames are also run with the Survivor ALONE (no Vehicle, no
%     Debris). Phase IV discards a peak on a stronger peak's range row or
%     Doppler column that is more than sidelobe_reject_dB (28.9 dB) below it,
%     as a possible window-sidelobe artefact, in any beam. The Survivor and
%     the Vehicle are both static ground points seen from the same moving UAV,
%     so their radial velocities nearly coincide (12.25 vs 12.12 m/s): once
%     the Survivor is that far below the Vehicle (Delta > S.delta_rule) it is
%     discarded in the full scene, before noise would lose it. The
%     Survivor-alone run separates that rejection from the noise limit.
%
%   Every case restarts the comm and sensing runs from the same seeds
%   (common random numbers), so differences between rows come from Delta and
%   not from different noise draws.
%
%   Runtime: about 2 hours (the comm point at 29.6 dB runs to the
%   2,000-frame cap, because the Rescue Team's errors are too rare to meet the
%   confidence target; the sensing grid has 21 points).

    if nargin < 1
        cfg = parameters_config();
    end
    t_all = tic;
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~exist(out_dir, 'dir')
        mkdir(out_dir);
    end

    sv = cfg.user2_target_idx;                  % the Survivor: weak comm user and radar target
    base_penalty = cfg.weak_user_penalty_dB;
    base_rcs = cfg.targets(sv).rcs;
    op = comm_operating_point(cfg, cfg.P_tx_dBm);

    % Same CFAR calibration as main_simulation (noise only, so independent of Delta)
    cfg = cfar_calibrate(cfg);

    S.delta_fine = 0:1:20;
    S.delta = [0 5 10 15 20];
    S.P_tx_dBm = cfg.P_tx_dBm;
    S.EbNo_op = op.EbNo_dB;
    S.snr_u1_dB = op.snr_u1_dB;
    S.base_penalty_dB = base_penalty;
    S.base_rcs = base_rcs;
    S.cfar_alpha_dB = 10*log10(cfg.cfar_alpha);
    S.labels = {'NOMA strong', 'NOMA weak', 'OMA strong', 'OMA weak'};
    S.survivor = cfg.target_labels{sv};
    S.sv = sv;
    S.xi_config = cfg.xi;
    seed_comm = 1001;
    seed_rate = 1002;
    seed_sense = 1003;

    fprintf('Buried-survivor study at %.1f dBm: Survivor penalty %.1f + Delta dB, operating point Eb/No %.1f dB\n', ...
        cfg.P_tx_dBm, base_penalty, op.EbNo_dB);
    fprintf('  Rescue Team SNR %.1f dB (unchanged); Survivor SNR %.1f - Delta dB; CFAR alpha %.2f dB (calibrated)\n', ...
        op.snr_u1_dB, op.snr_u2_dB, S.cfar_alpha_dB);

    %% Analytic part: 1 dB grid of Delta
    nf = numel(S.delta_fine);
    S.snr_u2_fine_dB = op.snr_u2_dB - S.delta_fine;
    S.ber_exact = nan(nf, 4);
    S.outage = nan(nf, 4);
    S.sumrate_fixed = nan(nf, 2);           % [NOMA OMA], fixed alpha / equal-split OMA
    S.rate_fixed = nan(nf, 4);              % [NOMA R1 R2, OMA R1 R2]
    S.rate = cell(nf, 1);
    for k = 1:nf
        cfg_d = with_delta(cfg, base_penalty, S.delta_fine(k));
        ab = analytic_ber(cfg_d, op.EbNo_dB);
        S.ber_exact(k, :) = [ab.noma_u1, ab.noma_u2, ab.oma_u1, ab.oma_u2];
        ot = link_outage(cfg_d, op.EbNo_dB);
        S.outage(k, :) = [ot.noma_u1, ot.noma_u2, ot.oma_u1, ot.oma_u2];

        cfg_d.study_ptx_dBm = cfg.P_tx_dBm;
        rng(seed_rate);                     % the same fading samples for every Delta
        st = noma_rate_study(cfg_d);
        S.rate{k} = rmfield(st, 'region');
        S.rate{k}.region = st.region{1};
        fx = st.fixed{1};                   % [R2 R1]
        S.rate_fixed(k, :) = [fx.noma(2), fx.noma(1), fx.oma(2), fx.oma(1)];
        S.sumrate_fixed(k, :) = [sum(fx.noma), sum(fx.oma)];
    end
    S.outage_R = ot.R;
    S.rate_xi = st.xi;
    S.rate_R2_targets = st.R2_targets;
    S.gain = cell2mat(cellfun(@(r) reshape(r.gain, 1, []), S.rate, 'UniformOutput', false));
    S.gain_rsma = cell2mat(cellfun(@(r) reshape(r.gain_rsma, 1, []), S.rate, 'UniformOutput', false));
    % S.gain(k, :) is the [numel(xi) x numel(R2 targets)] table for Delta k, flattened column-major
    fprintf('  Analytic grid (%d values of Delta) done (%.1f min).\n', nf, toc(t_all) / 60);

    %% Monte Carlo part, communications: coarse grid of Delta
    nc = numel(S.delta);
    S.comm = cell(nc, 1);
    for k = 1:nc
        d = S.delta(k);
        t_case = tic;
        % at the operating point, main-run stopping rules
        cfg_d = with_delta(cfg, base_penalty, d);
        cfg_d.EbNo_dB_range = op.EbNo_dB;
        rng(seed_comm);
        S.comm{k} = comm_sweep(cfg_d, true);
        c = S.comm{k};
        fprintf(['  Delta %4.1f dB | Survivor SNR %5.1f dB | raw BER weak NOMA %.2e / OMA %.2e | ' ...
                 'BLER weak NOMA %s / OMA %s (outage %.2e / %.2e) | sum-rate NOMA %.2f / OMA %.2f | ' ...
                 '%d frames (%d decoded), %.1f min\n'], ...
            d, op.snr_u2_dB - d, c.ber_u2_noma, c.ber_u2_oma, bler_str(c, 2), bler_str(c, 4), ...
            c.outage(2), c.outage(4), c.sumrate_noma, c.sumrate_oma, c.frames_used, c.coded_frames, toc(t_case) / 60);
    end

    %% Monte Carlo part, sensing: 1 dB grid of Delta
    % The Survivor's echo crosses its rubble twice: the baseline's
    % echo_loss_dB (twice the link's rubble, parameters_config) plus 2*Delta,
    % applied as an effective RCS.
    S.delta_sense = S.delta_fine;
    ns = numel(S.delta_sense);
    S.sense = cell(ns, 1);
    S.sense_alone = cell(ns, 1);   % Survivor only: the noise limit, without the rejection rule
    for k = 1:ns
        d = S.delta_sense(k);
        t_case = tic;
        cfg_s = cfg;
        cfg_s.targets(sv).rcs = base_rcs * 10^(-2 * d / 10);
        if sv == 1
            cfg_s.target_rcs = cfg_s.targets(1).rcs;
        end
        rng(seed_sense);
        S.sense{k} = sensing_scenario(cfg_s, cfg.num_monte_carlo, cfg.P_tx_dBm, true);   % 200 frames, as main_simulation
        sc = S.sense{k};
        % The same frames with the Survivor alone: separates the rejection by
        % the sidelobe-artefact rule from the noise limit
        cfg_a = cfg_s;
        cfg_a.targets = cfg_s.targets(sv);
        cfg_a.num_targets = 1;
        cfg_a.target_labels = cfg_s.target_labels(sv);
        rng(seed_sense);
        S.sense_alone{k} = sensing_scenario(cfg_a, cfg.num_monte_carlo, cfg.P_tx_dBm, true);
        sa = S.sense_alone{k};
        fprintf('  Delta %4.1f dB | radar P_d %.3f (alone %.3f), range %.2f cm (CRB %.2f), echo %.1f dB per RE, int. SNR %.1f dB | %.1f min\n', ...
            d, sc.Pd(sv), sa.Pd(1), 100 * sc.rmse_range(sv), 100 * sc.crb_range(sv), sc.snr_re_dB(sv), ...
            sc.snr_int_dB(sv), toc(t_case) / 60);
    end
    % Where the rule starts to reject the Survivor: a peak on the Vehicle's
    % Doppler column more than sidelobe_reject_dB below it, in any beam.
    others = setdiff(1:cfg.num_targets, sv);
    [~, j] = max(S.sense{1}.snr_re_dB(others));
    iv = others(j);                             % the strongest other echo: the Vehicle
    gap0 = S.sense{1}.snr_re_dB(iv) - S.sense{1}.snr_re_dB(sv);
    S.sidelobe_reject_dB = cfg.sidelobe_reject_dB;
    S.survivor_echo_loss_dB = cfg.targets(sv).echo_loss_dB;
    S.delta_rule = max(0, (cfg.sidelobe_reject_dB - gap0) / 2);
    fprintf('  Survivor echo at Delta = 0: %.1f dB below the Vehicle (rubble %.1f dB two way); the rule rejects it from Delta = %.2f dB\n', ...
        gap0, S.survivor_echo_loss_dB, S.delta_rule);

    %% Summary table: optimised gain at the configured SIC residual
    ix = find(abs(S.rate_xi - cfg.xi) < 1e-12, 1);
    ix0 = find(S.rate_xi == 0, 1);
    nX = numel(S.rate_xi);
    fprintf('\n  Optimised NOMA vs optimised OMA, Rescue Team rate gain at a guaranteed Survivor rate R2 (27 dBm):\n');
    fprintf('  %-8s %-10s', 'Delta', 'Surv SNR');
    for it = 1:numel(S.rate_R2_targets)
        fprintf('  R2=%-4g xi=%-5g  xi=0   ', S.rate_R2_targets(it), cfg.xi);
    end
    fprintf('\n');
    for k = 1:nf
        fprintf('  %4.0f dB  %6.1f dB ', S.delta_fine(k), S.snr_u2_fine_dB(k));
        for it = 1:numel(S.rate_R2_targets)
            fprintf('  %12s %7s', pct(S.gain(k, (it-1)*nX + ix)), pct(S.gain(k, (it-1)*nX + ix0)));
        end
        fprintf('\n');
    end
    S.runtime_min = toc(t_all) / 60;
    fprintf('  Buried-survivor study complete (%.1f min).\n', S.runtime_min);

    save(fullfile(out_dir, 'buried_survivor_study.mat'), '-struct', 'S');
    plot_studies('buried');
end

function cfg = with_delta(cfg, base_penalty, delta_dB)
% WITH_DELTA The Survivor's comm link with delta_dB more rubble. Nothing in
%   parameters_config is derived from weak_user_penalty_dB, and every comm
%   path reads it through link_noise_power, so setting it here is complete.
    cfg.weak_user_penalty_dB = base_penalty + delta_dB;
end

function s = bler_str(c, col)
% A zero-error point as "0 in N" with its 95% upper bounds (independent
% codewords / frames, zero_error_bound), never as 1/N.
    if c.bler(col) == 0
        s = sprintf('0 in %d (95%% bound %.1e indep. / %.1e per frame)', c.bler_codewords, ...
            c.bler_ub_indep, c.bler_ub_frame);
    else
        s = sprintf('%.2e', c.bler(col));
    end
end

function s = pct(g)
    if isnan(g)
        s = 'infeasible';
    else
        s = sprintf('%+.1f%%', 100 * g);
    end
end
