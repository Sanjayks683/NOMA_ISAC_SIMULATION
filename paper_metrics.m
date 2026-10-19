function P = paper_metrics()
% PAPER_METRICS Auditable paper numbers and decoded-payload goodput.
% Source fields and derivations are exported with each value. Goodput counts
% successfully decoded information bits, with no retransmissions or protocol
% overhead beyond the simulated pilots, guards, code tails and cyclic prefix.
    root = fileparts(mfilename('fullpath'));
    out = fullfile(root, 'results');
    D = load(fullfile(out, 'results.mat'), 'cfg', 'res');
    H = load(fullfile(out, 'headline_uncertainty.mat'));
    cfg = D.cfg; res = D.res;
    info = cfg.code_info_bits;
    P.geometry.rescue_target_index = cfg.user1_target_idx;
    P.geometry.survivor_target_index = cfg.user2_target_idx;
    for k = 1:2
        target = [cfg.user1_target_idx, cfg.user2_target_idx];
        rel = cfg.targets(target(k)).pos - cfg.uav_pos;
        P.geometry.slant_m(k) = norm(rel);
        P.geometry.ground_m(k) = norm(rel(1:2));
    end
    P.normalization.info_bits_per_user_symbol = info;
    P.normalization.info_bits_per_data_RE = info / cfg.num_data_sc;
    P.normalization.info_bit_s_Hz_nominal = info / (cfg.B * cfg.T_ofdm);
    P.normalization.offered_payload_bit_s = info / cfg.T_ofdm;
    P.normalization.gaussian_data_RE_to_nominal = cfg.num_data_sc / (cfg.B * cfg.T_ofdm);
    P.normalization.definition = 'Gaussian rates are bits per data RE. Nominal rates include pilots, guards and CP. Goodput excludes failed codewords and has no HARQ.';
    P.headline = H;
    P.goodput.link_order = {'Rescue NOMA', 'Survivor NOMA', 'Rescue OMA', 'Survivor OMA'};
    bler = [H.Resc.bler(1), H.Surv.bler(1), H.Resc.bler(2), H.Surv.bler(2)];
    P.goodput.bler = bler;
    P.goodput.bit_s = P.normalization.offered_payload_bit_s * (1 - bler);
    P.goodput.nominal_bit_s_Hz = P.goodput.bit_s / cfg.B;
    P.goodput.sweep_bit_s = P.normalization.offered_payload_bit_s * (1 - res.bler);
    P.goodput.sweep_EbNo_dB = res.EbNo;
    P.fixed_gaussian_rate_data_RE = [interp1(res.EbNo, res.sumrate_noma, res.op.EbNo_dB), ...
        interp1(res.EbNo, res.sumrate_oma, res.op.EbNo_dB)];
    P.fixed_gaussian_rate_nominal = P.fixed_gaussian_rate_data_RE * P.normalization.gaussian_data_RE_to_nominal;
    st = res.rate_study;
    ix = find(abs(st.xi - cfg.xi) < 1e-10, 1);
    ip = find(abs(st.ptx_dBm - cfg.P_tx_dBm) < 1e-10, 1);
    it = find(abs(st.R2_targets - 1) < 1e-10, 1);
    P.optimized_rescue_gain_percent_at_R2_1 = 100 * st.gain(ix, ip, it);
    P.sensing.survivor_range_rmse_cm = 100 * res.scen.rmse_range(1);
    P.sensing.survivor_ground_rmse_cm = 100 * res.scen.rmse_pos(1);
    C = struct('id', {}, 'value', {}, 'unit', {}, 'source_file', {}, 'source_field', {}, 'derivation', {});
    C(end+1) = claim('communication_user_geometry', [P.geometry.slant_m;P.geometry.ground_m], 'm; rows slant, ground; columns Rescue, Survivor', 'results.mat', 'cfg.user1_target_idx; cfg.user2_target_idx; cfg.targets; cfg.uav_pos', 'norm(target_position-UAV_position), horizontal norm');
    C(end+1) = claim('survivor_BLER', H.Surv.bler, 'probability; NOMA, OMA', 'headline_uncertainty.mat', 'Surv.bler', 'pooled paired frames');
    C(end+1) = claim('survivor_error_reduction', 100*(1-H.Surv.ratio), 'percent', 'headline_uncertainty.mat', 'Surv.ratio', '100*(1-ratio)');
    C(end+1) = claim('survivor_reduction_CI95', 100*(1-H.Surv.ratio_ci_boot([2,1])), 'percent', 'headline_uncertainty.mat', 'Surv.ratio_ci_boot', '100*(1-CI([2,1]))');
    C(end+1) = claim('headline_frames_codewords', [H.Surv.frames,H.Surv.codewords], 'frames, codewords per link', 'headline_uncertainty.mat', 'Surv.frames; Surv.codewords', 'direct');
    C(end+1) = claim('headline_seeds', H.Surv.seeds, 'seed identifiers', 'headline_uncertainty.mat', 'Surv.seeds', 'direct');
    C(end+1) = claim('fixed_gaussian_sum_rate', P.fixed_gaussian_rate_data_RE, 'bit/data RE; NOMA, OMA', 'results.mat', 'res.EbNo; res.sumrate_noma; res.sumrate_oma; res.op.EbNo_dB', 'linear interpolation at the link-budget operating point');
    C(end+1) = claim('optimized_rescue_gain', P.optimized_rescue_gain_percent_at_R2_1, 'percent', 'results.mat', 'res.rate_study.gain; xi; ptx_dBm; R2_targets', 'xi=0.01, Ptx=27 dBm, R2=1 bit/data RE');
    C(end+1) = claim('survivor_range_RMSE', P.sensing.survivor_range_rmse_cm, 'cm', 'results.mat', 'res.scen.rmse_range(1)', '100*metres; detected targets');
    C(end+1) = claim('survivor_position_RMSE', P.sensing.survivor_ground_rmse_cm, 'cm', 'results.mat', 'res.scen.rmse_pos(1)', '100*metres; detected targets');
    C(end+1) = claim('decoded_payload_goodput', P.goodput.bit_s / 1e6, 'Mbit/s; Rescue NOMA, Survivor NOMA, Rescue OMA, Survivor OMA', 'headline_uncertainty.mat; results.mat', 'Resc.bler; Surv.bler; cfg.code_info_bits; cfg.T_ofdm', 'information_bits/T_ofdm * (1-BLER)');
    for entry = {'strip_mission.mat', 'strip_mission_K.mat'}
        f = entry{1};
        if ~exist(fullfile(out, f), 'file'), continue; end
        S = load(fullfile(out, f));
        ia = find(abs(S.af_g + 15) < 1e-9, 1);
        survivor = find(strcmp(S.classes, 'Survivor'), 1);
        obs = S.Pd(survivor, S.icued, ia, 1);
        n = S.N(survivor);
        C(end+1) = claim([erase(f,'.mat'), '_survivor_count'], [round(obs*n),n], 'detected, total', f, ...
            'Pd(Survivor,icued,gamma=-15,single); N(Survivor)', 'round(Pd*N), N; cued autofocus and single coverage'); %#ok<AGROW>
    end
    if exist(fullfile(out, 'buried_survivor_study.mat'), 'file')
        B = load(fullfile(out, 'buried_survivor_study.mat'));
        P.burial = B;
        ds = B.delta; if isfield(B, 'delta_sense'), ds = B.delta_sense; end   % sensing has its own grid
        k = find(ds == 10, 1);
        C(end+1) = claim('burial_10dB_detection', [B.sense{k}.Pd(B.sv), B.sense_alone{k}.Pd(1)], ...
            'probability; full scene, Survivor alone', 'buried_survivor_study.mat', 'delta_sense; sv; sense{k}.Pd; sense_alone{k}.Pd', 'select delta=10 dB; full-scene and single-target processors');
    end
    P.claims = C;
    save(fullfile(out, 'paper_metrics.mat'), '-struct', 'P');
    fid = fopen(fullfile(out, 'paper_claims.json'), 'w');
    if fid < 0, error('paper_metrics:Write', 'Cannot write paper_claims.json.'); end
    cleanup = onCleanup(@() fclose(fid));
    fwrite(fid, jsonencode(struct('geometry', P.geometry, 'normalization', P.normalization, 'claims', C)), 'char');
    fprintf('Offered payload per user: %.3f Mbit/s, %.6f bit/s/Hz nominal, %.6f bit/data RE.\n', ...
        P.normalization.offered_payload_bit_s/1e6, P.normalization.info_bit_s_Hz_nominal, P.normalization.info_bits_per_data_RE);
    fprintf('Decoded payload [Rescue NOMA, Survivor NOMA, Rescue OMA, Survivor OMA] Mbit/s: %s\n', mat2str(P.goodput.bit_s/1e6, 9));
    fprintf('Rescue slant/ground %.6f / %.6f m; Survivor %.6f / %.6f m.\n', P.geometry.slant_m(1), P.geometry.ground_m(1), P.geometry.slant_m(2), P.geometry.ground_m(2));
end

function c = claim(id, value, unit, file, field, derivation)
    c = struct('id', id, 'value', {value}, 'unit', unit, 'source_file', file, 'source_field', field, 'derivation', derivation);
end
