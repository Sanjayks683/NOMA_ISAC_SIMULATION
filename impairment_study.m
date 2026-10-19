function impairment_study(part)
% IMPAIRMENT_STUDY Hardware impairments and multipath, one at a time and combined.
%
%   impairment_study          - both halves
%   impairment_study('comm')  - communications only (independent of the radar window)
%   impairment_study('sensing') - sensing only; keeps the saved comm half
%
% Communications (coded BLER and raw BER at Eb/No 20-30 dB, 100 frames per
% point, NOMA and OMA through identical channels):
%   ideal | PA at 8 and 5 dB back-off | phase noise (UAV / UE at 1 MHz:
%   -100/-90 and -95/-85 dBc/Hz) | multipath with 10 and 30 ns delay spread |
%   combined (PA 6 dB, -100/-90 dBc/Hz, 30 ns).
% Sensing (the three-target scenario at 27 dBm, 8-element array, 100 frames):
%   ideal | PA at 5 dB back-off | UAV phase noise -90 dBc/Hz |
%   self-interference at 60 dB isolation: cancelled with the digital
%   reference (ideal PA and PA at 6 dB back-off), cancelled with the PA
%   output as reference (PA 6 dB), not cancelled | 80 dB isolation, digital
%   reference, PA 6 dB | combined (PA 6 dB, -95 dBc/Hz, 60 dB isolation,
%   PA-output reference).
% Results: results/impairment_study.mat, figure
% x6GNOMA_ISAC_ImpairmentStudy.png. About 30 minutes.

    if nargin < 1
        part = 'all';
    end
    rehash toolboxreset;
    maxNumCompThreads(2);
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    t_all = tic;
    mat = fullfile(out_dir, 'impairment_study.mat');
    run_meta = struct();
    if ~strcmp(part, 'all') && exist(mat, 'file')
        S = load(mat);
        comm = S.comm; sense = S.sense; EbNo = S.EbNo; frames = S.frames;
        if isfield(S, 'run_meta'), run_meta = S.run_meta; end
    end

    if any(strcmp(part, {'all', 'comm'}))
        %% Communications
        run_meta.comm = reproducibility_seed('impairment', 'comm');
        comm_cases = {struct(), struct('pa_ibo_dB', 8), struct('pa_ibo_dB', 5), ...
            struct('pn_uav_dBc', -100, 'pn_ue_dBc', -90), struct('pn_uav_dBc', -95, 'pn_ue_dBc', -85), ...
            struct('delay_spread_ns', 10), struct('delay_spread_ns', 30), ...
            struct('pa_ibo_dB', 6, 'pn_uav_dBc', -100, 'pn_ue_dBc', -90, 'delay_spread_ns', 30)};
        comm_names = {'Ideal', 'PA IBO 8 dB', 'PA IBO 5 dB', 'PN -100/-90 dBc/Hz', 'PN -95/-85 dBc/Hz', ...
            'Multipath 10 ns', 'Multipath 30 ns', 'Combined'};
        EbNo = [20 24 28 30];
        frames = 100;
        comm = struct('name', comm_names, 'bler', [], 'bler_ci', [], 'ber', [], 'bler_plot_floor', [], ...
            'bler_codewords', [], 'bler_ub_indep', [], 'bler_ub_frame', []);
        for ic = 1:numel(comm_cases)
            cfg = parameters_config(comm_cases{ic});
            reproducibility_seed('impairment', 'comm');   % every case from the same seed; paired only while the draws match (PA cases are; phase noise and multipath draw extra numbers and diverge)
            cfg.EbNo_dB_range = EbNo;
            cfg.num_monte_carlo = frames; cfg.mc_max_frames = frames; cfg.coded_max_frames = frames;
            r = comm_sweep(cfg, true);
            comm(ic).bler = r.bler;
            comm(ic).bler_ci = r.bler_ci;
            comm(ic).bler_plot_floor = r.bler_plot_floor;
            comm(ic).bler_codewords = r.bler_codewords;
            comm(ic).bler_ub_indep = r.bler_ub_indep;
            comm(ic).bler_ub_frame = r.bler_ub_frame;
            comm(ic).ber = [r.ber_u1_noma, r.ber_u2_noma, r.ber_u1_oma, r.ber_u2_oma];
            fprintf('%-20s BLER at %d dB [NOMA s/w, OMA s/w]: %s | at %d dB: %s | raw BER at %d dB: %s (%.0f s)\n', ...
                comm_names{ic}, EbNo(end-1), mat2str(r.bler(end-1, :), 3), EbNo(1), mat2str(r.bler(1, :), 3), ...
                EbNo(end-1), mat2str(comm(ic).ber(end-1, :), 3), toc(t_all));
        end
    end

    if any(strcmp(part, {'all', 'sensing'}))
        %% Sensing
        run_meta.sensing = reproducibility_seed('impairment', 'sensing');
        sense_cases = {struct(), struct('pa_ibo_dB', 5), struct('pn_uav_dBc', -90), ...
            struct('si_isolation_dB', 60), struct('si_isolation_dB', 60, 'pa_ibo_dB', 6), ...
            struct('si_isolation_dB', 60, 'pa_ibo_dB', 6, 'si_ref', 'pa_output'), ...
            struct('si_isolation_dB', 60, 'si_cancel', false), ...
            struct('si_isolation_dB', 80, 'pa_ibo_dB', 6), ...
            struct('pa_ibo_dB', 6, 'pn_uav_dBc', -95, 'si_isolation_dB', 60, 'si_ref', 'pa_output')};
        sense_names = {'Ideal', 'PA IBO 5 dB', 'PN -90 dBc/Hz', 'SI 60 dB, cancelled', ...
            'SI 60 dB + PA 6 dB, digital ref.', 'SI 60 dB + PA 6 dB, PA-output ref.', 'SI 60 dB, no canceller', ...
            'SI 80 dB + PA 6 dB, digital ref.', 'Combined'};
        cfg_ideal = cfar_calibrate(parameters_config());
        sense = struct('name', sense_names, 'Pd', [], 'ratio_range', [], 'ratio_vel', [], 'rmse_pos', [], 'false_pf', []);
        for ic = 1:numel(sense_cases)
            cfg = parameters_config(sense_cases{ic});
            reproducibility_seed('impairment', 'sensing');   % every case from the same seed; paired only while the draws match (PA cases are; phase noise and SI draw extra numbers and diverge)
            cfg.cfar_alpha = cfg_ideal.cfar_alpha;
            sc = sensing_scenario(cfg, 100, [], true);
            sense(ic).Pd = sc.Pd;
            sense(ic).ratio_range = sc.rmse_range ./ sc.crb_range;
            sense(ic).ratio_vel = sc.rmse_vel ./ sc.crb_vel;
            sense(ic).rmse_pos = sc.rmse_pos;
            sense(ic).false_pf = sc.false_per_frame;
            fprintf('%-36s Pd %s | range RMSE/CRB %s | vel RMSE/CRB %s | position %s cm | false %.2f (%.0f s)\n', ...
                sense_names{ic}, mat2str(sc.Pd, 3), mat2str(round(sense(ic).ratio_range, 2)), ...
                mat2str(round(sense(ic).ratio_vel, 2)), mat2str(round(100 * sc.rmse_pos, 1)), sc.false_per_frame, toc(t_all));
        end
    end
    save(mat, 'comm', 'sense', 'EbNo', 'frames', 'run_meta');

    %% Figure
    plot_studies('impairment');
    fprintf('impairment_study(''%s'') complete (%.1f min).\n', part, toc(t_all) / 60);
end
