function link_study(part)
% LINK_STUDY Channel code, interleaving and waveform: OFDM vs OTFS vs AFDM,
%   convolutional vs LDPC, per-symbol vs frame interleaving.
%
%   link_study('flat')      - coded BLER over Eb/No, flat Rician fading
%   link_study('multipath') - the same with 30 ns delay spread
%   link_study('sensing')   - radar performance of each waveform's signal
%   link_study('iterflat'), link_study('itermultipath')
%                           - the OTFS / AFDM configurations again with the
%                             iterative (VAMP) detector of waveform_detect
%   link_study('plot')      - figure from the saved parts
%   The parts save results/link_study_<part>.mat and can run in parallel.
%
%   Configurations (all rate 1/2, 336 information bits per 684-bit codeword,
%   NOMA and OMA through identical channels, 80 frames per point):
%     CC  / OFDM / symbol : the main results (one codeword per OFDM symbol)
%     CC  / OFDM / frame  : codeword bits interleaved over the whole frame
%     CC  / OTFS          : delay-Doppler spreading over the frame, LMMSE
%     CC  / AFDM          : chirp spreading over each symbol, LMMSE
%     LDPC/ OFDM / symbol, LDPC / OFDM / frame, LDPC / OTFS
%   The flat channel is constant over a symbol and across the band, so a
%   per-symbol codeword sees one fade (outage-limited) and AFDM, which
%   spreads within a symbol, must equal OFDM there; frame interleaving and
%   OTFS reach across the frame, about five coherence times of the Jakes
%   fading, but a frame can still fade as a whole. With delay spread each
%   symbol also has frequency diversity.
%   Sensing: the same processor on each waveform's transmitted signal,
%   three-target scenario (60 frames) and the matched filter's
%   data-dependent floor (noise-free Vehicle-only frame).

    rehash toolboxreset;
    maxNumCompThreads(2);
    if ~strcmp(part, 'plot'), run_meta = reproducibility_seed('link', part); end
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    configs = {struct('code_type', 'conv', 'waveform', 'ofdm', 'interleave', 'symbol'), ...
               struct('code_type', 'conv', 'waveform', 'ofdm', 'interleave', 'frame'), ...
               struct('code_type', 'conv', 'waveform', 'otfs', 'interleave', 'symbol'), ...
               struct('code_type', 'conv', 'waveform', 'afdm', 'interleave', 'symbol'), ...
               struct('code_type', 'ldpc', 'waveform', 'ofdm', 'interleave', 'symbol'), ...
               struct('code_type', 'ldpc', 'waveform', 'ofdm', 'interleave', 'frame'), ...
               struct('code_type', 'ldpc', 'waveform', 'otfs', 'interleave', 'symbol')};
    names = {'CC, OFDM, per symbol', 'CC, OFDM, frame interleaved', 'CC, OTFS', 'CC, AFDM', ...
             'LDPC, OFDM, per symbol', 'LDPC, OFDM, frame interleaved', 'LDPC, OTFS'};
    t_all = tic;
    switch part
        case {'flat', 'multipath', 'iterflat', 'itermultipath'}
            iterative = startsWith(part, 'iter');
            switch part
                case 'flat',          run_idx = 1:7;         ds = 0;
                case 'multipath',     run_idx = [1 2 3 4 6]; ds = 30;
                case 'iterflat',      run_idx = [3 7];       ds = 0;    % AFDM equals OFDM on a flat symbol
                case 'itermultipath', run_idx = [3 4];       ds = 30;
            end
            if iterative
                names = cellfun(@(n) [n, ', iterative'], names, 'UniformOutput', false);
            end
            EbNo = 10:3:31;
            frames = 80;
            res = struct('name', names(run_idx), 'bler', [], 'bler_ci', [], 'bler_plot_floor', [], ...
                'bler_codewords', [], 'bler_ub_indep', [], 'bler_ub_frame', [], 'outage', []);
            for k = 1:numel(run_idx)
                o = configs{run_idx(k)};
                o.delay_spread_ns = ds;
                if iterative, o.detector = 'vamp'; end
                cfg = parameters_config(o);
                reproducibility_seed('link', part);   % every configuration on the same draws (paired)
                cfg.EbNo_dB_range = EbNo;
                cfg.num_monte_carlo = frames; cfg.mc_max_frames = frames; cfg.coded_max_frames = frames;
                r = comm_sweep(cfg, true);
                res(k).bler = r.bler;
                res(k).bler_ci = r.bler_ci;
                res(k).bler_plot_floor = r.bler_plot_floor;
                res(k).bler_codewords = r.bler_codewords;
                res(k).bler_ub_indep = r.bler_ub_indep;
                res(k).bler_ub_frame = r.bler_ub_frame;
                res(k).outage = r.outage;
                fprintf('%-30s (%s) Survivor BLER NOMA %s | OMA %s (%.0f s)\n', names{run_idx(k)}, part, ...
                    mat2str(r.bler(:, 2).', 2), mat2str(r.bler(:, 4).', 2), toc(t_all));
                fprintf('%-30s (%s) Rescue   BLER NOMA %s | OMA %s\n', names{run_idx(k)}, part, ...
                    mat2str(r.bler(:, 1).', 2), mat2str(r.bler(:, 3).', 2));
            end
            save(fullfile(out_dir, sprintf('link_study_%s.mat', part)), 'res', 'EbNo', 'frames', 'ds', 'run_meta');
        case 'sensing'
            wf = {'ofdm', 'otfs', 'afdm'};
            sens = struct('waveform', wf, 'Pd', [], 'ratio_range', [], 'ratio_vel', [], 'false_pf', [], 'floor_dB', []);
            cfg0 = cfar_calibrate(parameters_config());
            for k = 1:numel(wf)
                cfg = parameters_config(struct('waveform', wf{k}));
                reproducibility_seed('link', part);   % every waveform on the same draws (paired)
                cfg.cfar_alpha = cfg0.cfar_alpha;
                sc = sensing_scenario(cfg, 60, [], true);
                % data-dependent floor: noise-free Vehicle, mean power away from its mainlobe
                c1 = cfg; c1.num_rx = 1; c1.beam_u = 0; c1.beam_weights = 1; c1.beam_guard = 0;
                tgt = cfg.targets(2); tgt.u = 0;
                fl = zeros(1, 5);
                for f = 1:5
                    tx = phase1_waveform(c1);
                    [rd, ~, r_ax, v_ax] = phase4_radar_processor(radar_echo(tx, c1, tgt, 1), tx, c1);
                    far = abs(r_ax.' - tgt.target_range) > 20 & abs(v_ax - tgt.v_radial) > 10;
                    fl(f) = mean(rd(far)) / max(rd(:));
                end
                sens(k).Pd = sc.Pd;
                sens(k).ratio_range = sc.rmse_range ./ sc.crb_range;
                sens(k).ratio_vel = sc.rmse_vel ./ sc.crb_vel;
                sens(k).false_pf = sc.false_per_frame;
                sens(k).floor_dB = 10*log10(mean(fl));
                fprintf('%s: Pd %s | range RMSE/CRB %s | vel RMSE/CRB %s | false %.2f | data-dependent floor %.1f dB (%.0f s)\n', ...
                    upper(wf{k}), mat2str(sc.Pd, 3), mat2str(round(sens(k).ratio_range, 2)), ...
                    mat2str(round(sens(k).ratio_vel, 2)), sc.false_per_frame, sens(k).floor_dB, toc(t_all));
            end
            save(fullfile(out_dir, 'link_study_sensing.mat'), 'sens', 'run_meta');
        case 'plot'
            plot_studies('link');
    end
    fprintf('link_study(''%s'') complete (%.1f min).\n', part, toc(t_all) / 60);
end
