function cfg = cfar_calibrate(cfg)
% CFAR_CALIBRATE Set the CA-CFAR threshold factor from noise-only frames.
%
%   cfg = cfar_calibrate(cfg) adds cfg.cfar_alpha, which phase4 then uses in
%   place of the textbook factor.
%
%   The textbook factor alpha = N*(Pfa^(-1/N) - 1) assumes N independent
%   exponential training cells. Zero-padding (2.24x range, 2x Doppler) and the
%   Chebyshev windows correlate neighbouring cells, so the noise estimate
%   fluctuates more than the formula expects and the real false-alarm rate
%   comes out several times the design value (7x was measured before this
%   calibration existed).
%
%   Method: the cell under test is exponential with mean mu, so given the
%   normalised noise estimate Z = noise_average/mu the conditional false-alarm
%   probability is exp(-alpha*Z). Alpha is solved from
%       mean(exp(-alpha*Z)) = Pfa
%   over every tested cell of cfg.cfar_calib_frames noise-only frames.
%   Averaging the conditional probability, instead of counting threshold
%   crossings, gives a stable answer at Pfa = 1e-6 from a few million cells.
%   The frames use real transmit waveforms from phase1, so the matched filter
%   sees the same constellation statistics as in the simulation.

    cfg_nom = cfg;
    if isfield(cfg_nom, 'cfar_alpha')
        cfg_nom = rmfield(cfg_nom, 'cfar_alpha');
    end
    % Only receiver noise: the self-interference canceller has nothing to do.
    cfg_nom.si_isolation_dB = Inf;

    % With an array every beam map is tested, so there are tens of millions
    % of cells; Z is kept as a histogram on a fine logarithmic grid (bin ratio
    % 1.0005, far finer than exp(-alpha*Z) varies).
    edges = exp(log(1e-3):5e-4:log(1e3));
    counts = zeros(1, numel(edges) - 1);
    alpha_nominal = NaN;
    num_cells = 0;
    for k = 1:cfg.cfar_calib_frames
        tx_time = phase1_waveform(cfg);
        [~, ~, ~, ~, ~, ~, info] = phase4_radar_processor(radar_noise(cfg), tx_time, cfg_nom);
        % The noise is white and the processing linear and shift-invariant, so
        % every cell of every beam has the same expected power; the mean of the
        % maps estimates it.
        mu = mean(info.power(:));
        Zk = info.noise_average(info.tested) / mu;
        counts = counts + histcounts(Zk, edges);
        num_cells = num_cells + numel(Zk);
        alpha_nominal = info.alpha;
    end
    Zc = sqrt(edges(1:end-1) .* edges(2:end));   % geometric bin centres
    wts = counts / sum(counts);

    pfa_of = @(alpha) sum(wts .* exp(-alpha * Zc));
    f = @(log_alpha) log(pfa_of(exp(log_alpha))) - log(cfg.cfar_Pfa);
    cfg.cfar_alpha = exp(fzero(f, log(alpha_nominal) + [-1, 3]));

    fprintf('CFAR calibration (%d noise-only frames, %d cells):\n', ...
        cfg.cfar_calib_frames, num_cells);
    fprintf('  textbook alpha %.2f dB -> actual Pfa %.2e (design %.0e)\n', ...
        10*log10(alpha_nominal), pfa_of(alpha_nominal), cfg.cfar_Pfa);
    fprintf('  calibrated alpha %.2f dB -> Pfa %.2e\n', ...
        10*log10(cfg.cfar_alpha), pfa_of(cfg.cfar_alpha));
end
