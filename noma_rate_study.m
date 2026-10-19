function study = noma_rate_study(cfg)
% NOMA_RATE_STUDY NOMA vs OMA with each scheme's resources optimised.
%
%   study = noma_rate_study(cfg)
%
%   The main sweep compares one fixed NOMA power split (alpha = 0.2 / 0.8)
%   against an OMA baseline that splits power and bandwidth equally. Neither
%   is the best that scheme can do, so that comparison cannot say whether NOMA
%   itself helps. This study compares achievable-rate REGIONS instead:
%
%     NOMA: alpha1 swept over (0, 0.5] (the weak user keeps the larger share,
%           so the SIC order holds), for each SIC residual xi in cfg.study_xi.
%     OMA:  bandwidth share beta and power share p both optimised.
%
%   Both regions allow time-sharing (upper concave envelope, including the
%   single-user corners). Rates are ergodic over the same Rician fading
%   marginals as the simulation (K = 10 / 5 dB; the time correlation does not
%   change an ergodic mean), at the Eb/No each transmit power in
%   cfg.study_ptx_dBm gives the users (comm_operating_point). NOMA and OMA use
%   the same fading samples.
%
%     RSMA: one-layer rate splitting. A common stream (power Pc) is decoded
%           first by BOTH users, treating the private streams as noise, and
%           its rate Rc is shared between them in any proportion; each user
%           then removes it (leaving the same xi residual as NOMA's SIC) and
%           decodes its own private stream (P1, P2), treating the other's as
%           noise. NOMA is the special case P2 = 0 with all of Rc given to
%           the weak user; Pc = 0 is treating interference as noise.
%           Pc and the private split are both swept.
%
%   Headline metric: the strong user's rate at a guaranteed weak-user rate R2
%   (cfg.study_R2_targets), best NOMA (or RSMA) vs best OMA.
%
%   Output fields (nX = numel(xi), nP = numel(ptx), nT = numel(R2 targets)):
%     xi, ptx_dBm, EbNo_dB, R2_targets
%     r1_noma [nX x nP x nT], r1_oma [nP x nT]  - strong-user rate at each target
%                                                  (NaN where the target is infeasible)
%     gain    [nX x nP x nT]                     - r1_noma ./ r1_oma - 1
%     r1_rsma, gain_rsma [nX x nP x nT]          - the same for RSMA
%     region  {nP} struct: r2_grid, r1_oma, r1_noma, r1_rsma [nX x numel(r2_grid)]
%     fixed   {nP} struct: current NOMA point (alpha1 = cfg.alpha1, xi = cfg.xi)
%                          and current equal-split OMA point, as [R2 R1]

    xi_list = cfg.study_xi(:).';
    ptx = cfg.study_ptx_dBm(:).';
    R2t = cfg.study_R2_targets(:).';
    nX = numel(xi_list); nP = numel(ptx); nT = numel(R2t);
    N = cfg.study_fading_samples;

    % Fading samples, shared by every case (common random numbers)
    h2_of = @(K_dB) abs(sqrt(10^(K_dB/10) / (10^(K_dB/10) + 1)) + ...
        sqrt(1 / (10^(K_dB/10) + 1)) * (randn(1, N) + 1i * randn(1, N)) / sqrt(2)).^2;
    H1 = h2_of(cfg.K_factor_dB_strong);
    H2 = h2_of(cfg.K_factor_dB_weak);

    alpha1 = linspace(0.002, 0.5, 250).';
    alpha2 = 1 - alpha1;
    beta = linspace(0.01, 0.99, 99).';     % OMA bandwidth share of the strong user
    p = linspace(0.005, 0.995, 199);       % OMA power share of the strong user
    x_grid = logspace(-4, 4, 600).';       % tabulation grid for E[log2(1 + x*g)]

    study.xi = xi_list;
    study.ptx_dBm = ptx;
    study.R2_targets = R2t;
    study.EbNo_dB = zeros(1, nP);
    study.r1_noma = nan(nX, nP, nT);
    study.r1_oma = nan(nP, nT);
    study.r1_rsma = nan(nX, nP, nT);
    Pc_grid = linspace(0, 1, 41);          % RSMA common-stream power
    q = linspace(0, 1, 41).';              % RSMA private split, strong user's share
    study.region = cell(1, nP);
    study.fixed = cell(1, nP);

    for ip = 1:nP
        op = comm_operating_point(cfg, ptx(ip));
        study.EbNo_dB(ip) = op.EbNo_dB;
        [noise_strong, noise_weak] = link_noise_power(cfg, op.EbNo_dB);
        g1 = H1 / noise_strong;   % per-subcarrier SNR samples, unit-power symbols
        g2 = H2 / noise_weak;
        R1_single = mean(log2(1 + g1));
        R2_single = mean(log2(1 + g2));

        % --- OMA: R1 = beta*E[log2(1 + (p/beta)*g1)], R2 = (1-beta)*E[log2(1 + ((1-p)/(1-beta))*g2)]
        % E[log2(1 + x*g)] is tabulated once per user and interpolated in log(x).
        F1 = mean(log2(1 + x_grid .* g1), 2);
        F2 = mean(log2(1 + x_grid .* g2), 2);
        x1 = p ./ beta;
        x2 = (1 - p) ./ (1 - beta);
        R1o = beta .* interp1(log(x_grid), F1, log(x1));
        R2o = (1 - beta) .* interp1(log(x_grid), F2, log(x2));
        [hull_x_oma, hull_y_oma] = upper_hull([R2o(:); 0; R2_single], [R1o(:); R1_single; 0]);

        r2_grid = linspace(0, R2_single, 200);
        region.r2_grid = r2_grid;
        region.r1_oma = interp1(hull_x_oma, hull_y_oma, r2_grid);
        region.r1_noma = zeros(nX, numel(r2_grid));
        region.r1_rsma = zeros(nX, numel(r2_grid));
        study.r1_oma(ip, :) = hull_at(hull_x_oma, hull_y_oma, R2t);

        for ix = 1:nX
            xi = xi_list(ix);
            % U2's message must be decodable at U2 and, for SIC, at U1.
            R2n = mean(min(log2(1 + alpha2 .* g2 ./ (alpha1 .* g2 + 1)), ...
                           log2(1 + alpha2 .* g1 ./ (alpha1 .* g1 + 1))), 2);
            R1n = mean(log2(1 + alpha1 .* g1 ./ (xi * alpha2 .* g1 + 1)), 2);
            [hx, hy] = upper_hull([R2n; 0; R2_single], [R1n; R1_single; 0]);
            region.r1_noma(ix, :) = interp1(hx, hy, r2_grid);
            study.r1_noma(ix, ip, :) = hull_at(hx, hy, R2t);

            % RSMA: for each (Pc, split) the rate pair moves along a segment
            % as Rc is shared out; both ends go into the hull.
            pr2 = cell(numel(Pc_grid), 1);
            pr1 = cell(numel(Pc_grid), 1);
            for ic = 1:numel(Pc_grid)
                Pc = Pc_grid(ic);
                Pp = 1 - Pc;
                Rc = mean(min(log2(1 + Pc * g1 ./ (Pp * g1 + 1)), log2(1 + Pc * g2 ./ (Pp * g2 + 1))));
                P1 = Pp * q;
                P2 = Pp * (1 - q);
                Rp1 = mean(log2(1 + P1 .* g1 ./ ((P2 + xi * Pc) .* g1 + 1)), 2);
                Rp2 = mean(log2(1 + P2 .* g2 ./ ((P1 + xi * Pc) .* g2 + 1)), 2);
                pr2{ic} = [Rp2 + Rc; Rp2];
                pr1{ic} = [Rp1; Rp1 + Rc];
            end
            % NOMA is a special case of RSMA, so its (finer) alpha sweep joins
            % the hull: RSMA >= NOMA by construction, not by grid luck.
            [hx, hy] = upper_hull([vertcat(pr2{:}); R2n; 0; R2_single], [vertcat(pr1{:}); R1n; R1_single; 0]);
            region.r1_rsma(ix, :) = interp1(hx, hy, r2_grid);
            study.r1_rsma(ix, ip, :) = hull_at(hx, hy, R2t);
        end
        study.region{ip} = region;

        % The simulation's fixed configuration, for reference markers
        a1 = cfg.alpha1; a2 = cfg.alpha2;
        fixed.noma = [mean(min(log2(1 + a2*g2 ./ (a1*g2 + 1)), log2(1 + a2*g1 ./ (a1*g1 + 1)))), ...
                      mean(log2(1 + a1*g1 ./ (cfg.xi*a2*g1 + 1)))];
        fixed.oma = [0.5 * mean(log2(1 + g2)), 0.5 * mean(log2(1 + g1))];
        study.fixed{ip} = fixed;
    end
    study.gain = study.r1_noma ./ reshape(study.r1_oma, 1, nP, nT) - 1;
    study.gain_rsma = study.r1_rsma ./ reshape(study.r1_oma, 1, nP, nT) - 1;
end

function r1 = hull_at(hx, hy, r2)
% HULL_AT Strong-user rate on the region boundary at weak-user rates r2;
%   NaN where r2 exceeds what the weak user can reach at all, or where the
%   strong user would get (numerically) nothing.
    r1 = interp1(hx, hy, r2);
    r1(r2 > max(hx) | r1 <= 1e-9) = NaN;
end

function [hx, hy] = upper_hull(x, y)
% UPPER_HULL Upper concave envelope of the points (x, y), i.e. the rate-region
%   boundary with time-sharing (Andrew's monotone chain). Returned sorted by x.
    xy = sortrows([x(:), y(:)], [1, -2]);
    x = xy(:, 1);
    y = xy(:, 2);
    keep = zeros(numel(x), 1);
    n = 0;
    for k = 1:numel(x)
        while n >= 2
            i1 = keep(n-1); i2 = keep(n);
            cross = (x(i2) - x(i1)) * (y(k) - y(i1)) - (y(i2) - y(i1)) * (x(k) - x(i1));
            if cross >= 0
                n = n - 1;
            else
                break;
            end
        end
        n = n + 1;
        keep(n) = k;
    end
    hx = x(keep(1:n));
    hy = y(keep(1:n));
    % interp1 needs strictly increasing x
    [hx, u] = unique(hx, 'last');
    hy = hy(u);
end
