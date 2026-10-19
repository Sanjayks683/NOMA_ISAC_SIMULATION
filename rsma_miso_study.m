function S = rsma_miso_study(cfg)
% RSMA_MISO_STUDY NOMA, RSMA, SDMA and OMA with several transmit antennas and
%   imperfect channel knowledge at the UAV.
%
%   S = rsma_miso_study(cfg)   saves results/rsma_miso_study.mat
%
%   noma_rate_study compares the schemes with one transmit antenna and
%   perfect CSIT, where RSMA collapses onto NOMA. Rate splitting was designed
%   for the other cases: several antennas, where users can also be separated
%   in space, and imperfect CSIT, where that separation leaks. This study
%   adds both.
%   - Array. A half-wavelength ULA of Nt elements at the UAV, each with the
%     single antenna's gain and the same total power, so MRT gains Nt.
%   - Users. The Rescue Team (K = 10 dB) and the Survivor (K = 5 dB) at
%     angles +-dtheta/2 off broadside, with Rician channels: a LoS steering
%     vector with a random common phase plus i.i.d. scattering.
%   - SNR. The per-antenna SNR the simulation's link budget gives at
%     transmit powers ptx_list (27 dBm is the operating point; lower powers
%     stand for longer or obstructed links, where rate splitting is said to
%     pay).
%   - CSIT. The UAV designs its precoders on h_hat = h - e, with e
%     CN(0, eps2) per antenna relative to unit channel power. Rates are those
%     of the true h; eps2 = 0 is perfect CSIT, 0.1 a -10 dB estimation error.
%   Schemes, all with total power 1 and ergodic rates over the same fading
%   and error samples:
%     OMA   bandwidth share and power share optimised, MRT beam per user.
%     SDMA  two private streams, power split optimised; interference treated
%           as noise. The private beams are regularised ZF, (H*H' + rho*I)\H,
%           over a family of rho from near-ZF through MMSE to MRT, the best
%           kept, so no scheme is held to one beam design.
%     NOMA  the Survivor's message on a common beam decoded by both users
%           (max-min beam in the span of the two channels), the Rescue Team's
%           on a private beam, decoded after SIC with residual xi.
%     RSMA  one layer: a common stream on the max-min beam plus two private
%           streams on the private beams. Common power and private split are
%           optimised; the common rate is shared in any proportion. SDMA
%           (common power 0) and NOMA (Survivor's private power 0, common rate
%           all to the Survivor) are special cases.
%   Every region is the upper concave hull of its points (time sharing).
%   Reported: max-min (equal) rate, sum rate, and the Rescue Team's rate at
%   the guaranteed Survivor rates cfg.study_R2_targets.
    rng(7);
    Nt_list = [1, 2, 4];
    dth_list = [10, 45];                        % user separation seen from the UAV (deg)
    eps_list = [0, 0.1];                        % CSIT error variance per antenna
    N = 5000;                                   % fading and CSIT-error samples per case
    xi = cfg.xi;
    ptx_list = [7, 17, cfg.P_tx_dBm];
    K = 10.^([cfg.K_factor_dB_strong, cfg.K_factor_dB_weak] / 10);
    Pc_grid = linspace(0, 1, 26);
    q_grid = linspace(0, 1, 26);
    schemes = {'OMA', 'SDMA', 'NOMA', 'RSMA'};
    R2t = cfg.study_R2_targets(:).';
    nN = numel(Nt_list); nD = numel(dth_list); nE = numel(eps_list); nS = numel(schemes); nP = numel(ptx_list);
    S.Nt = Nt_list; S.dtheta = dth_list; S.eps2 = eps_list; S.schemes = schemes; S.ptx_dBm = ptx_list;
    S.R2_targets = R2t; S.EbNo_dB = zeros(1, nP);
    S.maxmin = nan(nS, nN, nD, nE, nP); S.sumrate = nan(nS, nN, nD, nE, nP);
    S.r1_at = nan(nS, nN, nD, nE, nP, numel(R2t));
    S.region = cell(nN, nD, nE, nP);
    for iP = 1:nP
    op = comm_operating_point(cfg, ptx_list(iP));
    S.EbNo_dB(iP) = op.EbNo_dB;
    [n1, n2] = link_noise_power(cfg, op.EbNo_dB);
    for iN = 1:nN
        Nt = Nt_list(iN);
        n = (0:Nt-1).' - (Nt - 1) / 2;
        for iD = 1:nD
            th = [-1, 1] * dth_list(iD) / 2;
            % true channels [Nt x N] per user, unit mean power per antenna
            h = cell(1, 2);
            for u = 1:2
                a = exp(1i * pi * n * sind(th(u)));
                h{u} = sqrt(K(u) / (K(u) + 1)) * a .* exp(2i * pi * rand(1, N)) + ...
                       sqrt(1 / (K(u) + 1)) * (randn(Nt, N) + 1i * randn(Nt, N)) / sqrt(2);
            end
            for iE = 1:nE
                e2 = eps_list(iE);
                hh = cellfun(@(x) x - sqrt(e2 / 2) * (randn(size(x)) + 1i * randn(size(x))), h, 'UniformOutput', false);
                % beams from the estimates: MRT, MMSE (regularised ZF), max-min common
                mrt = cellfun(@(x) x ./ vecnorm(x, 2, 1), hh, 'UniformOutput', false);
                wc = maxmin_beam(hh{1}, hh{2});
                % gains |h_k^H w|^2 on the true channels, over the noise
                nz = [n1, n2];
                G = @(u, w) abs(sum(conj(h{u}) .* w, 1)).^2 / nz(u);
                g1c = G(1, wc); g2c = G(2, wc);
                g1m = G(1, mrt{1}); g2m = G(2, mrt{2});
                pts = cell(1, nS);
                % OMA: beta = bandwidth share, p = power share of the Rescue Team;
                % E[log2(1 + x g)] tabulated in x and interpolated
                [B, P] = ndgrid(linspace(0.02, 0.98, 49), linspace(0.02, 0.98, 49));
                xg = logspace(-3, 3, 400).';
                F1 = mean(log2(1 + xg .* g1m), 2); F2 = mean(log2(1 + xg .* g2m), 2);
                R1 = B(:) .* interp1(log(xg), F1, log(P(:) ./ B(:)));
                R2 = (1 - B(:)) .* interp1(log(xg), F2, log((1 - P(:)) ./ (1 - B(:))));
                pts{1} = [R2, R1];
                % SDMA / NOMA / RSMA over the private-beam family, common power Pc
                % and private split q
                p_sd = []; p_no = []; p_rs = [];
                for rho = (n1 + n2) * [0.1, 1, 1e6]      % near-ZF, MMSE, MRT
                    [w1, w2] = mmse_beams(hh{1}, hh{2}, rho);
                    g11 = G(1, w1); g12 = G(1, w2); g21 = G(2, w1); g22 = G(2, w2);
                    for Pc = Pc_grid
                        Pp = 1 - Pc;
                        for qq = q_grid
                            P1 = Pp * qq; P2 = Pp * (1 - qq);
                            Rc = mean(min(log2(1 + Pc * g1c ./ (P1 * g11 + P2 * g12 + 1)), ...
                                          log2(1 + Pc * g2c ./ (P1 * g21 + P2 * g22 + 1))));
                            Rp1 = mean(log2(1 + P1 * g11 ./ (P2 * g12 + xi * Pc * g1c + 1)));
                            Rp2 = mean(log2(1 + P2 * g22 ./ (P1 * g21 + xi * Pc * g2c + 1)));
                            p_rs = [p_rs; Rp2 + Rc, Rp1; Rp2, Rp1 + Rc]; %#ok<AGROW>
                            if Pc == 0, p_sd = [p_sd; Rp2, Rp1]; end %#ok<AGROW>
                            if qq == 1, p_no = [p_no; Rc, Rp1]; end %#ok<AGROW>   % Survivor's private power 0
                        end
                    end
                end
                pts(2:4) = {p_sd, p_no, [p_rs; p_no; p_sd]};
                reg = struct();
                for is = 1:nS
                    x = [pts{is}(:, 1); 0; max(pts{is}(:, 1))];
                    y = [pts{is}(:, 2); max(pts{is}(:, 2)); 0];
                    [hx, hy] = upper_hull(x, y);
                    reg(is).hx = hx; reg(is).hy = hy;
                    S.sumrate(is, iN, iD, iE, iP) = max(hx + hy);
                    S.maxmin(is, iN, iD, iE, iP) = maxmin_on_hull(hx, hy);
                    r1 = interp1(hx, hy, R2t);
                    r1(R2t > max(hx)) = NaN;
                    S.r1_at(is, iN, iD, iE, iP, :) = r1;
                end
                S.region{iN, iD, iE, iP} = reg;
                fprintf('%2d dBm, Nt %d, users %2d deg apart, CSIT error %.2f: max-min rate %s | sum rate %s bit/s/Hz (%s)\n', ...
                    ptx_list(iP), Nt, dth_list(iD), e2, mat2str(round(S.maxmin(:, iN, iD, iE, iP).', 2)), ...
                    mat2str(round(S.sumrate(:, iN, iD, iE, iP).', 2)), strjoin(schemes, ' / '));
            end
        end
    end
    end
    % RSMA's gain over the best other scheme
    S.rsma_gain_maxmin = S.maxmin(4, :, :, :, :) ./ max(S.maxmin(1:3, :, :, :, :), [], 1) - 1;
    S.rsma_gain_sum = S.sumrate(4, :, :, :, :) ./ max(S.sumrate(1:3, :, :, :, :), [], 1) - 1;
    fprintf('RSMA over the best other scheme: max-min rate up to %+.1f %%, sum rate up to %+.1f %%\n', ...
        100 * max(S.rsma_gain_maxmin(:)), 100 * max(S.rsma_gain_sum(:)));
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    save(fullfile(out_dir, 'rsma_miso_study.mat'), '-struct', 'S');
end

function [w1, w2] = mmse_beams(h1, h2, reg)
% Regularised-ZF (MMSE) directions per sample; with one antenna both are 1.
    Nt = size(h1, 1);
    N = size(h1, 2);
    w1 = zeros(Nt, N); w2 = zeros(Nt, N);
    for k = 1:N
        H = [h1(:, k), h2(:, k)];
        W = (H * H' + reg * eye(Nt)) \ H;
        w1(:, k) = W(:, 1) / norm(W(:, 1));
        w2(:, k) = W(:, 2) / norm(W(:, 2));
    end
end

function wc = maxmin_beam(h1, h2)
% Unit beam in span{h1, h2} maximising min(|h1'w|, |h2'w|): the two unit
% directions phase-aligned so both add constructively, mixed by the angle
% that equalises (or, if one user dominates, favours) the two gains.
    u1 = h1 ./ vecnorm(h1, 2, 1); u2 = h2 ./ vecnorm(h2, 2, 1);
    c = sum(conj(u1) .* u2, 1);
    u2 = u2 .* exp(-1i * angle(c));             % |c| now real: constructive for both
    chi = linspace(0, pi / 2, 31).';
    best = -inf(1, size(h1, 2)); wc = u1;
    for x = chi.'
        w = cos(x) * u1 + sin(x) * u2;
        w = w ./ vecnorm(w, 2, 1);
        m = min(abs(sum(conj(h1) .* w, 1)), abs(sum(conj(h2) .* w, 1)));
        better = m > best;
        wc(:, better) = w(:, better);
        best(better) = m(better);
    end
end

function r = maxmin_on_hull(hx, hy)
% Largest r with (r, r) inside the region: where the hull crosses R1 = R2.
    d = hy - hx;
    k = find(d(1:end-1) >= 0 & d(2:end) < 0, 1);
    if isempty(k)
        r = min(hx(end), hy(end));
        return;
    end
    t = d(k) / (d(k) - d(k + 1));
    r = hx(k) + t * (hx(k + 1) - hx(k));
end

function [hx, hy] = upper_hull(x, y)
% Upper concave envelope (as noma_rate_study), sorted by x.
    xy = sortrows([x(:), y(:)], [1, -2]);
    x = xy(:, 1); y = xy(:, 2);
    keep = zeros(numel(x), 1); nk = 0;
    for k = 1:numel(x)
        while nk >= 2
            i1 = keep(nk-1); i2 = keep(nk);
            if (x(i2) - x(i1)) * (y(k) - y(i1)) - (y(i2) - y(i1)) * (x(k) - x(i1)) >= 0
                nk = nk - 1;
            else
                break;
            end
        end
        nk = nk + 1; keep(nk) = k;
    end
    hx = x(keep(1:nk)); hy = y(keep(1:nk));
    [hx, u] = unique(hx, 'last');
    hy = hy(u);
end
