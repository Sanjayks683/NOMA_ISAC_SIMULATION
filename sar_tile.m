function out = sar_tile(cfg, tgt, P_tx_dBm, opts)
% SAR_TILE One coherent interval of the stationary-target mode: simulate the
%   range-compressed echoes of a ground tile over cfg.sar_T_cpi seconds of
%   flight and focus them onto a ground grid by backprojection.
%
%   out = sar_tile(cfg, tgt, P_tx_dBm, opts)
%     tgt - struct with pos (3x1, on the ground) and rcs (m^2); the tile is
%           centred on tgt.pos and aligned with the ground range from the UAV
%     opts (optional):
%       nav_fun - handle @(tp) returning [n_nav x numel(tp)] residual
%                 line-of-sight path errors (m) at slow times tp (s, relative
%                 to the interval centre); replaces the random errors drawn
%                 from cfg.sar_nav_rms_mm (the search mission passes the
%                 projection of its 3D navigation error)
%       subap   - Q > 0 also returns, for the error cases, the beam-output
%                 image split into Q sub-apertures (out.sub), for autofocus
%     out.img - complex images [n_g x n_c x 2 x n_case x 3]:
%           outputs {1: 8-element beam steered at the tile centre (30 dB
%           Chebyshev taper), 2: a single element}; cases {sar_T_cpi(1..end),
%           then the sar_nav_T interval with each sar_nav_rms_mm trajectory
%           error}; components {1: target, 2: clutter at sar_gamma_ref_dB,
%           3: receiver noise}. The images are linear in each component, so
%           any clutter level is sqrt(g)*img(...,2) with g the gamma ratio.
%     out.g, out.c - pixel axes: ground range and cross range from the target (m)
%     out.cross_res - cross-range resolution along the tile's cross axis,
%           lambda*R/(2*v*T*|sin(azimuth)|), per case (m)
%     out.ground_res - ground-range resolution c/(2B)/cos(grazing) (m)
%     out.sub - [n_g*n_c x Q x n_nav x 3] single, sub-aperture images of the
%           error cases (beam output), summing to their full images
%     out.phi_err - [Q x n_nav] phase error the path error puts on each
%           sub-aperture, angle(mean(exp(-j*4*pi*delta/lambda)))
%
%   Signal model, per presummed pulse p and output o (unit noise per
%   resource element): every scatterer at range R(t_p) contributes
%   a*exp(-j*4*pi*R/lambda) times the range point-spread function of the
%   windowed band, psf(r - R) = sum_k w_k exp(j*2*pi*f_k*2*(r - R)/c), and
%   its array response. The target's psf is interpolated from a 9.4 cm grid
%   at its exact range (error < 0.5 %); clutter
%   patches are snapped to a 9.4 cm range grid and convolved with the psf
%   (phase error < 0.09 rad at the band edge). Noise is white per subcarrier
%   and range-compressed the same way, so its correlation across range is
%   exact. The array response uses each scatterer's direction at the
%   interval centre (the UAV moves 3 m; the steering phase changes by < 0.1 rad).
%   Backprojection sums, for every pixel, the profile at the pixel's own
%   range to each pulse position, re-phased by exp(+j*4*pi*R/lambda), with a
%   Taylor 40 dB slow-time taper: exact range migration and Doppler rate.

    if nargin < 4
        opts = struct();
    end
    lambda = cfg.lambda;
    PRF = 1 / (cfg.sar_presum * cfg.T_ofdm);
    T_list = cfg.sar_T_cpi(:).';
    P = 2 * round(max(T_list) * PRF / 2);
    tp = ((0:P-1) - (P - 1) / 2) / PRF;              % centred slow time (s)
    if isfield(opts, 'nav_fun')
        nav_d = opts.nav_fun(tp);                     % [n_nav x P] (m)
        nav = sqrt(mean(nav_d.^2, 2)).';
    else
        nav = cfg.sar_nav_rms_mm(:).' * 1e-3;
        nav_d = zeros(numel(nav), P);
        for in = 1:numel(nav)
            % residual line-of-sight path error: three random slow sways (0.5-5 Hz)
            f = 0.5 + 4.5 * rand(1, 3);
            d = sum(sin(2 * pi * f' * tp + 2 * pi * rand(3, 1)), 1);
            nav_d(in, :) = nav(in) * d / sqrt(mean(d.^2));
        end
    end
    n_nav = numel(nav);
    n_case = numel(T_list) + n_nav;
    Q = 0;
    if isfield(opts, 'subap')
        Q = opts.subap;
    end
    uav = cfg.uav_pos + cfg.uav_velocity * tp;       % [3 x P]
    h = cfg.uav_pos(3);

    % ---- tile geometry ----
    pt = tgt.pos(:);
    er = pt(1:2) - cfg.uav_pos(1:2);
    er = er / norm(er);                               % ground-range direction
    ex = [-er(2); er(1)];                             % cross-range direction
    g = -cfg.sar_tile_m(1)/2 : cfg.sar_pixel_m(1) : cfg.sar_tile_m(1)/2 - cfg.sar_pixel_m(1);
    c = -cfg.sar_tile_m(2)/2 : cfg.sar_pixel_m(2) : cfg.sar_tile_m(2)/2 - cfg.sar_pixel_m(2);
    [Gm, Cm] = ndgrid(g, c);
    px = pt(1) + Gm(:) * er(1) + Cm(:) * ex(1);
    py = pt(2) + Gm(:) * er(2) + Cm(:) * ex(2);
    Npix = numel(px);

    % ---- range grid of the profiles ----
    L = 8192;
    dr = cfg.c / (2 * cfg.delta_f * L);               % 9.37 cm
    Rk = 8;                                           % psf kept to +-8 m (Taylor sidelobes < -45 dB beyond)
    Kh = ceil(Rk / dr);
    Rpix_lo = inf; Rpix_hi = -inf;
    for p = [1, P]
        R = sqrt((px - uav(1, p)).^2 + (py - uav(2, p)).^2 + uav(3, p)^2);
        Rpix_lo = min(Rpix_lo, min(R));
        Rpix_hi = max(Rpix_hi, max(R));
    end
    b_lo = floor(Rpix_lo / dr) - 2;                   % profile rows kept
    b_hi = ceil(Rpix_hi / dr) + 2;
    Lroi = b_hi - b_lo + 1;
    mig = norm(cfg.uav_velocity) * max(T_list) / 2 + 0.5;   % range migration margin (m)
    a_lo = b_lo - Kh - ceil(2 * mig / dr);           % clutter accumulation rows
    a_hi = b_hi + Kh + ceil(2 * mig / dr);
    Lacc = a_hi - a_lo + 1;

    % windowed band and its psf
    kk = cfg.sense_rows - cfg.N_fft/2 - 1;             % subcarrier index, DC = 0
    w = sense_window(cfg, numel(kk));
    w(kk == 0) = 0;                                   % the DC null carries nothing
    Wfull = zeros(L, 1);
    Wfull(mod(kk, L) + 1) = w;
    hfull = L * ifft(Wfull);                          % psf on the grid, circular
    hker = [hfull(1:Kh+1); zeros(0, 1); hfull(end-Kh+1:end)];   % offsets 0..Kh, -Kh..-1
    psf = @(d) interp1((-Kh:Kh).' * dr, [hfull(end-Kh+1:end); hfull(1:Kh+1)], d, 'linear', 0);

    % ---- array outputs: beam at the tile centre, and element 1 ----
    los0 = (pt - cfg.uav_pos) / norm(pt - cfg.uav_pos);
    u_t = dot(los0, cfg.array_axis);
    taper = sense_window(struct('window_type', 'chebwin', 'window_sll_dB', cfg.array_taper_sll_dB), cfg.num_rx);
    wb = taper .* array_steering(cfg, u_t) / norm(taper);
    resp = @(u) [wb' * array_steering(cfg, u); ...                 % beam output
                 exp(1i * 2 * pi * cfg.rx_spacing_wl * (-(cfg.num_rx - 1) / 2) * u(:).')];  % element 1

    % ---- clutter patches at gamma_ref ----
    az_t = atan2d(pt(2) - cfg.uav_pos(2), pt(1) - cfg.uav_pos(1));
    az_v = atan2d(cfg.uav_velocity(2), cfg.uav_velocity(1));
    az_m = 2 * az_v - az_t;                           % left/right mirror about the flight direction
    bands = [az_t - cfg.sar_az_span_deg, az_t + cfg.sar_az_span_deg; az_m - 5, az_m + 5];
    if bands(2, 1) <= bands(1, 2) && bands(2, 2) >= bands(1, 1)
        bands = [min(bands(:, 1)), max(bands(:, 2))];  % overlapping: one band
    end
    % patches whose range stays inside the accumulation grid over the whole
    % interval (migration <= v*T/2)
    r_lines = ((a_lo * dr + mig):cfg.sar_patch_m(1):(a_hi * dr - mig)).';
    r_lines = r_lines(r_lines > h + 0.5);
    xs = cell(numel(r_lines), 1); ys = xs; ar = xs; Rs = xs; azs = xs;
    for i = 1:numel(r_lines)
        rho = sqrt(r_lines(i)^2 - h^2);
        dphi = rad2deg(cfg.sar_patch_m(2) / rho);
        az = [];
        for bnd = 1:size(bands, 1)
            az = [az, bands(bnd, 1):dphi:bands(bnd, 2)]; %#ok<AGROW>
        end
        xs{i} = cfg.uav_pos(1) + rho * cosd(az);
        ys{i} = cfg.uav_pos(2) + rho * sind(az);
        ar{i} = r_lines(i) * cfg.sar_patch_m(1) * deg2rad(dphi) * ones(size(az));   % R*dr*dphi
        Rs{i} = r_lines(i) * ones(size(az));
        azs{i} = az;
    end
    xc = [xs{:}].'; yc = [ys{:}].'; area = [ar{:}].'; R0 = [Rs{:}].'; azc = [azs{:}].';
    dep = asind(h ./ R0);
    sigma = 10^(cfg.sar_gamma_ref_dB / 10) * (h ./ R0) .* area;
    snr = radar_snr(cfg, R0, sigma, P_tx_dBm) .* sector_gain(cfg, azc, dep, 'tx') .* sector_gain(cfg, azc, dep, 'rx');
    Np = numel(xc);
    amp = sqrt(snr * cfg.sar_presum / 2) .* (randn(Np, 1) + 1i * randn(Np, 1));
    u_c = ((xc - cfg.uav_pos(1)) * cfg.array_axis(1) + (yc - cfg.uav_pos(2)) * cfg.array_axis(2)) ./ R0;
    Rc_resp = resp(u_c).';                            % [Np x 2]

    % accumulate clutter phasors on the fine range grid, pulse by pulse (in
    % chunks of chunk_p pulses; Q stays the requested sub-aperture count)
    Cacc = zeros(Lacc, P, 2);
    chunk_p = 32;
    for p0 = 1:chunk_p:P
        q = p0:min(p0 + chunk_p - 1, P);
        Rq = sqrt((xc - uav(1, q)).^2 + (yc - uav(2, q)).^2 + uav(3, q).^2);   % [Np x nq]
        ph = amp .* exp(-1i * 4 * pi * Rq / lambda);
        b = min(max(round(Rq / dr) - a_lo + 1, 1), Lacc) + Lacc * (0:numel(q)-1);
        for o = 1:2
            Cacc(:, q, o) = reshape(full(sparse(b(:), 1, reshape(ph .* Rc_resp(:, o), [], 1), Lacc * numel(q), 1)), Lacc, numel(q));
        end
    end
    % range compression = convolution with the psf; keep the profile rows
    Nc = 2^nextpow2(Lacc + 2 * Kh + 1);
    Hk = fft([hker(1:Kh+1); zeros(Nc - 2*Kh - 1, 1); hker(Kh+2:end)]);
    prof_c = ifft(fft(Cacc, Nc, 1) .* Hk, [], 1);
    prof_c = prof_c((b_lo - a_lo + 1):(b_hi - a_lo + 1), :, :);

    % ---- target ----
    R_t = sqrt(sum((pt - uav).^2, 1));                % [1 x P]
    A = 0;
    if tgt.rcs > 0
        A = sqrt(radar_snr(cfg, norm(pt - cfg.uav_pos), tgt.rcs, P_tx_dBm) * cfg.sar_presum);
    end
    r_b = (b_lo:b_hi).' * dr;
    prof_1 = A * psf(r_b - R_t) .* exp(-1i * 4 * pi * R_t / lambda);    % [Lroi x P]
    prof_t = prof_1 .* reshape(resp(u_t), 1, 1, 2);

    % ---- noise, range-compressed exactly like the signal ----
    prof_n = zeros(Lroi, P, 2);
    kidx = mod(kk, L) + 1;
    rows = mod((b_lo:b_hi).', L) + 1;
    cols_per_block = 256;
    Nall = zeros(L, cols_per_block);
    for c0 = 1:cols_per_block:2*P
        cc = c0:min(c0 + cols_per_block - 1, 2*P);
        Nall(:) = 0;
        Nall(kidx, 1:numel(cc)) = w .* (randn(numel(kk), numel(cc)) + 1i * randn(numel(kk), numel(cc))) / sqrt(2);
        prof = L * ifft(Nall(:, 1:numel(cc)));
        [pp, oo] = ind2sub([P, 2], cc);
        for j = 1:numel(cc)
            prof_n(:, pp(j), oo(j)) = prof(rows, j);
        end
    end

    % ---- slow-time weights per case ----
    Wc = zeros(P, n_case);
    cross_res = zeros(1, n_case);
    vn = norm(cfg.uav_velocity);
    % Cross-range resolution on the ground: a step dc along the horizontal
    % cross-range axis changes the Doppler by (2v/lambda)*(v_hat . e_x)*dc/R,
    % so only the horizontal component |v_hat . e_x| = |sin(azimuth)| counts,
    % not the full 3D squint. The Doppler gradient also has a ground-range
    % component, so the resolution cell is tilted relative to the tile axes.
    sin_sq = abs(dot(cfg.uav_velocity(1:2) / vn, ex));
    for iT = 1:numel(T_list)
        on = abs(tp) <= T_list(iT) / 2;
        Wc(on, iT) = sense_window(cfg, nnz(on));
        cross_res(iT) = lambda * norm(pt - cfg.uav_pos) / (2 * vn * T_list(iT) * sin_sq);
    end
    iTn = find(abs(T_list - cfg.sar_nav_T) < 1e-9, 1);
    for in = 1:n_nav
        Wc(:, numel(T_list) + in) = Wc(:, iTn) .* exp(-1i * 4 * pi * nav_d(in, :).' / lambda);
        cross_res(numel(T_list) + in) = cross_res(iTn);
    end
    % sub-aperture of each pulse inside the error-case interval (0 = outside)
    qp = zeros(P, 1);
    phi_err = zeros(Q, n_nav);
    if Q > 0
        on = find(abs(tp) <= cfg.sar_nav_T / 2);
        qp(on) = min(floor((0:numel(on)-1) * Q / numel(on)) + 1, Q);
        for q = 1:Q
            pq = qp == q;
            phi_err(q, :) = angle(mean(exp(-1i * 4 * pi * nav_d(:, pq) / lambda), 2)).';
        end
    end

    % ---- backprojection ----
    % Pulses in blocks of 64: each pulse's interpolated, re-phased profile
    % values fill one column of V, and every case (and sub-aperture) is then
    % a matrix product V * weights, which BLAS does far faster than a
    % per-pulse update of every case.
    img = zeros(Npix, 2, n_case, 3);
    comps = {prof_t, prof_c, prof_n};
    if Q > 0
        Wsub = zeros(P, Q * n_nav);        % pulse -> (sub-aperture, error case)
        for in = 1:n_nav
            on = qp > 0;
            Wsub(sub2ind(size(Wsub), find(on), (in - 1) * Q + qp(on))) = Wc(on, numel(T_list) + in);
        end
        sub = zeros(Npix, Q * n_nav, 3);
    end
    blk = 64;
    for p0 = 1:blk:P
        pp = p0:min(p0 + blk - 1, P);
        V = zeros(Npix, numel(pp), 2, 3);
        for j = 1:numel(pp)
            p = pp(j);
            R = sqrt((px - uav(1, p)).^2 + (py - uav(2, p)).^2 + uav(3, p)^2);
            pos = R / dr - b_lo + 1;
            i0 = floor(pos);
            f = pos - i0;
            ph = exp(1i * 4 * pi * R / lambda);
            for k = 1:3
                Pk = comps{k};
                V(:, j, :, k) = reshape((reshape(Pk(i0, p, :), Npix, 2) .* (1 - f) + ...
                    reshape(Pk(i0 + 1, p, :), Npix, 2) .* f) .* ph, Npix, 1, 2);
            end
        end
        for k = 1:3
            for o2 = 1:2
                img(:, o2, :, k) = img(:, o2, :, k) + reshape(V(:, :, o2, k) * Wc(pp, :), Npix, 1, n_case);
            end
            if Q > 0
                sub(:, :, k) = sub(:, :, k) + V(:, :, 1, k) * Wsub(pp, :);
            end
        end
    end
    if Q > 0
        sub = reshape(sub, Npix, Q, n_nav, 3);
    end
    out.img = reshape(img, numel(g), numel(c), 2, n_case, 3);
    out.g = g;
    out.c = c;
    out.cross_res = cross_res;
    out.ground_res = cfg.c / (2 * numel(kk) * cfg.delta_f) / cosd(asind(h / norm(pt - cfg.uav_pos)));
    out.T_list = T_list;
    out.nav_rms = nav;
    out.num_patches = Np;
    if Q > 0
        out.sub = single(sub);
        out.phi_err = phi_err;
    end
end
