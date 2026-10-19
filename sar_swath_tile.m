function out = sar_swath_tile(cfg, T, P_tx_dBm)
% SAR_SWATH_TILE One slice of whole-swath imaging on a side-looking pass:
%   simulate the range-compressed echoes of every scatterer that can reach a
%   rectangular ground slice (the full swath in ground range, a few tens of
%   metres along track) over one coherent interval, and focus them by
%   backprojection.
%
%   out = sar_swath_tile(cfg, T, P_tx_dBm)
%     cfg - configuration with the pass geometry set: uav_pos (the nominal
%           position at the interval centre), uav_velocity, sector_center_deg,
%           array_axis
%     T   - struct:
%       x, y     pixel axes (m): x along track [1 x nc], y ground range [ng x 1]
%       targets  struct array with pos (3x1, on the ground) and rcs (m^2); every
%                target that can reach the slice (echoes are simulated for all)
%       dpos     handle @(tp) returning the navigation error, true minus
%                believed UAV position [3 x numel(tp)] (m), at slow times tp
%                (s, relative to the interval centre)
%       Q        sub-apertures of the believed-trajectory image (autofocus)
%       margin_m clutter is simulated along track over the slice +- margin_m
%       texture  optional struct with x, y, tau: a ground texture (mean 1)
%                multiplying the clutter reflectivity, for K-distributed clutter
%       scatterers optional struct array with pos and rcs: discrete strong
%                scatterers of the ground (metal, corner-like rubble), imaged
%                as a fourth component so that they can be left out
%       z        optional height (m) of the plane the image is formed on;
%                0 (flat ground) by default
%     out.ideal - [ng x nc x K] single: focused with the true trajectory
%                 (ideal navigation); components {1: targets, 2: clutter at
%                 cfg.sar_gamma_ref_dB, 3: receiver noise, 4: scatterers, if
%                 given}
%     out.sub   - [ng*nc x Q x K] single: focused with the believed trajectory,
%                 split into Q sub-apertures that sum to the full image
%     out.tp, out.qp - slow time of each pulse and its sub-aperture
%     out.num_patches, out.cross_res (at the slice's near and far edges)
%
%   Unlike sar_tile, the navigation error is simulated physically: the
%   echoes come from the true trajectory (believed + dpos), so each scatterer
%   sees its own line-of-sight projection of the error, and the processor
%   focuses with either trajectory. The images are linear in each component.
%   The mirror side of the flight track is not simulated: it lies in the
%   back lobe of the side-looking sector, 40 dB down two-way.
%   Everything else (range grid, psf, noise, array beam steered at the slice
%   centre, clutter patches of cfg.sar_patch_m, constant gamma) is as in
%   sar_tile.

    lambda = cfg.lambda;
    PRF = 1 / (cfg.sar_presum * cfg.T_ofdm);
    P = 2 * round(cfg.sar_nav_T * PRF / 2);
    tp = ((0:P-1) - (P - 1) / 2) / PRF;
    u_nom = cfg.uav_pos + cfg.uav_velocity * tp;     % believed trajectory [3 x P]
    u_tru = u_nom + T.dpos(tp);                      % true trajectory
    h = cfg.uav_pos(3);
    Q = T.Q;

    pz = 0;
    if isfield(T, 'z') && ~isempty(T.z), pz = T.z; end
    has_s = isfield(T, 'scatterers') && ~isempty(T.scatterers);
    nk = 3 + has_s;
    x = T.x(:).'; y = T.y(:);
    ng = numel(y); nc = numel(x);
    [Ym, Xm] = ndgrid(y, x);
    px = Xm(:); py = Ym(:);
    Npix = numel(px);

    % ---- range grid of the profiles ----
    L = 8192;
    dr = cfg.c / (2 * cfg.delta_f * L);
    Kh = ceil(8 / dr);                               % psf kept to +-8 m
    R_lo = inf; R_hi = -inf;
    for p = [1, P]
        for U = {u_nom(:, p), u_tru(:, p)}
            u = U{1};
            R = sqrt((px - u(1)).^2 + (py - u(2)).^2 + (u(3) - pz)^2);
            R_lo = min(R_lo, min(R)); R_hi = max(R_hi, max(R));
        end
    end
    b_lo = floor(R_lo / dr) - 2;
    b_hi = ceil(R_hi / dr) + 2;
    Lroi = b_hi - b_lo + 1;
    mig = norm(cfg.uav_velocity) * cfg.sar_nav_T / 2 + 0.5;
    a_lo = b_lo - Kh - ceil(2 * mig / dr);
    a_hi = b_hi + Kh + ceil(2 * mig / dr);
    Lacc = a_hi - a_lo + 1;

    kk = cfg.sense_rows - cfg.N_fft/2 - 1;
    w = sense_window(cfg, numel(kk));
    w(kk == 0) = 0;
    Wfull = zeros(L, 1);
    Wfull(mod(kk, L) + 1) = w;
    hfull = L * ifft(Wfull);
    hker = [hfull(1:Kh+1); hfull(end-Kh+1:end)];
    psf = @(d) interp1((-Kh:Kh).' * dr, [hfull(end-Kh+1:end); hfull(1:Kh+1)], d, 'linear', 0);

    % ---- beam steered at the slice centre ----
    ctr = [mean(x); mean(y); 0];
    u_ctr = dot((ctr - cfg.uav_pos) / norm(ctr - cfg.uav_pos), cfg.array_axis);
    taper = sense_window(struct('window_type', 'chebwin', 'window_sll_dB', cfg.array_taper_sll_dB), cfg.num_rx);
    wb = taper .* array_steering(cfg, u_ctr) / norm(taper);
    resp = @(u) (wb' * array_steering(cfg, u(:).')).';

    % ---- clutter patches on range lines, over the slice +- margin along track ----
    r_lines = ((a_lo * dr + mig):cfg.sar_patch_m(1):(a_hi * dr - mig)).';
    r_lines = r_lines(r_lines > h + 0.5);
    dx_lo = min(x) - T.margin_m - cfg.uav_pos(1);
    dx_hi = max(x) + T.margin_m - cfg.uav_pos(1);
    xs = cell(numel(r_lines), 1); ys = xs; ar = xs; Rs = xs;
    for i = 1:numel(r_lines)
        rho = sqrt(r_lines(i)^2 - h^2);
        dphi = cfg.sar_patch_m(2) / rho;                            % rad
        az = acos(min(dx_hi / rho, 1)):dphi:acos(max(dx_lo / rho, -1));   % the +y side
        xs{i} = cfg.uav_pos(1) + rho * cos(az);
        ys{i} = cfg.uav_pos(2) + rho * sin(az);
        ar{i} = r_lines(i) * cfg.sar_patch_m(1) * dphi * ones(size(az));
        Rs{i} = r_lines(i) * ones(size(az));
    end
    xc = [xs{:}].'; yc = [ys{:}].'; area = [ar{:}].'; R0 = [Rs{:}].';
    azc = atan2d(yc - cfg.uav_pos(2), xc - cfg.uav_pos(1));
    dep = asind(h ./ R0);
    sigma = 10^(cfg.sar_gamma_ref_dB / 10) * (h ./ R0) .* area;
    if isfield(T, 'texture') && ~isempty(T.texture)
        % K-distributed clutter: each patch carries the texture of the ground
        % under it (mean 1), fixed to the ground and so shared by every pass
        sigma = sigma .* interp2(T.texture.x, T.texture.y, T.texture.tau, xc, yc, 'linear', 1);
    end
    snr = radar_snr(cfg, R0, sigma, P_tx_dBm) .* sector_gain(cfg, azc, dep, 'tx') .* sector_gain(cfg, azc, dep, 'rx');
    Np = numel(xc);
    u_c = ((xc - cfg.uav_pos(1)) * cfg.array_axis(1) + (yc - cfg.uav_pos(2)) * cfg.array_axis(2)) ./ R0;
    amp = sqrt(snr * cfg.sar_presum / 2) .* (randn(Np, 1) + 1i * randn(Np, 1)) .* resp(u_c);

    Cacc = zeros(Lacc, P);
    chunk = 32;
    for p0 = 1:chunk:P
        q = p0:min(p0 + chunk - 1, P);
        Rq = sqrt((xc - u_tru(1, q)).^2 + (yc - u_tru(2, q)).^2 + u_tru(3, q).^2);
        b = min(max(round(Rq / dr) - a_lo + 1, 1), Lacc) + Lacc * (0:numel(q)-1);
        Cacc(:, q) = reshape(accumarray(b(:), reshape(amp .* exp(-1i * 4 * pi * Rq / lambda), [], 1), ...
            [Lacc * numel(q), 1]), Lacc, numel(q));
    end
    Nc = 2^nextpow2(Lacc + 2 * Kh + 1);
    Hk = fft([hker(1:Kh+1); zeros(Nc - 2*Kh - 1, 1); hker(Kh+2:end)]);
    prof_c = ifft(fft(Cacc, Nc, 1) .* Hk, [], 1);
    prof_c = prof_c((b_lo - a_lo + 1):(b_hi - a_lo + 1), :);
    clear Cacc

    % ---- targets (true trajectory), and the discrete scatterers ----
    r_b = (b_lo:b_hi).' * dr;
    prof_t = point_profiles(T.targets, 1);
    if has_s
        prof_s = point_profiles(T.scatterers, exp(2i * pi * rand(1, numel(T.scatterers))));
    end
    function pr = point_profiles(pts, ph)
        pr = zeros(Lroi, P);
        if isscalar(ph), ph = ph * ones(1, numel(pts)); end
        for it = 1:numel(pts)
            pt = pts(it).pos(:);
            R_t = sqrt(sum((pt - u_tru).^2, 1));
            R0t = norm(pt - cfg.uav_pos);
            az_t = atan2d(pt(2) - cfg.uav_pos(2), pt(1) - cfg.uav_pos(1));
            dep_t = asind(h / R0t);
            A = sqrt(radar_snr(cfg, R0t, pts(it).rcs, P_tx_dBm) * cfg.sar_presum * ...
                sector_gain(cfg, az_t, dep_t, 'tx') * sector_gain(cfg, az_t, dep_t, 'rx'));
            u_t = dot((pt - cfg.uav_pos) / R0t, cfg.array_axis);
            pr = pr + (A * ph(it) * resp(u_t)) * psf(r_b - R_t) .* exp(-1i * 4 * pi * R_t / lambda);
        end
    end

    % ---- noise, range-compressed like the signal ----
    prof_n = zeros(Lroi, P);
    kidx = mod(kk, L) + 1;
    rows = mod((b_lo:b_hi).', L) + 1;
    blkn = 256;
    for c0 = 1:blkn:P
        cc = c0:min(c0 + blkn - 1, P);
        Nall = zeros(L, numel(cc));
        Nall(kidx, :) = w .* (randn(numel(kk), numel(cc)) + 1i * randn(numel(kk), numel(cc))) / sqrt(2);
        prof = L * ifft(Nall);
        prof_n(:, cc) = prof(rows, :);
    end

    % ---- backprojection: true trajectory (ideal image) and believed (sub-apertures) ----
    % The profile envelope is sampled once, at the believed range: the sway
    % moves it by < 1 cm, 1/170 of the range resolution. The carrier phase,
    % which the sway does change (4*pi*delta/lambda), uses each trajectory's
    % exact range.
    wt = sense_window(cfg, P);                       % slow-time taper
    qp = min(floor((0:P-1).' * Q / P) + 1, Q);
    ideal = zeros(Npix, nk);
    sub = zeros(Npix, Q, nk, 'single');
    acc = zeros(Npix, nk);
    for p = 1:P
        col3 = [prof_t(:, p), prof_c(:, p), prof_n(:, p)];
        if has_s, col3 = [col3, prof_s(:, p)]; end %#ok<AGROW>
        un = u_nom(:, p); ut = u_tru(:, p);
        R_n = sqrt((px - un(1)).^2 + (py - un(2)).^2 + (un(3) - pz)^2);
        R_t = sqrt((px - ut(1)).^2 + (py - ut(2)).^2 + (ut(3) - pz)^2);
        pos = R_n / dr - b_lo + 1;
        i0 = floor(pos);
        f = pos - i0;
        g = col3(i0, :) .* (1 - f) + col3(i0 + 1, :) .* f;           % [Npix x nk]
        ideal = ideal + g .* (wt(p) * exp(1i * 4 * pi * R_t / lambda));
        acc = acc + g .* (wt(p) * exp(1i * 4 * pi * R_n / lambda));
        if p == P || qp(p + 1) ~= qp(p)
            sub(:, qp(p), :) = single(reshape(acc, Npix, 1, nk));
            acc(:) = 0;
        end
    end
    out.ideal = single(reshape(ideal, ng, nc, nk));
    out.sub = sub;
    out.tp = tp;
    out.qp = qp;
    out.num_patches = Np;
    vn = norm(cfg.uav_velocity);
    Rn = hypot(min(y) - cfg.uav_pos(2), h); Rf = hypot(max(y) - cfg.uav_pos(2), h);
    out.cross_res = lambda * [Rn, Rf] / (2 * vn * cfg.sar_nav_T);
end
