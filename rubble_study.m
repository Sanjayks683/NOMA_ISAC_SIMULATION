function rubble_study(part, varargin)
% RUBBLE_STUDY Small debris in spiky rubble clutter, elevated targets, and
%   absolute position under UAV sway.
%
%   rubble_study('run', w, W) - worker w of W: simulate its share of the
%                               slices (slices already on disk are skipped)
%   rubble_study('dry')       - one slice per integration time, analysed
%   rubble_study('analyze')   - thresholds, P_d, false alarms and position
%                               errors; results/rubble_study.mat
%   rubble_study('terrain')   - targets on rubble heaps imaged as if on flat
%                               ground and on their true height;
%                               results/rubble_terrain.mat
%   rubble_study('plot')      - figure (plot_studies('rubble'))
%
%   Every slice is one 20 m along-track piece of a side-looking pass, imaged
%   over the whole swath (82-169 m ground range, 5 m more on either side)
%   from the UAV abeam of it, exactly as in strip_mission: K-distributed
%   clutter (texture shape 2, correlation length 3 m) at gamma = -15 dB,
%   3 mm RMS of residual 3D sway, sar_swath_tile. Each slice holds two
%   pieces of debris (0.3 m^2) and two survivors (1 m^2), about 22 m apart
%   in range, so that the CFAR windows never overlap.
%   Every slice is imaged twice, once from 0.2 s of flight (the mission) and
%   once from 0.4 s, with pixels and clutter patches halved along track for
%   the finer cross-range resolution. Scene, texture and sway are the same
%   for both. The slices also carry discrete strong scatterers (metal,
%   corner-like rubble): R.scat_density per km^2 with log-normal RCS
%   (median R.scat_med_dBsm, spread R.scat_sigma_dB). sar_swath_tile images
%   them as a separate component, so every result is obtained with and
%   without them from the same simulation.
%   Detectors, applied to the image with ideal navigation and, with the
%   3 mm sway, inside the cued-autofocus chain of strip_mission (prescreen,
%   refocus a window around each candidate, re-test):
%     1 CA         - the mission's cell-averaging CFAR: guard 3.25 m x 0.6 m,
%                    training 2 m x 0.8 m beyond it
%     2 CA, small  - the same with the window sized to the debris and to the
%                    texture: guard 1.5 m x 0.3 m, training 1.5 m x 0.6 m, so
%                    that the reference cells lie within one correlation
%                    length of the cell under test
%     3 CA + VI    - texture-adaptive: the CA statistic divided by a
%                    threshold factor that depends on the variability index
%                    of the training cells (VI = var/mean^2 - 1, 1 for pure
%                    speckle). The factor is the statistic's 1e-3 quantile
%                    within each VI bin, measured on target-free images, so
%                    that heterogeneous rubble gets a higher threshold and
%                    homogeneous ground a lower one (in the spirit of the
%                    VI-CFAR of Smith and Varshney, IEEE TAES 2000)
%     4 oracle     - the pixel divided by its true mean clutter power
%                    (texture x the row's clutter level + noise): the bound
%                    on what any texture estimate can give
%   Thresholds: R.fa_km2 false alarms per km^2 on target-free images put
%   through the same chain (two-fold: calibrated on the odd slices and
%   applied to the even ones, and vice versa). Detector 3's VI scaling is
%   fitted inside each fold too. With cued autofocus, the practical
%   detectors (1-3) are prescreened only on their own observable statistics;
%   the oracle (4) has its own candidates (cued_chain). Crossings within one
%   association gate (1.5 m x 3 m) of a stronger one count once, as the
%   sidelobes of one scatterer.
%   Position: for each survivor and piece of debris found with cued
%   autofocus, the window is refocused again with velocity aiding: the
%   linear part of the phase error, which sharpness cannot see, is replaced
%   by the one a velocity error of sigma_v (per axis) leaves, for sigma_v
%   in R.sigma_v. As an alternative, a reference reflector at mid-swath in
%   the same slice gives the linear phase at its own line of sight.

    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    raw_dir = fullfile(tempdir, 'noma_isac_rubble');
    switch part
        case 'run'
            run_worker(varargin{1}, varargin{2}, raw_dir);
        case 'dry'
            dry_dir = fullfile(tempdir, 'noma_isac_rubble_dry');
            if ~exist(dry_dir, 'dir'), mkdir(dry_dir); end
            rehash toolboxreset;
            R = rubble_setup();
            cache_fp = cache_fingerprint(R, 'rubble_study');
            for iT = 1:numel(R.T)
                for s = 1:2
                    f = slice_file(dry_dir, iT, s);
                    if ~cache_matches(f, cache_fp), simulate_slice(R, iT, s, f, cache_fp); end
                end
            end
            analyze(out_dir, dry_dir, true);
        case 'analyze'
            analyze(out_dir, raw_dir, false);
        case 'terrain'
            terrain(out_dir);
        case 'plot'
            plot_studies('rubble');
    end
end

function R = rubble_setup()
    cfg = parameters_config();
    R.cfg = cfg;
    R.h = cfg.uav_pos(3);
    dep = cfg.sector_center_deg(2) + [1, -1] * cfg.sector_beamwidth_deg(2) / 2;
    rho = R.h ./ tand(dep);
    R.near = rho(1); R.far = rho(2);
    R.v = norm(cfg.uav_velocity);
    R.y_lo = R.near - 5; R.y_hi = R.far + 5;
    R.slice = 20; R.overlap = 2; R.margin = 15;
    R.T = [0.2, 0.4];                            % integration times (s)
    R.px = {[0.25, 0.1], [0.25, 0.05]};          % pixel spacing per T (m)
    R.patch = {[0.5, 0.15], [0.5, 0.06]};        % clutter patch spacing per T (m)
    R.NS = 120;                                  % slices
    R.gamma_dB = -15;
    R.K_nu = 2; R.K_corr_m = 3;
    R.sway_m = 3e-3;
    R.scat_density = 1000;                       % per km^2
    R.scat_med_dBsm = -10; R.scat_sigma_dB = 6;
    R.guard_m = {[3.25, 0.6], [1.5, 0.3]};       % CFAR windows: mission, small
    R.train_m = {[2.0, 0.8], [1.5, 0.6]};
    R.pre_dB = 9;                                % cued autofocus: prescreen
    R.pad_m = [1.0, 0.6];                        % ... re-test box half-size
    R.gate = [1.5, 3];                           % association (ground range, along track)
    R.fa_km2 = 10;
    R.sigma_v = [0, 0.005, 0.01, 0.02, 0.05];    % velocity-aiding error per axis (m/s)
    R.vi_edges = [0, logspace(-1, log10(50), 30), Inf];
    R.r_edges = [-Inf, 0:0.25:45, Inf];          % CA statistic (dB)
    R.dets = {'CA (mission)', 'CA, texture-scale window', 'CA + variability index', 'oracle texture'};
    R.Q = cfg.sar_af_subap;
    R.order = cfg.sar_af_order;
end

function f = slice_file(raw_dir, iT, s)
    f = fullfile(raw_dir, sprintf('rubble_T%d_s%03d.mat', iT, s));
end

function run_worker(w, W, raw_dir)
    if ~exist(raw_dir, 'dir'), mkdir(raw_dir); end
    rehash toolboxreset;
    maxNumCompThreads(1);
    R = rubble_setup();
    cache_fp = cache_fingerprint(R, 'rubble_study');
    [ss, tt] = ndgrid(1:R.NS, numel(R.T):-1:1);       % the slow 0.4 s slices first
    jobs = [tt(:), ss(:)];
    t_all = tic;
    for j = w:W:size(jobs, 1)
        f = slice_file(raw_dir, jobs(j, 1), jobs(j, 2));
        [ok, why] = cache_matches(f, cache_fp);
        if ok, continue; end
        if exist(f, 'file')
            fprintf('slice %s is stale (%s): simulating it again\n', f, why);
        end
        simulate_slice(R, jobs(j, 1), jobs(j, 2), f, cache_fp);
        fprintf('worker %d: %.1f min so far\n', w, toc(t_all) / 60);
    end
    fprintf('worker %d of %d complete (%.1f min).\n', w, W, toc(t_all) / 60);
end

% ------------------------------------------------------------------ one slice

function [targets, scat, tex, nav, t0, zv] = make_slice_scene(R, s)
% The same scene, texture and sway for every integration time.
    st = rng;
    rng(7000 + s);
    cls = {'Debris', 'Debris', 'Survivor', 'Survivor'};
    cls = cls(randperm(4));
    rcs = struct('Survivor', 1, 'Debris', 0.3);
    targets = struct('cls', {}, 'pos', {}, 'rcs', {});
    for i = 1:4
        y = R.near + 8 + 22 * (i - 1) + 6 * (rand - 0.5);
        x = 14 * (rand - 0.5);
        targets(i) = struct('cls', cls{i}, 'pos', [x; y; 0], 'rcs', rcs.(cls{i}));
    end
    % discrete scatterers over everything that can reach the slice
    xr = [-1, 1] * (R.slice / 2 + R.overlap + R.margin);
    yr = [R.y_lo - 12, R.y_hi + 12];
    n = poissrnd_local(R.scat_density * diff(xr) * diff(yr) / 1e6);
    scat = struct('pos', {}, 'rcs', {});
    for i = 1:n
        scat(i) = struct('pos', [xr(1) + diff(xr) * rand; yr(1) + diff(yr) * rand; 0], ...
            'rcs', 10^((R.scat_med_dBsm + R.scat_sigma_dB * randn) / 10));
    end
    % residual sway (as strip_mission: six sinusoids per axis, 0.3-5 Hz)
    fr = 0.3 + 4.7 * rand(3, 6);
    ph = 2 * pi * rand(3, 6);
    a = R.sway_m * sqrt(2 / 6);
    nav = @(t) a * [sum(sin(2 * pi * fr(1, :).' * t(:).' + ph(1, :).'), 1); ...
                    sum(sin(2 * pi * fr(2, :).' * t(:).' + ph(2, :).'), 1); ...
                    sum(sin(2 * pi * fr(3, :).' * t(:).' + ph(3, :).'), 1)];
    t0 = 100 * rand;
    zv = randn(3, 1);                            % direction of the velocity-aiding error
    % ground texture (as strip_mission's make_texture)
    d = 0.5;
    tex.x = -40:d:40;
    tex.y = ((R.y_lo - 30):d:(R.y_hi + 30)).';
    k = -ceil(2 * R.K_corr_m / d):ceil(2 * R.K_corr_m / d);
    hk = exp(-2 * (k * d).^2 / R.K_corr_m^2);
    g = conv2(hk, hk, randn(numel(tex.y), numel(tex.x)), 'same');
    g = g / std(g(:));
    tex.tau = gammaincinv(0.5 * erfc(-g / sqrt(2)), R.K_nu) / R.K_nu;
    rng(st);
end

function n = poissrnd_local(lam)
    n = 0; p = exp(-lam); F = p; u = rand;
    while u > F
        n = n + 1; p = p * lam / n; F = F + p;
    end
end

function W = windows(R, px)
% CFAR windows in pixels for this pixel spacing.
    for k = 1:2
        W.guard{k} = round(R.guard_m{k} ./ px);
        W.train{k} = round(R.train_m{k} ./ px);
    end
    W.Rt = W.guard{1} + W.train{1};
    W.pad = round(R.pad_m ./ px);
end

function D = det_maps(P, W, nrm)
% The four detectors' statistics over an intensity image.
    m1 = ca_image(P, W.guard{1}, W.train{1});
    m2 = ca_image(P.^2, W.guard{1}, W.train{1});
    D.r1 = P ./ m1;
    D.vi = m2 ./ m1.^2 - 1;
    D.r2 = P ./ ca_image(P, W.guard{2}, W.train{2});
    D.r4 = P ./ nrm;
    D.r4(isnan(D.r1)) = NaN;
end

function simulate_slice(R, iT, s, fname, cache_fp)
    t_start = tic;
    cfg = R.cfg;
    T_int = R.T(iT); px = R.px{iT};
    cfg.sar_T_cpi = T_int; cfg.sar_nav_T = T_int;
    cfg.sar_pixel_m = px; cfg.sar_patch_m = R.patch{iT};
    W = windows(R, px);
    [targets, scat, tex, nav, t0, zv] = make_slice_scene(R, s);
    c = cfg;
    c.uav_pos = [0; 0; R.h];
    c.uav_velocity = [R.v; 0; 0];
    c.sector_center_deg = [90, cfg.sector_center_deg(2)];
    c.array_axis = [-1; 0; 0];
    c.array_boresight = [0; 1; 0];
    xe = (-R.slice / 2 - R.overlap):px(2):(R.slice / 2 + R.overlap - px(2) / 2);
    kc = find(xe >= -R.slice / 2 & xe < R.slice / 2);
    yg = (R.y_lo:px(1):R.y_hi).';
    ng = numel(yg); nce = numel(xe);
    Tt = struct('x', xe, 'y', yg, 'Q', R.Q, 'margin_m', R.margin, 'texture', tex);
    Tt.targets = rmfield(targets, 'cls');
    Tt.scatterers = scat;
    Tt.dpos = @(tp) nav(t0 + tp);
    rng(9000 + s);
    o = sar_swath_tile(c, Tt, cfg.P_tx_dBm);
    t_sim = toc(t_start);
    gr = 10^((R.gamma_dB - cfg.sar_gamma_ref_dB) / 10);
    tau = interp2(tex.x, tex.y, tex.tau, xe, yg, 'linear', 1);
    c_row = mean(abs(double(o.ideal(:, :, 2))).^2, 2) ./ mean(tau, 2) * gr;
    n_row = mean(abs(double(o.ideal(:, :, 3))).^2, 2);
    nrm = c_row .* tau + n_row;                  % true mean clutter + noise power per pixel
    tested = false(ng, nce);
    tested((1 + W.Rt(1)):(ng - W.Rt(1)), kc) = true;
    area_km2 = nnz(tested) * prod(px) / 1e6;
    % data sets: {targets + clutter, clutter only} x {without, with scatterers}
    wts = [1 0 1 0; 0 0 1 1];                     % [targets; scatterers] per data set
    dnames = {'full', 'free', 'full+scat', 'free+scat'};
    Id = o.ideal;
    Sub = reshape(o.sub, ng, nce, R.Q, size(Id, 3));
    if size(Id, 3) == 3                          % no scatterers drawn
        Id(:, :, 4) = 0; Sub(:, :, :, 4) = 0;
    end
    tp = o.tp; qp = o.qp;
    dp = Tt.dpos(tp);
    tq = accumarray(qp, tp(:), [R.Q, 1]) ./ accumarray(qp, 1, [R.Q, 1]);
    Al = [ones(R.Q, 1), linspace(-1, 1, R.Q).'];
    detr = @(v) v - Al * (Al \ v);
    perr_at = @(p) arrayfun(@(q) angle(mean(exp(1i * 4 * pi * (((p - c.uav_pos) / norm(p - c.uav_pos)).' * ...
        dp(:, qp == q)) / cfg.lambda))), (1:R.Q).');
    ref = [0; (R.near + R.far) / 2; 0];
    perr_ref = unwrap(perr_at(ref));
    lin_ref = perr_ref - detr(perr_ref);
    Tpos = [targets.pos];
    ideal = cell(1, 4); cued = cell(1, 4); hist_vi = cell(1, 4);
    for d = 1:4
        % ideal navigation: candidates of every detector over the whole image
        I = double(Id(:, :, 1) * wts(1, d) + sqrt(gr) * Id(:, :, 2) + Id(:, :, 3) + Id(:, :, 4) * wts(2, d));
        P = abs(I).^2;
        Dm = det_maps(P, W, nrm);
        if wts(1, d) == 0
            hist_vi{d} = histcounts2(Dm.vi(tested), 10 * log10(Dm.r1(tested)), R.vi_edges, R.r_edges);
        end
        ideal{d} = image_cands(Dm, P, tested, W, yg, xe, px);
        % 3 mm sway, cued autofocus
        S = Sub(:, :, :, 1) * wts(1, d) + sqrt(gr) * Sub(:, :, :, 2) + Sub(:, :, :, 3) + Sub(:, :, :, 4) * wts(2, d);
        cued{d} = cued_chain(R, W, S, nrm, tested, yg, xe, px, Tpos, wts(1, d) > 0, perr_at, lin_ref, detr, ...
            tq, zv, c.uav_pos, cfg.lambda);
    end
    fig = struct();
    if s <= 2
        fig.yg = yg; fig.xe = xe;
        fig.ideal_dB = single(10 * log10(abs(double(Id(:, :, 1) + sqrt(gr) * Id(:, :, 2) + Id(:, :, 3))).^2 ./ nrm));
        fig.nav_dB = single(10 * log10(abs(sum(double(Sub(:, :, :, 1) + sqrt(gr) * Sub(:, :, :, 2) + ...
            Sub(:, :, :, 3)), 3)).^2 ./ nrm));
    end
    meta = struct('iT', iT, 's', s, 'T', T_int, 'px', px, 'area_km2', area_km2, 'n_scat', numel(scat), ...
        'cross_res', o.cross_res, 'num_patches', o.num_patches, 't_sim', t_sim, 'elapsed_s', toc(t_start), ...
        'dnames', {dnames});
    save(fname, 'meta', 'targets', 'scat', 'ideal', 'cued', 'hist_vi', 'fig', 'zv', 'cache_fp');
    fprintf('T = %.1f s, slice %3d: %d x %d pixels, %d patches, %d scatterers, candidates cued %s; %.0f s (simulation %.0f s)\n', ...
        T_int, s, ng, nce, o.num_patches, numel(scat), mat2str(cellfun(@(C) numel(C.y), cued)), toc(t_start), t_sim);
end

function C = image_cands(Dm, P, tested, W, yg, xe, px)
% Local maxima of each detector's statistic above 9 dB, one per mission
% guard box, with sub-pixel positions. Detector 3 uses detector 1's
% candidates and keeps their VI.
    [ng, nce] = size(P);
    Lw = 10 * log10(P + realmin);
    st = {Dm.r1, Dm.r2, Dm.r4};
    C = struct('y', {}, 'x', {}, 's', {}, 'vi', {});
    for k = 1:3
        r = st{k};
        idx = find(tested & r > 10^(0.9));
        [~, o] = sort(r(idx), 'descend'); idx = idx(o);
        [a, b] = ind2sub([ng, nce], idx);
        keep = true(size(idx));
        for i = 1:numel(idx)
            if ~keep(i), continue; end
            j = (i + 1):numel(idx);
            keep(j(keep(j) & abs(a(j) - a(i)) <= W.guard{1}(1) & abs(b(j) - b(i)) <= W.guard{1}(2))) = false;
        end
        idx = idx(keep); a = a(keep); b = b(keep);
        dg = parab3(Lw(sub2ind([ng nce], a - 1, b)), Lw(idx), Lw(sub2ind([ng nce], a + 1, b)));
        dc = parab3(Lw(sub2ind([ng nce], a, b - 1)), Lw(idx), Lw(sub2ind([ng nce], a, b + 1)));
        C(k).y = yg(a) + dg * px(1);
        C(k).x = xe(b).' + dc * px(2);
        C(k).s = r(idx);
        C(k).vi = Dm.vi(idx);
    end
end

function C = cued_chain(R, W, S, nrm, tested, yg, xe, px, Tpos, has_t, perr_at, lin_ref, detr, tq, zv, upos, lambda)
% strip_mission's cued autofocus with every detector: prescreen the
% navigation-only image, refocus a window around each candidate with
% sar_autofocus_poly, re-test inside the box around it.
    [ng, nce, Q] = size(S);
    P0 = abs(sum(S, 3)).^2;
    D0 = det_maps(P0, W, nrm);
    pre = 10^(R.pre_dB / 10);
    % Two candidate paths, each with its own non-maximum suppression: the
    % practical detectors (1-3) only ever see candidates that their own
    % observable statistics raise (CA, texture-scale CA); the oracle (4) gets
    % those of the true clutter-power map. A location on both is refocused
    % once; C.prac / C.orac say which path holds it.
    [rp, cp] = prescreen(P0, tested & (D0.r1 > pre | D0.r2 > pre), W.guard{1});
    [ro, co] = prescreen(P0, tested & D0.r4 > pre, W.guard{1});
    rc = unique([rp, cp; ro, co], 'rows');
    r = rc(:, 1); c = rc(:, 2);
    n = numel(r);
    nv = numel(R.sigma_v);
    C.prac = ismember(rc, [rp, cp], 'rows');
    C.orac = ismember(rc, [ro, co], 'rows');
    C.y = zeros(n, 1); C.x = zeros(n, 1); C.s = zeros(n, 4); C.vi = zeros(n, 1);
    C.pos_aid = nan(n, 2, nv + 1);                % [y x] with velocity aiding (each sigma_v) and the reference
    C.tgt = zeros(n, 1);                          % the target within the gate, if any
    for i = 1:n
        rows = max(1, r(i) - W.Rt(1) - W.pad(1)):min(ng, r(i) + W.Rt(1) + W.pad(1));
        B = double(reshape(S(rows, :, :), [], Q));
        phi = sar_autofocus_poly(B, R.order);
        Pw = abs(reshape(B * exp(1i * phi), numel(rows), nce)).^2;
        Dw = det_maps(Pw, W, nrm(rows, :));
        box = false(size(Pw));
        box(abs(rows - r(i)) <= W.pad(1), abs((1:nce) - c(i)) <= W.pad(2)) = true;
        st = {Dw.r1, Dw.r2, [], Dw.r4};
        for k = [1 2 4]
            v = st{k}; v(~box | isnan(v)) = -inf;
            C.s(i, k) = max(v(:));
        end
        v = Dw.r1; v(~box | isnan(v)) = -inf;
        [~, kk] = max(v(:));
        [ra, ca] = ind2sub(size(Pw), kk);
        C.vi(i) = Dw.vi(kk);
        [C.y(i), C.x(i)] = peak_pos(Pw, kk, rows, yg, xe, px);
        C.s(i, 3) = C.s(i, 1);                     % detector 3: the CA statistic, rescaled in the analysis
        if ~has_t, continue; end
        dist = abs(Tpos(1:2, :) - [C.x(i); C.y(i)]);
        it = find(dist(1, :) <= R.gate(2) & dist(2, :) <= R.gate(1), 1);
        if isempty(it), continue; end
        C.tgt(i) = it;
        % velocity aiding and reference reflector: replace the linear phase
        perr = unwrap(perr_at([C.x(i); C.y(i); 0]));
        lin = perr - detr(perr);
        los = [C.x(i); C.y(i); 0] - upos; los = los / norm(los);
        base = detr(phi) - lin;
        % the aided peak is searched within the association gate around the
        % autofocused one, since aiding moves it by up to a few decimetres
        boxp = false(size(Pw));
        boxp(abs((1:numel(rows)) - ra) <= R.gate(1) / px(1), abs((1:nce) - ca) <= R.gate(2) / px(2)) = true;
        for iv = 1:nv + 1
            if iv <= nv
                ph = base - 4 * pi / lambda * (los.' * (R.sigma_v(iv) * zv)) * tq;
            else
                ph = detr(phi) - lin_ref;
            end
            Pa = abs(reshape(B * exp(1i * ph), numel(rows), nce)).^2;
            Pb = Pa; Pb(~boxp) = 0;
            [~, ka] = max(Pb(:));
            [C.pos_aid(i, 1, iv), C.pos_aid(i, 2, iv)] = peak_pos(Pa, ka, rows, yg, xe, px);
        end
    end
end

function [r, c] = prescreen(P0, mask, guard)
% Candidate pixels in mask, strongest first, one per guard box.
    idx = find(mask);
    [~, o] = sort(P0(idx), 'descend'); idx = idx(o);
    [r, c] = ind2sub(size(P0), idx);
    keep = true(size(r));
    for i = 1:numel(r)
        if ~keep(i), continue; end
        j = (i + 1):numel(r);
        keep(j(keep(j) & abs(r(j) - r(i)) <= guard(1) & abs(c(j) - c(i)) <= guard(2))) = false;
    end
    r = r(keep); c = c(keep);
end

function [y, x] = peak_pos(Pw, k, rows, yg, xe, px)
    [a, b] = ind2sub(size(Pw), k);
    Lw = 10 * log10(Pw + realmin);
    dg = 0; dc = 0;
    if a > 1 && a < size(Pw, 1), dg = parab3(Lw(a - 1, b), Lw(a, b), Lw(a + 1, b)); end
    if b > 1 && b < size(Pw, 2), dc = parab3(Lw(a, b - 1), Lw(a, b), Lw(a, b + 1)); end
    y = yg(rows(a)) + dg * px(1);
    x = xe(b) + dc * px(2);
end

% ------------------------------------------------------------------ analysis

function analyze(out_dir, raw_dir, dry)
    R = rubble_setup();
    cache_fp = cache_fingerprint(R, 'rubble_study');
    files = dir(fullfile(raw_dir, 'rubble_T*_s*.mat'));
    for fi = 1:numel(files)
        [ok, why] = cache_matches(fullfile(raw_dir, files(fi).name), cache_fp);
        if ~ok
            error('rubble_study:StaleCache', '%s: %s. Run the workers again (stale slices are re-simulated).', ...
                files(fi).name, why);
        end
    end
    t0 = tic;
    nT = numel(R.T); nD = numel(R.dets); nv = numel(R.sigma_v);
    navs = {'ideal navigation', '3 mm, cued autofocus'};
    A.R = rmfield(R, 'cfg'); A.navs = navs;
    A.Pd = nan(nT, 2, 2, nD, 2);                 % [T, nav, scatterers, detector, class (Debris, Survivor)]
    A.Pd_clutter_thr = nan(nT, 2, nD, 2);        % with scatterers, at the threshold set without them
    A.fa_km2 = nan(nT, 2, 2, nD);                % false alarms per km^2 in the full images
    A.confusers_km2 = nan(nT, 2, nD);            % with scatterers, at the threshold set without them
    A.thr_dB = nan(nT, 2, 2, nD, 2);             % per fold
    A.pos_err = cell(nT, 2);                     % [class] radial errors: AF only, aided per sigma_v, reference
    A.pos_med = nan(nT, 2, nv + 2);              % [T, class, variant] median radial error (m)
    A.pos_ideal_med = nan(nT, 2);
    A.stat_debris = cell(nT, 2);                 % refocused CA statistic of each piece of debris (dB)
    A.area_km2 = zeros(nT, 1);
    A.n_targets = zeros(nT, 2);
    A.n_scat_km2 = zeros(nT, 1);
    A.fig = struct();
    for iT = 1:nT
        files = dir(fullfile(raw_dir, sprintf('rubble_T%d_s*.mat', iT)));
        if isempty(files), continue; end
        L = [];
        for fi = 1:numel(files)
            L = [L, rmfield(load(fullfile(raw_dir, files(fi).name)), 'cache_fp')]; %#ok<AGROW>
        end
        ns = numel(L);
        fold = arrayfun(@(l) mod(l.meta.s, 2) + 1, L);
        if dry || ns < 2, fold = ones(1, ns); end
        area = arrayfun(@(l) l.meta.area_km2, L);
        A.area_km2(iT) = sum(area);
        nsc = zeros(1, ns);
        for l = 1:ns
            if isempty(L(l).scat), continue; end
            Ps = [L(l).scat.pos];
            nsc(l) = nnz(abs(Ps(1, :)) < R.slice / 2 & Ps(2, :) > R.y_lo & Ps(2, :) < R.y_hi);
        end
        A.n_scat_km2(iT) = mean(nsc) / (R.slice * (R.y_hi - R.y_lo) / 1e6);
        if isfield(L(1).fig, 'ideal_dB')
            A.fig(iT).ideal_dB = L(1).fig.ideal_dB; A.fig(iT).nav_dB = L(1).fig.nav_dB;
            A.fig(iT).yg = L(1).fig.yg; A.fig(iT).xe = L(1).fig.xe; A.fig(iT).targets = L(1).targets;
            A.fig(iT).scat = L(1).scat;
        end
        % detector 3: threshold factor per VI bin from the target-free pixels,
        % fitted inside each calibration fold (on the other fold's slices),
        % like the thresholds, so no slice is scored with a mapping that saw it
        fvi = cell(2, 2);                        % {scatterers, fold}
        for sc = 1:2
            for f = 1:2
                cal = find(fold ~= f); if isempty(cal) || dry, cal = 1:ns; end
                H = zeros(numel(R.vi_edges) - 1, numel(R.r_edges) - 1);
                for l = cal, H = H + L(l).hist_vi{2 + 2 * (sc - 1)}; end
                cc = fliplr(cumsum(fliplr(H), 2)) ./ max(sum(H, 2), 1);       % CCDF per VI bin
                fv = nan(size(H, 1), 1);
                for b = 1:size(H, 1)
                    k = find(cc(b, :) <= 1e-3, 1);
                    if ~isempty(k) && sum(H(b, :)) > 2e4, fv(b) = R.r_edges(k); end
                end
                ok = ~isnan(fv);
                vc = sqrt(R.vi_edges(1:end-1) .* R.vi_edges(2:end)).'; vc(1) = R.vi_edges(2) / 2; vc(end) = R.vi_edges(end-1);
                fvi{sc, f} = @(vi) 10.^(interp1(log10(vc(ok)), fv(ok), log10(max(vi, 1e-3)), 'linear', 'extrap') / 10);
                A.fvi_dB{iT, sc, f} = [vc(ok), fv(ok)];
            end
        end
        stat = @(C, k, sc, f) C.s(:, k) ./ vi_factor(k, fvi{sc, f}, C.vi);
        for nav = 1:2
            for sc = 1:2
                dfull = 1 + 2 * (sc - 1); dfree = 2 + 2 * (sc - 1);
                for k = 1:nD
                    getc = @(l, d) get_cands(L(l), nav, d, k);
                    thr = nan(1, 2);
                    for f = 1:2
                        cal = find(fold ~= f); if isempty(cal) || dry, cal = 1:ns; end
                        v = [];
                        for l = cal
                            C = getc(l, dfree);
                            v = [v; cluster_stats(C, stat(C, k, sc, f), R.gate)]; %#ok<AGROW>
                        end
                        thr(f) = tail_threshold(v, R.fa_km2 * sum(area(cal)));
                    end
                    A.thr_dB(iT, nav, sc, k, :) = 10 * log10(thr);
                    [pd, fa, ~] = evaluate(L, nav, dfull, k, sc, stat, thr, fold, R);
                    A.Pd(iT, nav, sc, k, :) = pd;
                    A.fa_km2(iT, nav, sc, k) = fa / A.area_km2(iT);
                    if sc == 2
                        thr0 = 10.^(squeeze(A.thr_dB(iT, nav, 1, k, :)).' / 10);
                        stat0 = @(C, k_, ~, f_) stat(C, k_, 1, f_);
                        [pd0, fa0] = evaluate(L, nav, dfull, k, sc, stat0, thr0, fold, R);
                        A.Pd_clutter_thr(iT, nav, k, :) = pd0;
                        A.confusers_km2(iT, nav, k) = fa0 / A.area_km2(iT);
                    end
                end
            end
        end
        % position: cued autofocus, no scatterers, detector 1, detected targets
        cls_names = {'Debris', 'Survivor'};
        E = cell(1, 2); Ei = cell(1, 2); sd = [];
        for l = 1:ns
            thr = 10^(A.thr_dB(iT, 2, 1, 1, fold(l)) / 10);
            C = get_cands(L(l), 2, 1, 1);         % detector 1's own candidates
            Ci = L(l).ideal{1}(1);
            thri = 10^(A.thr_dB(iT, 1, 1, 1, fold(l)) / 10);
            for t = 1:numel(L(l).targets)
                tg = L(l).targets(t);
                ic = find(strcmp(cls_names, tg.cls));
                g = find(C.tgt == t);
                if strcmp(tg.cls, 'Debris')
                    m = abs(C.y - tg.pos(2)) <= R.gate(1) & abs(C.x - tg.pos(1)) <= R.gate(2);
                    if any(m), sd(end + 1) = 10 * log10(max(C.s(m, 1))); else, sd(end + 1) = NaN; end %#ok<AGROW>
                end
                if ~isempty(g)
                    [~, b] = max(C.s(g, 1)); g = g(b);
                    if C.s(g, 1) > thr
                        e = [hypot(C.y(g) - tg.pos(2), C.x(g) - tg.pos(1)), ...
                            squeeze(hypot(C.pos_aid(g, 1, :) - tg.pos(2), C.pos_aid(g, 2, :) - tg.pos(1))).'];
                        E{ic}(end + 1, :) = e;
                    end
                end
                mi = abs(Ci.y - tg.pos(2)) <= R.gate(1) & abs(Ci.x - tg.pos(1)) <= R.gate(2) & Ci.s > thri;
                if any(mi)
                    gi = find(mi); [~, b] = max(Ci.s(gi)); gi = gi(b);
                    Ei{ic}(end + 1) = hypot(Ci.y(gi) - tg.pos(2), Ci.x(gi) - tg.pos(1));
                end
            end
        end
        A.n_targets(iT, :) = [sum(strcmp({L(1).targets.cls}, 'Debris')), sum(strcmp({L(1).targets.cls}, 'Survivor'))] * ns;
        A.pos_err(iT, :) = E;
        A.stat_debris{iT, 1} = sd;
        for ic = 1:2
            if ~isempty(E{ic}), A.pos_med(iT, ic, :) = median(E{ic}, 1); end
            if ~isempty(Ei{ic}), A.pos_ideal_med(iT, ic) = median(Ei{ic}); end
        end
        A.slice_time_s(iT) = mean(arrayfun(@(l) l.meta.elapsed_s, L));
        fprintf('\n== T = %.1f s: %d slices, %.3f km^2, %.0f scatterers per km^2 (%.0f s per slice)\n', R.T(iT), ns, ...
            A.area_km2(iT), A.n_scat_km2(iT), A.slice_time_s(iT));
        for nav = 1:2
            for k = 1:nD
                fprintf('  %-22s %-26s P_d debris / survivor: no scatterers %.2f / %.2f, thr %.1f dB, FA %.1f /km^2 | scatterers %.2f / %.2f (thr %.1f dB) | at the clutter threshold %.2f / %.2f with %.0f confusers /km^2\n', ...
                    navs{nav}, R.dets{k}, A.Pd(iT, nav, 1, k, 1), A.Pd(iT, nav, 1, k, 2), mean(A.thr_dB(iT, nav, 1, k, :)), ...
                    A.fa_km2(iT, nav, 1, k), A.Pd(iT, nav, 2, k, 1), A.Pd(iT, nav, 2, k, 2), mean(A.thr_dB(iT, nav, 2, k, :)), ...
                    A.Pd_clutter_thr(iT, nav, k, 1), A.Pd_clutter_thr(iT, nav, k, 2), A.confusers_km2(iT, nav, k));
            end
        end
        fprintf('  refocused CA statistic of the debris: median %.1f dB (threshold %.1f dB)\n', median(sd, 'omitnan'), ...
            mean(A.thr_dB(iT, 2, 1, 1, :)));
        for ic = 1:2
            fprintf('  %-8s position error (median, m), %d found: ideal %.2f | cued AF %.2f | velocity aided %s (sigma_v %s cm/s) | reference reflector %.2f\n', ...
                cls_names{ic}, size(E{ic}, 1), A.pos_ideal_med(iT, ic), A.pos_med(iT, ic, 1), ...
                mat2str(round(squeeze(A.pos_med(iT, ic, 2:nv + 1)).', 2)), mat2str(100 * R.sigma_v), A.pos_med(iT, ic, end));
        end
    end
    sfx = ''; if dry, sfx = '_dry'; end
    save(fullfile(out_dir, ['rubble_study', sfx, '.mat']), '-struct', 'A');
    fprintf('rubble_study analysis complete (%.1f min).\n', toc(t0) / 60);
end

function f = vi_factor(k, fv, vi)
% Detector 3's threshold factor; 1 for the others.
    f = ones(size(vi));
    if k == 3, f = fv(vi); end
end

function C = get_cands(Ls, nav, d, k)
% Detector k's candidates: ideal navigation, or the cued chain's candidates
% from k's own path (practical detectors 1-3, or the oracle 4).
    if nav == 1
        k1 = [1 2 1 3];                          % detector 3 uses detector 1's candidates
        Ci = Ls.ideal{d}(k1(k));
        C.s = Ci.s * ones(1, 4); C.vi = Ci.vi; C.y = Ci.y; C.x = Ci.x;
    else
        C = Ls.cued{d};
        if k == 4, m = C.orac; else, m = C.prac; end
        for f = {'y', 'x', 's', 'vi', 'pos_aid', 'tgt'}
            v = C.(f{1});
            C.(f{1}) = v(m, :, :);
        end
    end
end

function [pd, fa, hit] = evaluate(L, nav, d, k, sc, stat, thr, fold, R)
% P_d per class (Debris, Survivor) and false alarms (count) at the given
% per-fold thresholds; candidates outside every target's gate are false alarms.
    cls_names = {'Debris', 'Survivor'};
    nh = zeros(1, 2); nt = zeros(1, 2); fa = 0;
    hit = [];
    for l = 1:numel(L)
        C = get_cands(L(l), nav, d, k);
        if isempty(C.y), sv = []; else, sv = stat(C, k, sc, fold(l)); end
        det = sv > thr(fold(l));
        Tp = [L(l).targets.pos];
        near_t = false(size(det));
        for t = 1:numel(L(l).targets)
            g = abs(C.y - Tp(2, t)) <= R.gate(1) & abs(C.x - Tp(1, t)) <= R.gate(2);
            near_t = near_t | g;
            ic = find(strcmp(cls_names, L(l).targets(t).cls));
            nt(ic) = nt(ic) + 1;
            if any(det & g), nh(ic) = nh(ic) + 1; end
        end
        fa = fa + numel(cluster_stats(struct('y', C.y(det & ~near_t), 'x', C.x(det & ~near_t)), sv(det & ~near_t), R.gate));
    end
    pd = nh ./ max(nt, 1);
end

function v = cluster_stats(C, v, box)
% The strongest candidate of each cluster within the association gate: a
% strong scatterer's sidelobes are one false alarm, not several (as the
% association gate treats a target's).
    if isempty(v), v = zeros(0, 1); return; end
    [v, o] = sort(v(:), 'descend');
    y = C.y(o); x = C.x(o);
    keep = true(size(v));
    for i = 1:numel(v)
        if ~keep(i), continue; end
        j = (i + 1):numel(v);
        keep(j(keep(j) & abs(y(j) - y(i)) <= box(1) & abs(x(j) - x(i)) <= box(2))) = false;
    end
    v = v(keep);
end

function a = tail_threshold(v, n_target)
% As strip_mission: a log-linear fit of the number of values above each value.
    v = sort(v(:), 'descend');
    v = v(isfinite(v));
    k = (1:numel(v)).';
    lo = max(1, floor(n_target / 3));
    hi = min(numel(v), max(ceil(30 * n_target), lo + 5));
    sel = k >= lo & k <= hi;
    if nnz(sel) < 3 || numel(unique(v(sel))) < 2
        a = max([v; 0]);
        return;
    end
    pf = polyfit(v(sel), log(k(sel)), 1);
    a = (log(n_target) - pf(2)) / pf(1);
end

function est = ca_image(P, guard, train)
% Cell-averaging estimate over the training ring (as strip_mission).
    [n1, n2] = size(P);
    S = zeros(n1 + 1, n2 + 1);
    S(2:end, 2:end) = cumsum(cumsum(P, 1), 2);
    Rt = guard + train;
    est = nan(n1, n2);
    r = (1 + Rt(1)):(n1 - Rt(1));
    d = (1 + Rt(2)):(n2 - Rt(2));
    box = @(a, b) S(r' + a + 1, d + b + 1) - S(r' - a, d + b + 1) - S(r' + a + 1, d - b) + S(r' - a, d - b);
    n_train = prod(2 * Rt + 1) - prod(2 * guard + 1);
    est(r, d) = (box(Rt(1), Rt(2)) - box(guard(1), guard(2))) / n_train;
end

function d = parab3(ym, y0, yp)
    den = ym - 2 * y0 + yp;
    d = 0.5 * (ym - yp) ./ den;
    d(~(den < 0) | abs(d) > 0.5) = 0;
end

% ------------------------------------------------------------------ terrain

function terrain(out_dir)
% Targets on rubble heaps: the processor forms the image on flat ground
% (z = 0), so an elevated target, which shares its slant range with a point
% of the ground closer to the track, is imaged there (layover). For a
% straight track the range history depends only on the closest-approach
% range, so the target stays focused; only its ground range is wrong:
% y_img = sqrt(y^2 - 2 H h + h^2). Imaging on the target's true height (a
% terrain model) removes the shift. Ideal navigation, Rayleigh clutter at
% gamma = -15 dB, 0.2 s, three survivors (1 m^2) per slice at near, middle
% and far range, each height simulated once and imaged on both planes.
    t0 = tic;
    rehash toolboxreset;
    R = rubble_setup();
    cfg = R.cfg;
    cfg.sar_T_cpi = 0.2; cfg.sar_nav_T = 0.2;
    c = cfg;
    c.uav_pos = [0; 0; R.h]; c.uav_velocity = [R.v; 0; 0];
    c.sector_center_deg = [90, cfg.sector_center_deg(2)];
    c.array_axis = [-1; 0; 0]; c.array_boresight = [0; 1; 0];
    px = cfg.sar_pixel_m;
    heights = [0, 1, 2, 3, 5];
    y_t = [R.near + 10, (R.near + R.far) / 2, R.far - 10];
    xe = -6:px(2):6;
    yg = (R.y_lo:px(1):R.y_hi).';
    TR.heights = heights; TR.y_t = y_t;
    TR.dy_flat = nan(numel(heights), 3); TR.dy_dem = TR.dy_flat; TR.dx_flat = TR.dy_flat;
    TR.pk_flat_dB = TR.dy_flat; TR.pk_dem_dB = TR.dy_flat;
    TR.dy_pred = -(y_t - sqrt(y_t.^2 - 2 * R.h * heights(:) + heights(:).^2));
    for ih = 1:numel(heights)
        tg = struct('pos', arrayfun(@(y) [0; y; heights(ih)], y_t, 'UniformOutput', false), 'rcs', 1);
        for plane = 1:2
            Tt = struct('x', xe, 'y', yg, 'Q', 1, 'margin_m', R.margin, 'targets', tg);
            Tt.dpos = @(tp) zeros(3, numel(tp));
            Tt.z = (plane == 2) * heights(ih);
            rng(4242);
            o = sar_swath_tile(c, Tt, cfg.P_tx_dBm);
            It = abs(double(o.ideal(:, :, 1))).^2;
            for j = 1:3
                rr = find(yg > y_t(j) - 6 & yg < y_t(j) + 3);
                [pk, k] = max(reshape(It(rr, :), [], 1));
                [a, b] = ind2sub([numel(rr), numel(xe)], k);
                [yy, xx] = peak_pos(It(rr, :), k, rr, yg, xe, px);
                if plane == 1
                    TR.dy_flat(ih, j) = yy - y_t(j); TR.dx_flat(ih, j) = xx; TR.pk_flat_dB(ih, j) = 10 * log10(pk);
                else
                    TR.dy_dem(ih, j) = yy - y_t(j); TR.pk_dem_dB(ih, j) = 10 * log10(pk);
                end
                %#ok<*ASGLU>
            end
        end
        fprintf('height %.0f m: ground-range shift flat %s m (predicted %s), with height %s m; peak vs 0 m: %s dB\n', ...
            heights(ih), mat2str(round(TR.dy_flat(ih, :), 2)), mat2str(round(TR.dy_pred(ih, :), 2)), ...
            mat2str(round(TR.dy_dem(ih, :), 2)), mat2str(round(TR.pk_flat_dB(ih, :) - TR.pk_flat_dB(1, :), 2)));
    end
    TR.outside_gate = abs(TR.dy_flat) > R.gate(1);
    save(fullfile(out_dir, 'rubble_terrain.mat'), '-struct', 'TR');
    fprintf('rubble_study terrain complete (%.1f min).\n', toc(t0) / 60);
end
