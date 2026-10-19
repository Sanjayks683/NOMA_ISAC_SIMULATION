function strip_mission(part, varargin)
% STRIP_MISSION Whole-strip imaging of the search area, with 50 % overlapping passes.
%
%   strip_mission('run', w, W) - worker w of W: simulate its share of the
%                                (mission, lane) jobs; lanes already on
%                                disk are skipped, so a run can be resumed
%   strip_mission('dry')       - two short lanes of mission 1 and their
%                                analysis, to test the pipeline end to end
%   strip_mission('analyze')   - CFAR over every lane, detections, false
%                                alarms, single vs double coverage;
%                                results/strip_mission.mat
%   strip_mission('guard')     - the CFAR guard from an independent noise-free
%                                calibration scene (run once, before 'analyze')
%   strip_mission('plot')      - figure (plot_studies('strip'))
%   A last argument 'K' ('run', w, W, 'K'; 'dry', 'K'; 'analyze', 'K';
%   'plot', 'K') runs the same missions over K-distributed clutter: the
%   ground carries a texture of shape M.K_nu and correlation length
%   M.K_corr_m (make_texture), with every other random draw as in the
%   Rayleigh run, so the two compare target by target. Its lanes go to
%   their own folder and its results to results/strip_mission_K.mat.
%
%   Scenes: mission m is search_mission's scene m (same seed): a 400 m x
%   348.8 m field of rough ground with 8 survivors (1 m^2), 4 vehicles
%   (5 m^2) and 8 pieces of debris (0.3 m^2), and a residual 3D navigation
%   error of 3 mm RMS per axis.
%   Flight: nine side-looking lanes 43.6 m apart, half the 87.2 m swath,
%   so every point is imaged twice, once from a near and once from a far
%   lane. The even lanes (k = 0, 2, 4, 6) are search_mission's four lanes:
%   they alone give single coverage.
%   Imaging: each lane's whole swath (5 m beyond it on either side, clipped
%   to the area) as a mosaic of 20 m slices. Each slice is focused from the
%   0.2 s interval centred when the UAV is abeam of it (sar_swath_tile),
%   imaged 2 m wider on each side so that a target on a seam is whole in
%   both neighbours, and only its central 20 m is kept. No cueing is
%   assumed. Three ways: ideal navigation (the true trajectory), 3 mm error
%   without autofocus, and 3 mm error with autofocus run on every 12 m range
%   block of every slice (with 6 m of context either side), target or not.
%   Autofocus maximises the sharpness of the image normalised by each row's
%   median clutter power, so the bright near-range clutter does not
%   outweigh a target further out.
%   Autofocus on a block with nothing to focus on returns arbitrary phases,
%   which stop the sub-aperture images of a strong target just outside the
%   slice from cancelling: its energy leaks in as a ghost along track. The
%   analysis therefore also evaluates gated autofocus: a block keeps its
%   autofocused image only if its navigation-only image already holds a
%   scatterer M.af_gate_dB above the row median, and otherwise keeps the
%   navigation-only image.
%   Neither helps small debris, which does not dominate a 24 m block. Cued
%   autofocus does: the navigation-only image is prescreened at 9 dB, and
%   around each candidate a smooth-phase autofocus (sar_autofocus_poly) runs
%   on a window 12.5 m in range and the whole slice along track; the
%   candidate is then re-tested in the refocused window. Its threshold is set
%   on target-free candidates put through the same chain.
%   Detection: CA-CFAR over the whole mosaic; thresholds calibrated on the
%   target-free component of the other missions' images (leave one
%   mission out); every detection not within 1.5 m (ground range) x 3 m
%   (along track) of a target is a false alarm.

    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    tag = '';
    if strcmp(part, 'run') && numel(varargin) >= 3, tag = varargin{3}; end
    if ~strcmp(part, 'run') && ~isempty(varargin), tag = varargin{1}; end
    sfx = '';
    if ~isempty(tag), sfx = ['_', tag]; end
    raw_dir = fullfile(tempdir, ['noma_isac_strip', sfx]);
    switch part
        case 'run'
            run_worker(varargin{1}, varargin{2}, raw_dir, 1:6, tag);
        case 'dry'
            % three slices around a target in a half lane and in a full lane of mission 1
            dry_dir = fullfile(tempdir, ['noma_isac_strip_dry', sfx]);
            if ~exist(dry_dir, 'dir'), mkdir(dry_dir); end
            rehash toolboxreset;
            maxNumCompThreads(2);
            cfg = strip_cfg();
            M = strip_geometry(cfg);
            cache_fp = cache_fingerprint(struct('cfg', cfg, 'tag', tag), 'strip_mission');
            rng(2001);
            scene = make_scene(M);
            Pt = [scene.pos];
            for li = [1, 4]
                in = find(Pt(2, :) >= M.nom_lo(li) & Pt(2, :) < M.nom_hi(li));
                sv = in(strcmp({scene(in).cls}, 'Survivor'));
                if ~isempty(sv), in = sv; end
                j = floor(Pt(1, in(1)) / M.slice) + 1;
                simulate_lane(cfg, M, 1, li, lane_file(dry_dir, 1, li), max(1, j - 1):min(20, j + 1), tag, cache_fp);
            end
            analyze(out_dir, dry_dir, true, sfx, tag);
        case 'analyze'
            analyze(out_dir, raw_dir, false, sfx, tag);
        case 'guard'
            calibrate_guard(out_dir);
        case 'plot'
            plot_studies(['strip', tag]);
    end
end

function calibrate_guard(out_dir)
% The CFAR guard from an independent calibration scene, not from the mission
% data: point targets (1 m^2) across the whole swath of a full lane, imaged
% noise-free with ideal navigation by the same chain (sar_swath_tile). The
% guard is the largest -20 dB mainlobe half-extent + 1 pixel in each
% direction; strip_geometry freezes it as M.cfar_guard, and analyze refuses
% to run if the two disagree. Saves results/strip_guard_calibration.mat.
    rehash toolboxreset;
    maxNumCompThreads(2);
    cfg = strip_cfg();
    M = strip_geometry(cfg);
    li = find(M.k == 0, 1);                     % a full lane
    h = cfg.uav_pos(3);
    x_c = mean(M.area(1, :));
    xe = x_c + (-M.slice / 2 - M.overlap:M.px(2):M.slice / 2 + M.overlap - M.px(2) / 2);
    yg = (M.y_lo(li):M.px(1):M.y_hi(li)).';
    c = cfg;
    c.uav_pos = [x_c; M.lane_y(li); h];
    c.uav_velocity = [M.v; 0; 0];
    c.sector_center_deg = [90, cfg.sector_center_deg(2)];
    c.array_axis = [-1; 0; 0];
    c.array_boresight = [0; 1; 0];
    ys = linspace(M.y_lo(li) + 5, M.y_hi(li) - 5, 10);               % across the imaged swath
    xs = x_c + (-(M.slice / 2 + M.overlap):4:(M.slice / 2 + M.overlap));   % across the imaged slice
    [XX, YY] = meshgrid(xs, ys);
    T = struct('x', xe, 'y', yg, 'Q', cfg.sar_af_subap, 'margin_m', M.margin, 'texture', []);
    T.targets = struct('pos', num2cell([XX(:), YY(:), zeros(numel(XX), 1)].', 1), 'rcs', 1);
    T.dpos = @(tp) zeros(3, numel(tp));
    rng(424242);                                % a scene of its own, not a mission's
    o = sar_swath_tile(c, T, cfg.P_tx_dBm);
    It = double(o.ideal(:, :, 1));
    ext = zeros(numel(XX), 2);
    for t = 1:numel(XX)
        rr = find(abs(yg - YY(t)) <= 5); cc = find(abs(xe - XX(t)) <= 2);
        Ib = abs(It(rr, cc)).^2;
        [~, ix] = max(Ib(:)); [r0, c0] = ind2sub(size(Ib), ix);
        [r1, c1] = find(Ib >= 0.01 * Ib(r0, c0));
        ext(t, :) = [max(abs(r1 - r0)), max(abs(c1 - c0))];
    end
    guard = max(ext, [], 1) + 1;
    fprintf(['Guard calibration: %d point targets, %.1f-%.1f m from the track, %.0f to %+.0f m along the slice; ' ...
             '-20 dB half-extents up to %s pixels; guard %s (frozen %s)\n'], numel(XX), ys(1) - M.lane_y(li), ...
        ys(end) - M.lane_y(li), xs(1) - x_c, xs(end) - x_c, mat2str(max(ext, [], 1)), mat2str(guard), mat2str(M.cfar_guard));
    save(fullfile(out_dir, 'strip_guard_calibration.mat'), 'guard', 'ext', 'ys', 'xs');
    if ~isequal(guard, M.cfar_guard)
        warning('strip_mission:Guard', 'Set M.cfar_guard = %s in strip_geometry and run the lanes again.', mat2str(guard));
    end
end

function cfg = strip_cfg()
    cfg = parameters_config();
    cfg.sar_T_cpi = 0.2;
    cfg.sar_nav_T = 0.2;
end

function M = strip_geometry(cfg)
% Nine side-looking lanes at half-swath spacing over search_mission's area.
    h = cfg.uav_pos(3);
    dep = cfg.sector_center_deg(2) + [1, -1] * cfg.sector_beamwidth_deg(2) / 2;
    rho = h ./ tand(dep);                       % [near far] ground range of the beam
    M.near = rho(1); M.far = rho(2); M.strip = rho(2) - rho(1);
    M.area = [0, 400; 0, 4 * M.strip];
    M.k = -1:7;                                 % lane k images y in [k*s/2, k*s/2 + s]
    M.n_lanes = numel(M.k);
    M.single = mod(M.k, 2) == 0;                % search_mission's four lanes
    M.v = norm(cfg.uav_velocity);
    M.x_lo = M.area(1, 1) - 40; M.x_hi = M.area(1, 2) + 40;
    M.lane_y = M.k * M.strip / 2 - M.near;
    M.heading = (-1).^(0:M.n_lanes-1);
    leg = (M.x_hi - M.x_lo) / M.v;
    turn = pi * (M.strip / 2) / 2 / M.v;        % half-circles between lanes s/2 apart
    M.t_leg = (0:M.n_lanes-1) * (leg + turn);
    M.duration = M.n_lanes * leg + (M.n_lanes - 1) * turn;
    M.duration_single = 4 * leg + 3 * pi * M.strip / 2 / M.v;
    M.turn_radius = M.strip / 4;
    M.ext = 5;                                  % imaged beyond the nominal strip (CFAR margin)
    M.nom_lo = max(M.k * M.strip / 2, M.area(2, 1));   % nominal strip, clipped to the area
    M.nom_hi = min(M.k * M.strip / 2 + M.strip, M.area(2, 2));
    M.y_lo = M.nom_lo - M.ext;
    M.y_hi = M.nom_hi + M.ext;
    M.slice = 20;                               % along-track slice kept in the mosaic (m)
    M.overlap = 2;                              % ... imaged this much wider on each side
    M.margin = 15;                              % clutter simulated this far beyond the slice
    M.af_block = 12;                            % autofocus block in ground range (m)
    M.af_pad = 6;                               % ... with this much context on either side
    M.cfar_guard = [12, 5];                     % CFAR guard (pixels): the largest -20 dB mainlobe
                                                % on the independent, noise-free calibration scene
                                                % (strip_mission('guard'); analyze checks it)
    M.cfar_train = [8, 8];
    M.cued_pre_dB = 9;                          % cued autofocus: prescreen threshold (navigation-only)
    M.cued_pad = [4, 6];                        % ... search box around a candidate (pixels)
    M.cued_fa_km2 = 10;                         % ... false alarms per km^2 searched on target-free
                                                % data (the single-stage detector's rate at 1e-6)
    M.af_gate_dB = 13;                          % gated autofocus: a block keeps its autofocused
                                                % image only if its navigation-only image holds a
                                                % pixel this far above its row's median (a
                                                % clutter-only block passes with ~1 % probability)
    M.px = cfg.sar_pixel_m;                     % [ground range, along track]
    M.K_nu = 2;                                 % K-distributed clutter: texture shape (spiky land clutter)
    M.K_corr_m = 3;                             % ... and correlation length (m): patches of rubble
end

function f = lane_file(raw_dir, m, li)
    f = fullfile(raw_dir, sprintf('strip_m%d_lane%d.mat', m, li));
end

% ------------------------------------------------------------------ simulation

function run_worker(w, W, raw_dir, missions, tag)
    if ~exist(raw_dir, 'dir'), mkdir(raw_dir); end
    rehash toolboxreset;
    maxNumCompThreads(1);
    cfg = strip_cfg();
    M = strip_geometry(cfg);
    cache_fp = cache_fingerprint(struct('cfg', cfg, 'tag', tag), 'strip_mission');
    [mm, ll] = ndgrid(missions, 1:M.n_lanes);
    jobs = [mm(:), ll(:)];
    [~, o] = sort(M.y_hi(jobs(:, 2)) - M.y_lo(jobs(:, 2)), 'descend');   % full lanes first
    jobs = jobs(o, :);
    t_all = tic;
    for j = w:W:size(jobs, 1)
        f = lane_file(raw_dir, jobs(j, 1), jobs(j, 2));
        [ok, why] = cache_matches(f, cache_fp);
        if ok
            fprintf('mission %d lane %d already on disk\n', jobs(j, 1), jobs(j, 2));
            continue;
        elseif exist(f, 'file')
            fprintf('mission %d lane %d is stale (%s): simulating it again\n', jobs(j, 1), jobs(j, 2), why);
        end
        simulate_lane(cfg, M, jobs(j, 1), jobs(j, 2), f, 1:round(diff(M.area(1, :)) / M.slice), tag, cache_fp);
        fprintf('worker %d: %.1f min so far\n', w, toc(t_all) / 60);
    end
    fprintf('worker %d of %d complete (%.1f min).\n', w, W, toc(t_all) / 60);
end

function simulate_lane(cfg, M, m, li, fname, slices, tag, cache_fp)
% Image lane li of mission m over the contiguous along-track slices given.
    t0 = tic;
    rng(2000 + m);
    scene = make_scene(M);
    nav = make_nav([], 3e-3);
    tex = [];
    if strcmp(tag, 'K')
        tex = make_texture(M, M.K_nu, M.K_corr_m, m);
    end
    h = cfg.uav_pos(3);
    head = M.heading(li);
    ncs = round(M.slice / M.px(2));             % columns kept per slice
    ov = round(M.overlap / M.px(2));            % extra columns imaged on each side
    ns = numel(slices);
    xg = M.area(1, 1) + ((slices(1) - 1) * ncs + (0:ns * ncs - 1)) * M.px(2);
    yg = (M.y_lo(li):M.px(1):M.y_hi(li)).';
    ng = numel(yg); nc = numel(xg);
    af_g = cfg.sar_af_gammas; nA = numel(af_g);
    Q = cfg.sar_af_subap;
    ideal = complex(zeros(ng, nc, 3, 'single'));
    err = ideal;
    af_t = complex(zeros(ng, nc, nA, 'single'));
    af_x = af_t;
    nb = max(1, round((yg(end) - yg(1)) / M.af_block));      % autofocus blocks
    bedge = round(linspace(0, ng, nb + 1));
    pad = round(M.af_pad / M.px(1));
    t_c = zeros(1, ns); resid0 = zeros(ns, nb); resid = zeros(ns, nb, nA);
    tblk = zeros(0, 3);                         % [slice, block, target]: blocks whose core holds a target
    cued = repmat(struct('y', [], 'x', [], 'pre', [], 'post', []), 1, nA);   % candidates, full data
    cuedX = struct('y', [], 'x', [], 'pre', [], 'post', []);               % target-free data, gamma -15
    ia15 = find(af_g == -15);
    tq = linspace(-1, 1, Q).'; Al = [ones(Q, 1), tq];
    detr = @(v) v - Al * (Al \ v);
    Pt = [scene.pos];
    fprintf('Mission %d, lane %d (k = %d, y = %.1f m, heading %+d): %d x %d pixels, %d slices, %d autofocus blocks\n', ...
        m, li, M.k(li), M.lane_y(li), head, ng, nc, ns, nb);
    for j = 1:ns
        cols = (j - 1) * ncs + (1:ncs);
        x_c = xg(cols(1)) + M.slice / 2;
        xe = xg(cols(1)) + (-ov:ncs + ov - 1) * M.px(2);    % the slice, imaged wider
        kc = ov + (1:ncs);                                   % its kept columns
        nce = numel(xe);
        if head > 0
            t_c(j) = M.t_leg(li) + (x_c - M.x_lo) / M.v;
        else
            t_c(j) = M.t_leg(li) + (M.x_hi - x_c) / M.v;
        end
        c = cfg;
        c.uav_pos = [x_c; M.lane_y(li); h];
        c.uav_velocity = [head * M.v; 0; 0];
        c.sector_center_deg = [90, cfg.sector_center_deg(2)];
        c.array_axis = [-1; 0; 0];
        c.array_boresight = [0; 1; 0];
        T = struct();
        T.targets = struct('pos', {}, 'rcs', {});
        for it = find(abs(Pt(1, :) - x_c) <= M.slice / 2 + M.overlap + M.margin + 2 & Pt(2, :) >= yg(1) - 12 & Pt(2, :) <= yg(end) + 12)
            T.targets(end + 1) = struct('pos', [scene(it).pos; 0], 'rcs', scene(it).rcs);
        end
        T.x = xe; T.y = yg; T.Q = Q; T.margin_m = M.margin; T.texture = tex;
        tc = t_c(j);
        T.dpos = @(tp) nav(tc + tp);
        rng(1e6 * m + 1e3 * li + slices(j));
        o = sar_swath_tile(c, T, cfg.P_tx_dBm);
        ideal(:, cols, :) = o.ideal(:, kc, :);
        S = reshape(o.sub, ng, nce, Q, 3);
        err(:, cols, :) = reshape(sum(S(:, kc, :, :), 3), ng, ncs, 3);
        dp = T.dpos(o.tp);
        for b = 1:nb
            core = (bedge(b) + 1):bedge(b + 1);
            win = max(core(1) - pad, 1):min(core(end) + pad, ng);
            keep = ismember(win, core);
            Bt = reshape(double(S(win, :, :, 1)), [], Q);
            Bc = reshape(double(S(win, :, :, 2)), [], Q);
            Bn = reshape(double(S(win, :, :, 3)), [], Q);
            los = [x_c; mean(yg(core)); 0] - c.uav_pos;
            los = los / norm(los);
            perr = zeros(Q, 1);
            for q = 1:Q
                perr(q) = angle(mean(exp(1i * 4 * pi * (los.' * dp(:, o.qp == q)) / cfg.lambda)));
            end
            resid0(j, b) = sqrt(mean(detr(unwrap(perr)).^2));
            y0 = yg(core(1)) - M.px(1) / 2; y1 = yg(core(end)) + M.px(1) / 2;
            for it = find(Pt(2, :) >= y0 & Pt(2, :) < y1 & Pt(1, :) >= xg(cols(1)) & Pt(1, :) < xg(cols(end)) + M.px(2))
                tblk(end + 1, :) = [j, b, it]; %#ok<AGROW>
            end
            for ia = 1:nA
                gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
                Bx = sqrt(gr) * Bc + Bn;
                I0 = Bt + Bx;
                mu = median(reshape(abs(sum(I0, 2)).^2, numel(win), nce), 2);   % clutter level per row
                phi = sar_autofocus(I0 .* repmat(1 ./ sqrt(mu), nce, 1), 12, cfg.sar_af_order);
                e = exp(1i * phi);
                It = reshape(Bt * e, numel(win), nce);
                Xa = reshape(Bx * e, numel(win), nce);
                af_t(core, cols, ia) = single(It(keep, kc));
                af_x(core, cols, ia) = single(Xa(keep, kc));
                resid(j, b, ia) = sqrt(mean(detr(unwrap(angle(exp(1i * (phi + perr))))).^2));
            end
        end
        % cued autofocus: prescreen the navigation-only image of the slice,
        % refocus a window around each candidate, re-test it
        for ia = 1:nA
            gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
            C = cued_af(double(S(:, :, :, 1)) + sqrt(gr) * double(S(:, :, :, 2)) + double(S(:, :, :, 3)), ...
                kc, M, cfg.sar_af_order, yg, xe);
            cued(ia) = append_cands(cued(ia), C);
        end
        gr = 10^((af_g(ia15) - cfg.sar_gamma_ref_dB) / 10);
        Cx = cued_af(sqrt(gr) * double(S(:, :, :, 2)) + double(S(:, :, :, 3)), kc, M, cfg.sar_af_order, yg, xe);
        cuedX = append_cands(cuedX, Cx);
        tb = tblk(tblk(:, 1) == j, :);
        rs = '';
        for u = 1:size(tb, 1)
            rs = [rs, sprintf(' %s %.2f -> %.2f rad;', scene(tb(u, 3)).cls, resid0(j, tb(u, 2)), ...
                resid(j, tb(u, 2), af_g == -15))]; %#ok<AGROW>
        end
        fprintf('  slice %2d/%d x = %5.1f m, t = %6.1f s, %d targets simulated, %d patches, phase error %.2f rad;%s %d + %d cued (%.0f s)\n', ...
            j, ns, x_c, t_c(j), numel(T.targets), o.num_patches, median(resid0(j, :)), rs, numel(C.post), ...
            numel(Cx.post), toc(t0));
    end
    meta = struct('m', m, 'li', li, 'k', M.k(li), 'head', head, 'lane_y', M.lane_y(li), 't_c', t_c, ...
        'resid0', resid0, 'resid', resid, 'tblk', tblk, 'bedge', bedge, 'af_g', af_g, 'elapsed_s', toc(t0));
    tmp = [fname(1:end-4), '_tmp.mat'];
    save(tmp, 'ideal', 'err', 'af_t', 'af_x', 'xg', 'yg', 'meta', 'scene', 'cued', 'cuedX', 'cache_fp', '-v7.3', '-nocompression');
    movefile(tmp, fname);
    fprintf('Mission %d lane %d saved (%.1f min).\n', m, li, toc(t0) / 60);
end

function C = cued_af(S, cols_ok, M, order, yg, xe)
% Cued autofocus on one slice. S [ng x nce x Q]: sub-aperture images of the
% slice (imaged wider), cols_ok its kept columns. Candidates: CFAR crossings
% of the navigation-only image above M.cued_pre_dB, one per guard box. Each
% is refocused by sar_autofocus_poly over the rows within reach of its CFAR
% window and the whole slice along track, and re-tested: C.post is the
% largest CFAR statistic within M.cued_pad of it in the refocused window.
    guard = M.cfar_guard; train = M.cfar_train; pad = M.cued_pad;
    [ng, nce, Q] = size(S);
    P = abs(sum(S, 3)).^2;
    rw = P ./ ca_image(P, guard, train);
    Rt = guard + train;
    mask = false(ng, nce); mask((1 + Rt(1)):(ng - Rt(1)), cols_ok) = true;
    idx = find(mask & rw > 10^(M.cued_pre_dB / 10));
    [r, c] = ind2sub([ng, nce], idx);
    [~, o] = sort(P(idx), 'descend'); r = r(o); c = c(o); idx = idx(o);
    keep = true(size(r));
    for i = 1:numel(r)
        if ~keep(i), continue; end
        s = (i+1):numel(r);
        keep(s(keep(s) & abs(r(s) - r(i)) <= guard(1) & abs(c(s) - c(i)) <= guard(2))) = false;
    end
    r = r(keep); c = c(keep); idx = idx(keep);
    n = numel(r);
    C.y = zeros(n, 1); C.x = zeros(n, 1); C.pre = rw(idx); C.post = zeros(n, 1);
    for i = 1:n
        rows = max(1, r(i) - Rt(1) - pad(1)):min(ng, r(i) + Rt(1) + pad(1));
        B = reshape(S(rows, :, :), [], Q);
        phi = sar_autofocus_poly(B, order);
        Pw = abs(reshape(B * exp(1i * phi), numel(rows), nce)).^2;
        rr = Pw ./ ca_image(Pw, guard, train);
        box = false(size(Pw));
        box(abs(rows - r(i)) <= pad(1), abs((1:nce) - c(i)) <= pad(2)) = true;
        rr(~box | isnan(rr)) = -inf;
        [C.post(i), k] = max(rr(:));
        [a, b] = ind2sub(size(Pw), k);
        Lw = 10 * log10(Pw + realmin);
        dg = 0; dc = 0;
        if a > 1 && a < numel(rows), dg = parab3(Lw(a - 1, b), Lw(a, b), Lw(a + 1, b)); end
        if b > 1 && b < nce, dc = parab3(Lw(a, b - 1), Lw(a, b), Lw(a, b + 1)); end
        C.y(i) = yg(rows(a)) + dg * M.px(1);
        C.x(i) = xe(b) + dc * M.px(2);
    end
end

function tex = make_texture(M, nu, Lc, m)
% Ground texture for K-distributed clutter: a Gaussian random field with
% correlation exp(-r^2/Lc^2), mapped to a Gamma(nu, 1/nu) marginal (mean 1,
% variance 1/nu) on a 0.5 m grid. It has its own seed per mission, so every
% pass of a mission sees the same ground, and the speckle, noise and sway
% draws stay those of the Rayleigh run.
    s = rng;
    rng(3000 + m);
    d = 0.5;
    tex.x = (M.area(1, 1) - 40):d:(M.area(1, 2) + 40);
    tex.y = ((M.area(2, 1) - 30):d:(M.area(2, 2) + 30)).';
    k = -ceil(2 * Lc / d):ceil(2 * Lc / d);
    h = exp(-2 * (k * d).^2 / Lc^2);            % its autocorrelation is exp(-r^2/Lc^2)
    g = conv2(h, h, randn(numel(tex.y), numel(tex.x)), 'same');
    g = g / std(g(:));
    tex.tau = gammaincinv(0.5 * erfc(-g / sqrt(2)), nu) / nu;
    rng(s);
end

function A = append_cands(A, C)
    A.y = [A.y; C.y]; A.x = [A.x; C.x]; A.pre = [A.pre; C.pre]; A.post = [A.post; C.post];
end

function scene = make_scene(M)
% As search_mission: with the same seed, the same scene.
    cls = [repmat({'Survivor'}, 1, 8), repmat({'Vehicle'}, 1, 4), repmat({'Debris'}, 1, 8)];
    rcs = containers.Map({'Survivor', 'Vehicle', 'Debris'}, {1, 5, 0.3});
    P = zeros(2, 0);
    while size(P, 2) < numel(cls)
        p = M.area(:, 1) + [0.03; 0.03] .* diff(M.area, 1, 2) + rand(2, 1) .* (0.94 * diff(M.area, 1, 2));
        if isempty(P) || min(vecnorm(P - p)) >= 25
            P(:, end+1) = p; %#ok<AGROW>
        end
    end
    scene = struct('cls', cls, 'pos', num2cell(P, 1), 'rcs', cellfun(@(c) rcs(c), cls, 'UniformOutput', false));
end

function f = make_nav(~, sigma)
% As search_mission: residual 3D navigation error, per axis six sinusoids
% (0.3-5 Hz), RMS sigma.
    fr = 0.3 + 4.7 * rand(3, 6);
    ph = 2 * pi * rand(3, 6);
    a = sigma * sqrt(2 / 6);
    f = @(t) a * [sum(sin(2 * pi * fr(1, :).' * t(:).' + ph(1, :).'), 1); ...
                  sum(sin(2 * pi * fr(2, :).' * t(:).' + ph(2, :).'), 1); ...
                  sum(sin(2 * pi * fr(3, :).' * t(:).' + ph(3, :).'), 1)];
end

% ------------------------------------------------------------------ analysis

function analyze(out_dir, raw_dir, dry, sfx, tag)
    cfg = strip_cfg();
    M = strip_geometry(cfg);
    files = dir(fullfile(raw_dir, 'strip_m*_lane*.mat'));
    files = files(~contains({files.name}, '_tmp'));
    cache_fp = cache_fingerprint(struct('cfg', cfg, 'tag', tag), 'strip_mission');
    for fi = 1:numel(files)
        [ok, why] = cache_matches(fullfile(raw_dir, files(fi).name), cache_fp);
        if ~ok
            error('strip_mission:StaleCache', '%s: %s. Run the workers again (stale lanes are re-simulated).', ...
                files(fi).name, why);
        end
    end
    ml = cell2mat(arrayfun(@(f) sscanf(f.name, 'strip_m%d_lane%d.mat').', files, 'UniformOutput', false));
    missions = unique(ml(:, 1)).';
    configs = {'ideal navigation', '3 mm, no autofocus', '3 mm, autofocus everywhere', '3 mm, gated autofocus', ...
        '3 mm, cued autofocus'};
    classes = {'Survivor', 'Vehicle', 'Debris'};
    af_g = cfg.sar_af_gammas; nA = numel(af_g); nC = numel(configs);
    iaf = 5;                                    % the autofocus configuration reported first
    icued = 5;
    ncs = round(M.slice / M.px(2));
    gate_stat = struct('m', {}, 'li', {}, 'ia', {}, 'n_free', {}, 'n_free_on', {}, 'tgt_cls', {}, 'tgt_on', {});
    pfs = cfg.cfar_Pfa * [1, 0.5];              % per look: single coverage, and each of two looks
    gate = [1.5, 3];
    train = [8, 8];
    hedges = 0:0.01:200;
    t0 = tic;

    % pass 1: the CFAR guard, frozen from the independent calibration scene
    % (strip_mission('guard')), never fitted on the missions being scored
    gfile = fullfile(out_dir, 'strip_guard_calibration.mat');
    if ~exist(gfile, 'file')
        error('strip_mission:Guard', 'Run strip_mission(''guard'') first.');
    end
    G = load(gfile, 'guard');
    if ~isequal(G.guard, M.cfar_guard)
        error('strip_mission:Guard', 'The calibration scene gives guard %s, strip_geometry freezes %s.', ...
            mat2str(G.guard), mat2str(M.cfar_guard));
    end
    guard = M.cfar_guard;
    Rt = guard + train;
    fprintf('CFAR guard %s pixels (%.2f m x %.2f m), frozen from the calibration scene; training %s\n', mat2str(guard), ...
        guard(1) * M.px(1), guard(2) * M.px(2), mat2str(train));

    % pass 2: histograms of the target-free CFAR statistic, and candidates
    nm = max(missions);
    H = zeros(nm, nC, nA, numel(hedges) - 1);
    cand = struct('fi', {}, 'ic', {}, 'ia', {}, 'P', {}, 'ratio', {}, 'y', {}, 'x', {});
    lanes = struct('m', {}, 'li', {}, 'k', {}, 'area', {}, 'xr', {}, 'resid0', {}, 'resid', {}, 'tblk', {});
    looks = struct('m', {}, 'li', {}, 't', {}, 'cls', {}, 'rcs', {}, 'pos', {}, 'rho', {}, 'scr', {}, ...
        'hit', {}, 'err', {}, 'dpos', {}, 'ratio', {}, 'pre15', {}, 'post15', {});
    cx = cell(1, numel(files));                 % target-free cued candidates (gamma -15), per lane
    fig = struct();
    scenes = cell(1, nm);
    for fi = 1:numel(files)
        D = load(fullfile(raw_dir, files(fi).name));
        m = D.meta.m; li = D.meta.li;
        scenes{m} = D.scene;
        xg = D.xg; yg = D.yg;
        ng = numel(yg); nc = numel(xg);
        rows = (1 + Rt(1)):(ng - Rt(1)); cols = (1 + Rt(2)):(nc - Rt(2));
        tested = false(ng, nc); tested(rows, cols) = true;
        nominal = tested & (yg >= M.nom_lo(li) & yg < M.nom_hi(li)) & (xg >= M.area(1, 1) & xg < M.area(1, 2));
        lanes(fi).m = m; lanes(fi).li = li; lanes(fi).k = M.k(li);
        lanes(fi).area = nnz(nominal) * prod(M.px);
        lanes(fi).xr = [xg(cols(1)), xg(cols(end))];
        lanes(fi).resid0 = D.meta.resid0; lanes(fi).resid = D.meta.resid; lanes(fi).tblk = D.meta.tblk;
        mu_c = mean(abs(double(D.ideal(:, :, 2))).^2, 2);      % clutter power per row at gamma_ref
        inside = @(C) C.y >= M.nom_lo(li) & C.y < M.nom_hi(li) & C.x >= M.area(1, 1) & C.x < M.area(1, 2);
        cx{fi} = D.cuedX.post(inside(D.cuedX));
        for ic = 1:nC
            for ia = 1:nA
                gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
                if ic == icued
                    C = D.cued(ia);
                    cand(end + 1) = struct('fi', fi, 'ic', ic, 'ia', ia, 'P', C.post, 'ratio', C.post, ...
                        'y', C.y, 'x', C.x); %#ok<AGROW>
                    continue;
                end
                switch ic
                    case 1
                        It = double(D.ideal(:, :, 1)); X = sqrt(gr) * double(D.ideal(:, :, 2)) + double(D.ideal(:, :, 3));
                    case 2
                        It = double(D.err(:, :, 1)); X = sqrt(gr) * double(D.err(:, :, 2)) + double(D.err(:, :, 3));
                    case 3
                        It = double(D.af_t(:, :, ia)); X = double(D.af_x(:, :, ia));
                    case 4
                        It = double(D.err(:, :, 1)); X = sqrt(gr) * double(D.err(:, :, 2)) + double(D.err(:, :, 3));
                        Zn = abs(It + X).^2;
                        Zn = Zn ./ median(Zn, 2);           % navigation-only image over its row median
                        be = D.meta.bedge;
                        on = false(numel(be) - 1, nc / ncs);
                        for j = 1:nc / ncs
                            cj = (j - 1) * ncs + (1:ncs);
                            for b = 1:numel(be) - 1
                                rb = (be(b) + 1):be(b + 1);
                                if 10 * log10(max(Zn(rb, cj), [], 'all')) > M.af_gate_dB
                                    on(b, j) = true;
                                    It(rb, cj) = double(D.af_t(rb, cj, ia));
                                    X(rb, cj) = double(D.af_x(rb, cj, ia));
                                end
                            end
                        end
                        tb = D.meta.tblk;
                        is_t = false(size(on));
                        is_t(sub2ind(size(on), tb(:, 2), tb(:, 1))) = true;
                        gate_stat(end + 1) = struct('m', m, 'li', li, 'ia', ia, 'n_free', nnz(~is_t), ...
                            'n_free_on', nnz(on & ~is_t), 'tgt_cls', {{D.scene(tb(:, 3)).cls}}, ...
                            'tgt_on', on(sub2ind(size(on), tb(:, 2), tb(:, 1))).'); %#ok<AGROW>
                end
                Px = abs(X).^2;
                rx = Px ./ ca_image(Px, guard, train);
                H(m, ic, ia, :) = squeeze(H(m, ic, ia, :)).' + histcounts(rx(tested), hedges);
                Pw = abs(It + X).^2;
                rw = Pw ./ ca_image(Pw, guard, train);
                idx = find(tested & rw > 8);
                [r, cc] = ind2sub([ng, nc], idx);
                Lw = 10 * log10(Pw + realmin);
                dg = parab3(Lw(sub2ind([ng nc], r - 1, cc)), Lw(idx), Lw(sub2ind([ng nc], r + 1, cc)));
                dc = parab3(Lw(sub2ind([ng nc], r, cc - 1)), Lw(idx), Lw(sub2ind([ng nc], r, cc + 1)));
                cand(end + 1) = struct('fi', fi, 'ic', ic, 'ia', ia, 'P', Pw(idx), 'ratio', rw(idx), ...
                    'y', yg(r) + M.px(1) * dg, 'x', xg(cc).' + M.px(2) * dc); %#ok<AGROW>
                if m == min(missions) && M.k(li) == 2 && ic == 4 && af_g(ia) == -15    % the gated-AF mosaic
                    fig.img = single(10 * log10(Pw ./ mean(Px, 2)));
                    fig.xg = xg; fig.yg = yg; fig.m = m; fig.li = li; fig.fi = fi;
                end
            end
        end
        % the targets this lane covers (nominal strip), with their SCR under ideal navigation
        for t = 1:numel(D.scene)
            p = D.scene(t).pos;
            if p(2) < M.nom_lo(li) || p(2) >= M.nom_hi(li) || p(1) < lanes(fi).xr(1) + gate(2) || p(1) > lanes(fi).xr(2) - gate(2)
                continue;
            end
            rr = abs(yg - p(2)) <= 2; cc = abs(xg - p(1)) <= 1;
            pk = max(abs(double(D.ideal(rr, cc, 1))).^2, [], 'all');
            scr = 10 * log10(pk / mean(mu_c(abs(yg - p(2)) <= 1)));
            C = D.cued(af_g == -15);
            g = abs(C.y - p(2)) <= gate(1) & abs(C.x - p(1)) <= gate(2);
            pre15 = NaN; post15 = NaN;
            if any(g), pre15 = max(C.pre(g)); post15 = max(C.post(g)); end
            looks(end + 1) = struct('m', m, 'li', li, 't', t, 'cls', D.scene(t).cls, 'rcs', D.scene(t).rcs, ...
                'pos', p, 'rho', p(2) - M.lane_y(li), 'scr', scr, 'hit', false(nC, nA, 2), 'err', nan(nC, nA, 2), ...
                'dpos', nan(2, nC, nA, 2), 'ratio', nan(nC, nA, 2), 'pre15', pre15, 'post15', post15); %#ok<AGROW>
        end
        fprintf('  %s: %d x %d, %.4f km^2 nominal, %d candidates (%.0f s)\n', files(fi).name, ng, nc, ...
            lanes(fi).area / 1e6, sum(arrayfun(@(c) numel(c.P), cand([cand.fi] == fi))), toc(t0));
    end

    % thresholds: CCDF of the target-free statistic, leave one mission out
    alpha = nan(nm, nC, nA, numel(pfs));
    lane_m = [lanes.m];
    for m = missions
        others = setdiff(missions, m);
        if isempty(others) || dry, others = missions; end
        % cued autofocus: threshold from the target-free candidates of the other
        % missions, for M.cued_fa_km2 per km^2 searched (half of it per look in
        % double coverage); the same at every gamma, since target-free images
        % differ between them only by the receiver noise, 35-45 dB down
        v = cat(1, cx{ismember(lane_m, others)});
        A_img = sum([lanes(ismember(lane_m, others)).area]) / 1e6;
        for ip = 1:numel(pfs)
            alpha(m, icued, :, ip) = tail_threshold(v, M.cued_fa_km2 * (pfs(ip) / pfs(1)) * A_img);
        end
        for ic = setdiff(1:nC, icued)
            for ia = 1:nA
                h = squeeze(sum(H(others, ic, ia, :), 1)).';
                ccdf = fliplr(cumsum(fliplr(h))) / sum(h);      % P(ratio >= left bin edge)
                for ip = 1:numel(pfs)
                    k = find(ccdf >= pfs(ip), 1, 'last');
                    if k < numel(ccdf) && ccdf(k + 1) > 0
                        f = (log(ccdf(k)) - log(pfs(ip))) / (log(ccdf(k)) - log(ccdf(k + 1)));
                        alpha(m, ic, ia, ip) = hedges(k) + f * (hedges(k + 1) - hedges(k));
                    else
                        alpha(m, ic, ia, ip) = hedges(k + 1);
                    end
                end
            end
        end
    end
    for ic = 1:nC
        fprintf('alpha, %-20s: %s dB at P_fa %s (gamma %s)\n', configs{ic}, ...
            mat2str(round(10 * log10(squeeze(mean(alpha(missions, ic, :, :), 1))), 2)), mat2str(pfs), mat2str(af_g));
    end

    % pass 3: detections, association, false alarms
    fa = zeros(numel(files), nC, nA, numel(pfs));
    fa_pos = cell(numel(files), nC, nA, numel(pfs));
    for fi = 1:numel(files)
        m = lanes(fi).m; li = lanes(fi).li;
        tl = find([looks.m] == m & [looks.li] == li);
        scene_pos = [scenes{m}.pos];                     % every target of the mission
        for ic = 1:nC
            for ia = 1:nA
                C = cand([cand.fi] == fi & [cand.ic] == ic & [cand.ia] == ia);
                for ip = 1:numel(pfs)
                    a = alpha(m, ic, ia, ip);
                    s = C.ratio > a;
                    [det, ~] = nms(C.y(s), C.x(s), C.P(s), C.ratio(s), guard .* M.px);
                    assoc = false(size(det.y));
                    for u = tl
                        g = abs(det.y - looks(u).pos(2)) <= gate(1) & abs(det.x - looks(u).pos(1)) <= gate(2);
                        if any(g)
                            gi = find(g);
                            [~, b] = max(det.P(gi));
                            b = gi(b);
                            looks(u).hit(ic, ia, ip) = true;
                            looks(u).dpos(:, ic, ia, ip) = [det.y(b) - looks(u).pos(2); det.x(b) - looks(u).pos(1)];
                            looks(u).err(ic, ia, ip) = hypot(det.y(b) - looks(u).pos(2), det.x(b) - looks(u).pos(1));
                            looks(u).ratio(ic, ia, ip) = det.ratio(b);
                            assoc = assoc | g;
                        end
                    end
                    % detections near any target of the scene (e.g. just outside this lane's strip) are not false alarms
                    for u = 1:size(scene_pos, 2)
                        assoc = assoc | (abs(det.y - scene_pos(2, u)) <= gate(1) & abs(det.x - scene_pos(1, u)) <= gate(2));
                    end
                    inside = det.y >= M.nom_lo(li) & det.y < M.nom_hi(li) & det.x >= M.area(1, 1) & det.x < M.area(1, 2);
                    fa(fi, ic, ia, ip) = nnz(~assoc & inside);
                    fa_pos{fi, ic, ia, ip} = [det.x(~assoc & inside), det.y(~assoc & inside)];
                end
            end
        end
    end

    % summaries: single coverage (even lanes, P_fa 1e-6) and double coverage
    % (all lanes, each look at P_fa 5e-7, a target counts if either look finds it)
    single_l = M.single([lanes.li]);
    sl = ismember([looks.li], find(M.single));
    tid = [looks.m] * 100 + [looks.t];
    ut = unique(tid);
    Pd = nan(numel(classes), nC, nA, 3); N = zeros(1, numel(classes));
    med_err = nan(size(Pd)); rms_err = nan(size(Pd));
    for k = 1:numel(classes)
        for ic = 1:nC
            for ia = 1:nA
                % single coverage
                L1 = looks(sl & strcmp({looks.cls}, classes{k}));
                h1 = arrayfun(@(l) l.hit(ic, ia, 1), L1);
                e1 = arrayfun(@(l) l.err(ic, ia, 1), L1);
                Pd(k, ic, ia, 1) = mean(h1); N(k) = numel(L1);
                med_err(k, ic, ia, 1) = median(e1(h1)); rms_err(k, ic, ia, 1) = sqrt(mean(e1(h1).^2));
                % double coverage, per look P_fa pfs(ip)
                for ip = 1:2
                    hh = []; ee = [];
                    for u = ut(strcmp(arrayfun(@(t) looks(find(tid == t, 1)).cls, ut, 'UniformOutput', false), classes{k}))
                        Lu = looks(tid == u);
                        hl = arrayfun(@(l) l.hit(ic, ia, ip), Lu);
                        hh(end + 1) = any(hl); %#ok<AGROW>
                        if any(hl)
                            d = mean(cell2mat(arrayfun(@(l) l.dpos(:, ic, ia, ip), Lu(hl), 'UniformOutput', false)), 2);
                            ee(end + 1) = hypot(d(1), d(2)); %#ok<AGROW>
                        end
                    end
                    Pd(k, ic, ia, 4 - ip) = mean(hh);         % column 2: 5e-7 per look, column 3: 1e-6
                    med_err(k, ic, ia, 4 - ip) = median(ee); rms_err(k, ic, ia, 4 - ip) = sqrt(mean(ee.^2));
                end
            end
        end
    end
    area1 = sum([lanes(single_l).area]);                  % ground searched, single coverage
    area2 = sum([lanes.area]);                            % imagery, double coverage
    FA = zeros(nC, nA, 3);
    FA(:, :, 1) = squeeze(sum(fa(single_l, :, :, 1), 1));
    FA(:, :, 2) = squeeze(sum(fa(:, :, :, 2), 1));
    FA(:, :, 3) = squeeze(sum(fa(:, :, :, 1), 1));
    cover = {'single coverage (P_fa 1e-6)', 'double coverage (2 x 5e-7)', 'double coverage (2 x 1e-6)'};
    fa_km2 = FA ./ reshape([area1, area1, area1], 1, 1, 3) * 1e6;
    % per look, near vs far half of the swath (single-coverage lanes)
    near_half = [looks.rho] < (M.near + M.far) / 2;
    Pd_half = nan(numel(classes), 2);
    for k = 1:numel(classes)
        for hf = 1:2
            sel = strcmp({looks.cls}, classes{k}) & (near_half == (hf == 1));
            Pd_half(k, hf) = mean(arrayfun(@(l) l.hit(iaf, af_g == -15, 1), looks(sel)));
        end
    end
    % cued-tile mission (search_mission) on the same scenes, for comparison:
    % target by target, single coverage (rows: cued hit, cued miss; columns:
    % strip hit, strip miss), per configuration, gamma = -15 dB
    ia15 = find(af_g == -15);
    Pd_cued = []; paired = nan(2, 2, nC);
    if exist(fullfile(out_dir, 'search_mission.mat'), 'file')
        S = load(fullfile(out_dir, 'search_mission.mat'), 'Pd', 'rec');
        Pd_cued = S.Pd;
        paired = zeros(2, 2, nC);
        for u = find(sl)
            r = find([S.rec.mission] == looks(u).m & arrayfun(@(q) norm(q.pos - looks(u).pos) < 1e-6, S.rec), 1);
            if isempty(r), continue; end
            for ic = 1:nC
                a = 2 - S.rec(r).hit(min(ic, 3), ia15); b = 2 - looks(u).hit(ic, ia15, 1);
                paired(a, b, ic) = paired(a, b, ic) + 1;
            end
        end
        for ic = 1:nC
            fprintf('Cued tiles vs whole strip (single), %-20s: both %d, cued only %d, strip only %d, neither %d\n', ...
                configs{ic}, paired(1, 1, ic), paired(1, 2, ic), paired(2, 1, ic), paired(2, 2, ic));
        end
    end
    % false alarms within 10 m of a target (its sidelobes, or clutter around it)
    fa_near = zeros(nC, nA, 2);
    for fi = 1:numel(lanes)
        tp = [scenes{lanes(fi).m}.pos];
        for ic = 1:nC
            for ia = 1:nA
                for ip = 1:2
                    q = fa_pos{fi, ic, ia, ip};
                    for u = 1:size(q, 1)
                        fa_near(ic, ia, ip) = fa_near(ic, ia, ip) + (min(vecnorm(tp - q(u, :).')) <= 10);
                    end
                end
            end
        end
    end
    for ic = 1:nC
        fprintf('False alarms within 10 m of a target, %-20s: %s of %s (single), %s of %s (per look at 5e-7)\n', configs{ic}, ...
            mat2str(fa_near(ic, :, 1)), mat2str(squeeze(sum(fa(single_l, ic, :, 1), 1)).'), ...
            mat2str(fa_near(ic, :, 2)), mat2str(squeeze(sum(fa(:, ic, :, 2), 1)).'));
    end
    % signal-to-clutter ratio of a 1 m^2 target across the swath (ideal navigation, gamma = -15 dB)
    scr1 = [looks.scr] - 10 * log10([looks.rcs]);
    fprintf('SCR of a 1 m^2 target (ideal navigation, gamma -15): near half median %.1f dB, far half %.1f dB, all %.1f dB (%d looks)\n', ...
        median(scr1(near_half)), median(scr1(~near_half)), median(scr1), numel(scr1));
    % double coverage: targets found by one look only, by both
    nboth = zeros(numel(classes), 1); n_one = nboth; nall = nboth;
    for k = 1:numel(classes)
        for u = ut
            Lu = looks(tid == u);
            if ~strcmp(Lu(1).cls, classes{k}), continue; end
            n = sum(arrayfun(@(l) l.hit(iaf, ia15, 2), Lu));
            nall(k) = nall(k) + 1; nboth(k) = nboth(k) + (n == 2); n_one(k) = n_one(k) + (n == 1);
        end
        fprintf('Double coverage, %-9s (%s, gamma -15, 5e-7 per look): found by both looks %d, by one %d, of %d\n', ...
            classes{k}, configs{iaf}, nboth(k), n_one(k), nall(k));
    end
    for k = 1:numel(classes)
        for ic = 1:nC
            fprintf('%-9s (%2d) %-20s P_d single %s | double %s | double at 1e-6 %s | median err %s cm\n', classes{k}, N(k), ...
                configs{ic}, mat2str(squeeze(Pd(k, ic, :, 1)).', 2), mat2str(squeeze(Pd(k, ic, :, 2)).', 2), ...
                mat2str(squeeze(Pd(k, ic, :, 3)).', 2), mat2str(round(100 * squeeze(med_err(k, ic, ia15, :)).')));
        end
    end
    for ic = 1:nC
        fprintf('False alarms, %-20s: single %s | double %s | double at 1e-6 %s (gamma %s)\n', configs{ic}, ...
            mat2str(FA(ic, :, 1)), mat2str(FA(ic, :, 2)), mat2str(FA(ic, :, 3)), mat2str(af_g));
    end
    fprintf('Ground searched %.4f km^2 (%d missions); imagery %.4f km^2 in single, %.4f km^2 in double coverage\n', ...
        area1 / 1e6, numel(missions), area1 / 1e6, area2 / 1e6);
    fprintf('Flight: single coverage %.0f s, double coverage %.0f s (turn radius %.1f m)\n', M.duration_single, ...
        M.duration, M.turn_radius);
    fprintf('P_d per look with autofocus, gamma -15, near / far half of the swath: %s\n', mat2str(Pd_half, 2));
    % autofocus: phase error left in the blocks whose core holds a target, per
    % class, and in the target-free blocks (where nothing can be estimated)
    af_res = struct('cls', {}, 'before', {}, 'after', {});
    free0 = []; free1 = [];
    for fi = 1:numel(lanes)
        tb = lanes(fi).tblk;
        R0 = lanes(fi).resid0; R1 = lanes(fi).resid(:, :, ia15);
        mask = false(size(R0));
        for u = 1:size(tb, 1)
            mask(tb(u, 1), tb(u, 2)) = true;
            af_res(end + 1) = struct('cls', scenes{lanes(fi).m}(tb(u, 3)).cls, 'before', R0(tb(u, 1), tb(u, 2)), ...
                'after', R1(tb(u, 1), tb(u, 2))); %#ok<AGROW>
        end
        free0 = [free0; R0(~mask)]; free1 = [free1; R1(~mask)]; %#ok<AGROW>
    end
    resid0 = free0; resid15 = free1;
    for k = 1:numel(classes)
        a = af_res(strcmp({af_res.cls}, classes{k}));
        if isempty(a), continue; end
        fprintf('Autofocus, blocks holding a %s (%d): phase error median %.2f -> %.2f rad (gamma -15), %.0f %% below pi/4\n', ...
            classes{k}, numel(a), median([a.before]), median([a.after]), 100 * mean([a.after] < pi / 4));
    end
    fprintf('Autofocus, target-free blocks (%d): %.2f -> %.2f rad (nothing to focus on)\n', numel(free0), ...
        median(free0), median(free1));
    % gated autofocus: how often it is applied
    gs = gate_stat([gate_stat.ia] == ia15);
    % cued autofocus: what the prescreen catches, and what refocusing gains
    for k = 1:numel(classes)
        L1 = looks(sl & strcmp({looks.cls}, classes{k}));
        pre = [L1.pre15]; post = [L1.post15];
        fprintf('Cued autofocus, %-9s (single, gamma -15): prescreened %.2f; statistic navigation-only %.1f -> refocused %.1f dB (median)\n', ...
            classes{k}, mean(~isnan(pre)), 10 * log10(median(pre(~isnan(pre)))), 10 * log10(median(post(~isnan(post)))));
    end
    vx = cat(1, cx{:});
    fprintf('Cued autofocus, target-free candidates: %.0f per km^2 prescreened; refocused statistic above 12.7 / 14 / 15 dB: %d / %d / %d\n', ...
        numel(vx) / (sum([lanes.area]) / 1e6), nnz(vx > 10^1.27), nnz(vx > 10^1.4), nnz(vx > 10^1.5));
    fprintf('Gated autofocus (gamma -15): applied to %.1f %% of target-free blocks', ...
        100 * sum([gs.n_free_on]) / sum([gs.n_free]));
    gate_cls = cat(2, gs.tgt_cls); gate_on = cat(2, gs.tgt_on);
    for k = 1:numel(classes)
        g = strcmp(gate_cls, classes{k});
        fprintf('; to %.0f %% of blocks holding a %s', 100 * mean(gate_on(g)), classes{k});
    end
    fprintf('\n');
    if isfield(fig, 'fi')
        fig.looks = looks([looks.m] == fig.m & [looks.li] == fig.li);
        fig.fa = fa_pos{fig.fi, iaf, ia15, 1};
        fig.alpha = alpha(fig.m, iaf, ia15, 1);
    end
    out_name = ['strip_mission', sfx, '.mat'];
    if dry, out_name = ['strip_mission_dry', sfx, '.mat']; end
    save(fullfile(out_dir, out_name), 'Pd', 'N', 'med_err', 'rms_err', 'FA', 'fa_km2', 'area1', 'area2', 'cover', ...
        'classes', 'configs', 'af_g', 'alpha', 'pfs', 'guard', 'train', 'gate', 'looks', 'lanes', 'M', 'Pd_half', ...
        'Pd_cued', 'paired', 'fa_near', 'scr1', 'missions', 'fig', 'resid0', 'resid15', 'af_res', 'scenes', ...
        'iaf', 'gate_stat', 'fa_pos', 'icued');
    fprintf('strip_mission analysis complete (%.1f min).\n', toc(t0) / 60);
end

function a = tail_threshold(v, n_target)
% Threshold above which n_target of the values v are expected: a log-linear
% fit of the number of values above each value, over the upper tail.
    v = sort(v(:), 'descend');
    k = (1:numel(v)).';
    lo = max(1, floor(n_target / 3));
    hi = min(numel(v), max(ceil(30 * n_target), lo + 5));
    sel = k >= lo & k <= hi;
    if nnz(sel) < 3 || numel(unique(v(sel))) < 2
        a = max([v; 0]);                        % too few values to fit (dry run)
        return;
    end
    pf = polyfit(v(sel), log(k(sel)), 1);
    a = (log(n_target) - pf(2)) / pf(1);
end

function [det, keep] = nms(y, x, P, ratio, box)
% Greedy non-maximum suppression: the strongest crossing in each box.
    [~, o] = sort(P, 'descend');
    y = y(o); x = x(o); P = P(o); ratio = ratio(o);
    keep = true(size(P));
    for i = 1:numel(P)
        if ~keep(i), continue; end
        s = (i + 1):numel(P);
        keep(s(keep(s) & abs(y(s) - y(i)) <= box(1) & abs(x(s) - x(i)) <= box(2))) = false;
    end
    det.y = y(keep); det.x = x(keep); det.P = P(keep); det.ratio = ratio(keep);
end

function est = ca_image(P, guard, train)
% Cell-averaging estimate over the training ring (as sar_cfar_eval).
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
% Sub-pixel peak offsets from log power at the peak and its two neighbours.
    den = ym - 2 * y0 + yp;
    d = 0.5 * (ym - yp) ./ den;
    d(~(den < 0) | abs(d) > 0.5) = 0;
end
