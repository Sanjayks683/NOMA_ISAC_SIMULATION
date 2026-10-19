function search_mission(part)
% SEARCH_MISSION A full search pattern over a debris field, stationary-target mode.
%
%   search_mission(m)         - mission m (random scene m): simulate a
%                               focused 0.2 s image of every target's tile at
%                               the moment the UAV passes abeam of it; raw
%                               images to tempdir
%   search_mission('analyze') - detection, localisation and false alarms
%                               over all simulated missions, and the
%                               coverage map; results/search_mission.mat.
%                               Refuses mission files made by another
%                               configuration or code version
%                               (cache_fingerprint / cache_matches)
%   search_mission('plot')    - figure (plot_studies('mission'))
%
%   Scene: a 400 m x 348 m area of rough ground (gamma = -15 dB; -20 and
%   -10 dB are also evaluated) with 8 survivors (1 m^2), 4 vehicles (5 m^2)
%   and 8 pieces of debris (0.3 m^2) at random positions at least 25 m apart.
%   Flight: 50 m altitude, 15 m/s, a lawnmower of four side-looking passes.
%   The transmit sector looks +y; its 15 deg elevation beam covers ground
%   ranges 81.6-168.9 m, so each pass images an 87.3 m strip and the passes
%   are 87.3 m apart, alternating +x and -x. Legs run 40 m beyond the area
%   each side; the turns between them are half-circles.
%   Navigation: the UAV's residual 3D position error after GNSS/INS is a
%   smooth random sway, 3 mm RMS per axis (six sinusoids per axis,
%   0.3-5 Hz); each tile sees its projection on the line of sight.
%   Every target's tile is imaged three ways: ideal navigation, 3 mm error
%   without autofocus, 3 mm error with autofocus (sar_autofocus, order 6).
%   The CFAR threshold factors come from sar_study's side-looking Survivor
%   tile (calibrated over 40 intervals with the same geometry class); the
%   false alarms are counted here, in each tile's target-free image.

    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    raw_dir = fullfile(tempdir, 'noma_isac_sar');
    if ~exist(raw_dir, 'dir'), mkdir(raw_dir); end
    if ischar(part)
        switch part
            case 'analyze'
                analyze(out_dir, raw_dir);
            case 'plot'
                plot_studies('mission');
        end
        return;
    end
    rehash toolboxreset;
    maxNumCompThreads(2);
    t_all = tic;
    m = part;
    cfg = mission_cfg();
    cache_fp = cache_fingerprint(cfg, 'search_mission');
    M = mission_geometry(cfg);
    rng(2000 + m);
    scene = make_scene(M);
    nav = make_nav(M.duration, 3e-3);
    fprintf('Mission %d: %d targets, %d passes, %.0f s of flight, %.3f km^2\n', m, numel(scene), ...
        M.n_lanes, M.duration, prod(diff(M.area, 1, 2)) / 1e6);

    af_g = [-20, -15, -10];
    tiles = struct('cls', {}, 'pos', {}, 'rcs', {}, 'lane', {}, 't_abeam', {}, 'range', {}, 'img', {}, ...
        'af_t', {}, 'af_x', {}, 'af_c', {}, 'g', {}, 'c', {}, 'ground_res', {}, 'cross_res', {}, 'resid0', {}, 'resid', {});
    for i = 1:numel(scene)
        s = scene(i);
        k = min(floor(s.pos(2) / M.strip), M.n_lanes - 1);
        head = M.heading(k + 1);
        uav0 = [s.pos(1); M.lane_y(k + 1); cfg.uav_pos(3)];
        if head > 0
            t_ab = M.t_leg(k + 1) + (s.pos(1) - M.x_lo) / M.v;
        else
            t_ab = M.t_leg(k + 1) + (M.x_hi - s.pos(1)) / M.v;
        end
        c = cfg;
        c.uav_pos = uav0;
        c.uav_velocity = [head * M.v; 0; 0];
        c.sector_center_deg = [90, cfg.sector_center_deg(2)];
        c.array_axis = [-1; 0; 0];
        c.array_boresight = [0; 1; 0];
        pt = [s.pos; 0];
        los0 = (pt - uav0) / norm(pt - uav0);
        opts.nav_fun = @(tp) -los0.' * nav(t_ab + tp);
        opts.subap = cfg.sar_af_subap;
        tg.pos = pt; tg.rcs = s.rcs;
        o = sar_tile(c, tg, cfg.P_tx_dBm, opts);
        ng = numel(o.g); nc = numel(o.c);
        Q = size(o.sub, 2);
        tq = linspace(-1, 1, Q).';
        Al = [ones(Q, 1), tq];
        detr = @(v) v - Al * (Al \ v);
        Bt = double(o.sub(:, :, 1, 1)); Bc = double(o.sub(:, :, 1, 2)); Bn = double(o.sub(:, :, 1, 3));
        T.af_t = complex(zeros(ng, nc, numel(af_g), 'single')); T.af_x = T.af_t; T.af_c = T.af_t;
        T.resid = zeros(1, numel(af_g));
        for ia = 1:numel(af_g)
            gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
            Bx = sqrt(gr) * Bc + Bn;
            phi = sar_autofocus(Bt + Bx, 12, cfg.sar_af_order);
            T.af_t(:, :, ia) = reshape(Bt * exp(1i * phi), ng, nc);
            T.af_x(:, :, ia) = reshape(Bx * exp(1i * phi), ng, nc);
            T.af_c(:, :, ia) = reshape(Bx * exp(1i * sar_autofocus(Bx, 12, cfg.sar_af_order)), ng, nc);
            T.resid(ia) = sqrt(mean(detr(unwrap(angle(exp(1i * (phi + o.phi_err))))).^2));
        end
        tiles(i).cls = s.cls; tiles(i).pos = s.pos; tiles(i).rcs = s.rcs; tiles(i).lane = k + 1;
        tiles(i).t_abeam = t_ab; tiles(i).range = norm(pt - uav0);
        tiles(i).img = single(squeeze(o.img(:, :, 1, :, :)));     % beam: [ng nc case comp]
        tiles(i).af_t = T.af_t; tiles(i).af_x = T.af_x; tiles(i).af_c = T.af_c;
        tiles(i).g = o.g; tiles(i).c = o.c;
        tiles(i).ground_res = o.ground_res; tiles(i).cross_res = o.cross_res(1);
        tiles(i).resid0 = sqrt(mean(detr(unwrap(o.phi_err)).^2));
        tiles(i).resid = T.resid;
        fprintf('  %2d/%d %-8s at (%5.1f, %5.1f) m, pass %d, t = %5.1f s, R = %5.1f m, path-error phase %.2f rad -> AF residual %s rad (%.0f s)\n', ...
            i, numel(scene), s.cls, s.pos(1), s.pos(2), k + 1, t_ab, tiles(i).range, tiles(i).resid0, ...
            mat2str(round(T.resid, 2)), toc(t_all));
    end
    save(fullfile(raw_dir, sprintf('mission_%d.mat', m)), 'tiles', 'scene', 'M', 'af_g', 'cache_fp', '-v7.3');
    fprintf('search_mission(%d) complete (%.1f min).\n', m, toc(t_all) / 60);
end

function cfg = mission_cfg()
% The configuration every mission tile is simulated with: one focused
% 0.2 s interval, with the trajectory error applied over the same 0.2 s.
    cfg = parameters_config();
    cfg.sar_T_cpi = 0.2;
    cfg.sar_nav_T = 0.2;
end

function M = mission_geometry(cfg)
% Lawnmower of side-looking passes that tile the area with 87.3 m strips.
    h = cfg.uav_pos(3);
    dep = cfg.sector_center_deg(2) + [1, -1] * cfg.sector_beamwidth_deg(2) / 2;
    rho = h ./ tand(dep);                       % [near far] ground range of the beam
    M.near = rho(1); M.far = rho(2); M.strip = rho(2) - rho(1);
    M.area = [0, 400; 0, 4 * M.strip];          % [x; y] limits
    M.n_lanes = 4;
    M.v = norm(cfg.uav_velocity);
    M.x_lo = M.area(1, 1) - 40; M.x_hi = M.area(1, 2) + 40;
    M.lane_y = (0:M.n_lanes-1) * M.strip - M.near;
    M.heading = (-1).^(0:M.n_lanes-1);          % +x, -x, +x, -x
    leg = (M.x_hi - M.x_lo) / M.v;
    turn = pi * M.strip / 2 / M.v;
    M.t_leg = (0:M.n_lanes-1) * (leg + turn);
    M.duration = M.n_lanes * leg + (M.n_lanes - 1) * turn;
    M.leg_time = leg; M.turn_time = turn;
end

function scene = make_scene(M)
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
% Residual 3D navigation error: per axis six sinusoids (0.3-5 Hz), RMS sigma.
    fr = 0.3 + 4.7 * rand(3, 6);
    ph = 2 * pi * rand(3, 6);
    a = sigma * sqrt(2 / 6);                     % six unit sinusoids -> RMS sigma
    f = @(t) a * [sum(sin(2 * pi * fr(1, :).' * t(:).' + ph(1, :).'), 1); ...
                  sum(sin(2 * pi * fr(2, :).' * t(:).' + ph(2, :).'), 1); ...
                  sum(sin(2 * pi * fr(3, :).' * t(:).' + ph(3, :).'), 1)];
end

function analyze(out_dir, raw_dir)
    cfg = parameters_config();
    S = load(fullfile(out_dir, 'sar_study_4.mat'));        % side-looking Survivor calibration
    files = dir(fullfile(raw_dir, 'mission_*.mat'));
    if isempty(files)
        error('search_mission:NoMissions', 'No mission files in %s; run search_mission(1..6) first.', raw_dir);
    end
    cache_fp = cache_fingerprint(mission_cfg(), 'search_mission');
    for fi = 1:numel(files)
        [ok, why] = cache_matches(fullfile(raw_dir, files(fi).name), cache_fp);
        if ~ok
            error('search_mission:StaleCache', '%s: %s. Run that mission again.', files(fi).name, why);
        end
    end
    af_g = [-20, -15, -10];
    classes = {'Survivor', 'Vehicle', 'Debris'};
    configs = {'ideal navigation', '3 mm, no autofocus', '3 mm, autofocus'};
    iT = find(abs(S.T_list - 0.2) < 1e-9);
    in3 = find(abs(S.nav_rms - 3e-3) < 1e-6);
    nT = numel(S.T_list);
    rec = struct('mission', {}, 'cls', {}, 'pos', {}, 'range', {}, 'hit', {}, 'err', {}, 'scr', {}, 'resid0', {}, 'resid', {});
    fa = zeros(numel(configs), numel(af_g)); area = zeros(numel(configs), numel(af_g));
    Mg = [];
    scenes = {};
    for fi = 1:numel(files)
        D = load(fullfile(raw_dir, files(fi).name));
        Mg = D.M;
        mnum = sscanf(files(fi).name, 'mission_%d.mat');
        scenes{end+1} = D.scene; %#ok<AGROW>
        for i = 1:numel(D.tiles)
            T = D.tiles(i);
            ng = numel(T.g); nc = numel(T.c);
            i0 = find(abs(T.g) < 1e-9); j0 = find(abs(T.c) < 1e-9);
            geo.g = T.g; geo.c = T.c; geo.px = cfg.sar_pixel_m; geo.train = [8, 8]; geo.gate = [1.5, 3];
            Ib = abs(double(T.img(:, :, 1, 1))).^2;
            Ib = Ib / max(Ib(:));
            [rm, cm] = find(Ib >= 0.01);
            geo.guard = [max(abs(rm - i0)) + 1, max(abs(cm - j0)) + 1];
            R.hit = false(numel(configs), numel(af_g)); R.err = nan(numel(configs), numel(af_g));
            R.scr = nan(numel(configs), numel(af_g));
            mu_c = mean(mean(abs(double(T.img(:, :, 1, 2))).^2));
            for ia = 1:numel(af_g)
                gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
                iG = find(S.gammas == af_g(ia));
                a_cfg = [S.alpha(1, iT, iG), S.alpha(1, nT + in3, iG), S.alpha_af(in3, S.af_g == af_g(ia))];
                for ic = 1:numel(configs)
                    if ic < 3
                        It = double(T.img(:, :, ic, 1));
                        X = sqrt(gr) * double(T.img(:, :, ic, 2)) + double(T.img(:, :, ic, 3));
                        Xcal = X;
                    else
                        It = double(T.af_t(:, :, ia));
                        X = double(T.af_x(:, :, ia));
                        Xcal = double(T.af_c(:, :, ia));
                    end
                    r = sar_cfar_eval(It, X, Xcal, 1, geo, cfg.cfar_Pfa, a_cfg(ic));
                    R.hit(ic, ia) = r.hit;
                    R.err(ic, ia) = r.err;
                    pk = abs(It(max(i0-6, 1):min(i0+6, ng), max(j0-30, 1):min(j0+30, nc))).^2;
                    R.scr(ic, ia) = 10*log10(max(pk(:)) / (gr * mu_c));
                    fa(ic, ia) = fa(ic, ia) + r.fa_count;
                    area(ic, ia) = area(ic, ia) + r.tested_m2;
                end
            end
            rec(end+1) = struct('mission', mnum, 'cls', T.cls, 'pos', T.pos, 'range', T.range, 'hit', R.hit, ...
                'err', R.err, 'scr', R.scr, 'resid0', T.resid0, 'resid', T.resid); %#ok<AGROW>
        end
    end
    % summary tables
    Pd = nan(numel(classes), numel(configs), numel(af_g)); N = zeros(1, numel(classes));
    med_err = nan(size(Pd)); rms_err = nan(size(Pd));
    for k = 1:numel(classes)
        sel = strcmp({rec.cls}, classes{k});
        N(k) = nnz(sel);
        H = cat(3, rec(sel).hit);                 % [configs x gammas x n]
        E = cat(3, rec(sel).err);
        Pd(k, :, :) = mean(H, 3);
        for ic = 1:numel(configs)
            for ia = 1:numel(af_g)
                e = squeeze(E(ic, ia, :));
                e = e(squeeze(H(ic, ia, :)));
                med_err(k, ic, ia) = median(e);
                rms_err(k, ic, ia) = sqrt(mean(e.^2));
            end
        end
    end
    fa_km2 = fa ./ area * 1e6;
    % coverage prediction: SCR of a 1 m^2 target anywhere in the area, from
    % the resolution-cell clutter model scaled to the simulated tiles
    ideal_scr = arrayfun(@(r) r.scr(1, af_g == -15), rec);
    kappa = median(ideal_scr - arrayfun(@(r) scr_model(cfg, Mg, r.pos, rcs_of(r.cls)), rec));
    xg = linspace(Mg.area(1, 1), Mg.area(1, 2), 81);
    yg = linspace(Mg.area(2, 1), Mg.area(2, 2), 71);
    [XG, YG] = meshgrid(xg, yg);
    cov_scr = arrayfun(@(x, y) scr_model(cfg, Mg, [x; y], 1), XG, YG) + kappa;
    for k = 1:numel(classes)
        for ic = 1:numel(configs)
            fprintf('%-9s (%2d) %-20s P_d at gamma %s: %s | median position %s cm (RMS %s)\n', classes{k}, N(k), ...
                configs{ic}, mat2str(af_g), mat2str(squeeze(Pd(k, ic, :)).', 2), ...
                mat2str(round(100 * squeeze(med_err(k, ic, :)).')), mat2str(round(100 * squeeze(rms_err(k, ic, :)).')));
        end
    end
    for ic = 1:numel(configs)
        fprintf('False alarms, %-20s: %s in %.3f km^2 of target-free image per gamma -> %s per km^2\n', configs{ic}, ...
            mat2str(fa(ic, :)), area(ic, 1) / 1e6, mat2str(round(fa_km2(ic, :), 1)));
    end
    fprintf('Coverage model: SCR = model + %.1f dB (median over %d ideal tiles)\n', kappa, numel(rec));
    fprintf('Mission: %.3f km^2 in %.0f s (%.2f km^2/min)\n', prod(diff(Mg.area, 1, 2)) / 1e6, Mg.duration, ...
        prod(diff(Mg.area, 1, 2)) / 1e6 / (Mg.duration / 60));
    save(fullfile(out_dir, 'search_mission.mat'), 'rec', 'Pd', 'N', 'med_err', 'rms_err', 'fa', 'area', 'fa_km2', ...
        'classes', 'configs', 'af_g', 'Mg', 'scenes', 'kappa', 'XG', 'YG', 'cov_scr');
end

function s = scr_model(cfg, M, p, rcs)
% Predicted SCR (dB, before calibration) of a target at ground point p when
% imaged abeam from its pass: rcs / (sigma0 * ground cell), with the cell
% c/(2B)/cos(grazing) x lambda*R/(2*v*T).
    k = min(floor(p(2) / M.strip), M.n_lanes - 1);
    rho = p(2) - M.lane_y(k + 1);
    h = cfg.uav_pos(3);
    R = hypot(rho, h);
    psi = atand(h / rho);
    B = numel(cfg.sense_rows) * cfg.delta_f;
    cell_area = cfg.c / (2 * B) / cosd(psi) * cfg.lambda * R / (2 * M.v * 0.2);
    sigma0 = 10^(-15/10) * sind(psi);
    s = 10*log10(rcs / (sigma0 * cell_area));
end

function r = rcs_of(cls)
    switch cls
        case 'Survivor', r = 1;
        case 'Vehicle', r = 5;
        otherwise, r = 0.3;
    end
end
