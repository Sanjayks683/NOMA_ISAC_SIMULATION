function sar_study(part, num_cpi)
% SAR_STUDY Stationary-target mode in ground clutter, with autofocus.
%
%   sar_study(t)       - target t = 1, 2, 3 (Survivor, Vehicle, Debris): 40
%                        coherent intervals of its tile (sar_tile), then the
%                        analysis; summary to results/sar_study_<t>.mat. The
%                        raw images (~0.4 GB) go to tempdir, so the targets
%                        can run in parallel sessions and the analysis can be
%                        repeated without re-simulating.
%   sar_study(t + 3)   - the same target on a side-looking pass: the UAV
%                        flies along +y, across the sector instead of into
%                        it, so every target is 63-110 deg off the flight
%                        direction and the cross-range cell shrinks 2-7x
%   sar_study(t, n)    - n intervals instead of 40
%   sar_study(t, 0)    - analysis only, from the saved raw images; refused
%                        if they were made by another configuration or
%                        code version (cache_fingerprint / cache_matches)
%   sar_study('plot')  - figure from the saved parts (plot_studies('sar'))
%
%   For every output (8-element beam, single element), integration time
%   (cfg.sar_T_cpi), residual trajectory error (cfg.sar_nav_rms_mm) and
%   clutter reflectivity gamma (-30 ... -5 dB), with the clutter image
%   rescaled from the simulated gamma_ref (images are linear in it):
%     SCR      - target peak power over the mean clutter power at its pixel
%     alpha    - CA-CFAR factor calibrated to P_fa = 1e-6 per pixel on
%                target-free images (sar_cfar_eval)
%     Pd       - the strongest pixel within 1.5 m (ground range) x 3 m
%                (cross range) of the target crosses the threshold
%     pos_rmse - ground-position error of those detections (parabolic peak)
%     fa_km2   - CFAR crossings per km^2 in the target-free images, counted
%                once per mainlobe
%   Held out (crossfit_eval): the threshold is calibrated on the odd
%   intervals' target-free images and applied to the even ones (detections
%   and false alarms), then the other way round, so no interval is scored
%   with a threshold fitted on its own clutter and noise.
%   The CFAR guard covers the focused mainlobe down to -20 dB, measured on
%   the noise-free target image of the error-free interval (the resolution
%   cell is tilted relative to the tile axes). 8 training pixels each side.
%
%   Autofocus (cfg.sar_af_*): for the trajectory-error cases, the beam image
%   is also formed from 64 sub-apertures and refocused by sar_autofocus with
%   a smooth (order-6 Legendre) phase, at gamma = -20, -15, -10 dB. The
%   target tile is autofocused on itself. The threshold is calibrated, and
%   false alarms counted, on clutter-only tiles autofocused on themselves:
%   an autofocus with nothing to lock on to sharpens speckle, and the
%   threshold must hold against that.

    if ischar(part)
        plot_studies('sar');
        return;
    end
    if nargin < 2
        num_cpi = 40;
    end
    rehash toolboxreset;
    maxNumCompThreads(2);
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    raw_dir = fullfile(tempdir, 'noma_isac_sar');
    if ~exist(raw_dir, 'dir'), mkdir(raw_dir); end
    raw_file = fullfile(raw_dir, sprintf('raw_%d.mat', part));
    t_all = tic;
    cfg = parameters_config();
    t = part;
    pass = 'forward';
    if part > 3
        t = part - 3;
        cfg.uav_velocity = [0; norm(cfg.uav_velocity); 0];
        pass = 'side-looking';
    end
    af_g = cfg.sar_af_gammas;
    nA = numel(af_g);
    cache_fp = cache_fingerprint(cfg, 'sar_study');

    if num_cpi > 0
        rng(1000 + t);
        tg.pos = cfg.targets(t).pos;
        tg.rcs = cfg.targets(t).rcs;
        for k = 1:num_cpi
            o = sar_tile(cfg, tg, cfg.P_tx_dBm, struct('subap', cfg.sar_af_subap));
            [ng, nc] = deal(numel(o.g), numel(o.c));
            n_nav = numel(o.nav_rms);
            if k == 1
                IMG = complex(zeros([size(o.img), num_cpi], 'single'));
                AF_t = complex(zeros(ng, nc, n_nav, nA, num_cpi, 'single'));
                AF_x = AF_t; AF_c = AF_t;
                resid = nan(n_nav, nA, num_cpi);
                resid0 = nan(n_nav, num_cpi);
                fprintf('%s tile (%s pass): %d patches, cross-range resolution %s m, ground range %.2f m, %.0f s per interval\n', ...
                    cfg.target_labels{t}, pass, o.num_patches, mat2str(o.cross_res, 3), o.ground_res, toc(t_all));
            end
            IMG(:, :, :, :, :, k) = single(o.img);
            Q = size(o.sub, 2);
            tq = linspace(-1, 1, Q).';
            Al = [ones(Q, 1), tq];
            detr = @(v) v - Al * (Al \ v);
            for in = 1:n_nav
                Bt = double(o.sub(:, :, in, 1));
                Bc = double(o.sub(:, :, in, 2));
                Bn = double(o.sub(:, :, in, 3));
                resid0(in, k) = sqrt(mean(detr(unwrap(o.phi_err(:, in))).^2));
                for ia = 1:nA
                    gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
                    Bx = sqrt(gr) * Bc + Bn;
                    phi = sar_autofocus(Bt + Bx, 12, cfg.sar_af_order);
                    e = exp(1i * phi);
                    AF_t(:, :, in, ia, k) = reshape(Bt * e, ng, nc);
                    AF_x(:, :, in, ia, k) = reshape(Bx * e, ng, nc);
                    AF_c(:, :, in, ia, k) = reshape(Bx * exp(1i * sar_autofocus(Bx, 12, cfg.sar_af_order)), ng, nc);
                    resid(in, ia, k) = sqrt(mean(detr(unwrap(angle(exp(1i * (phi + o.phi_err(:, in)))))).^2));
                end
            end
        end
        o = rmfield(o, {'img', 'sub', 'phi_err'});
        save(raw_file, 'IMG', 'AF_t', 'AF_x', 'AF_c', 'resid', 'resid0', 'o', 'cache_fp', '-v7.3');
        fprintf('%d intervals simulated (%.1f min)\n', num_cpi, toc(t_all) / 60);
    else
        [ok, why] = cache_matches(raw_file, cache_fp);
        if ~ok
            error('sar_study:StaleCache', '%s: %s. Run sar_study(%d) to simulate it again.', raw_file, why, part);
        end
        load(raw_file, 'IMG', 'AF_t', 'AF_x', 'AF_c', 'resid', 'resid0', 'o');
    end

    g = o.g; c = o.c;
    [ng, nc, no, ncase, ~, K] = size(IMG);
    nT = numel(o.T_list);
    n_nav = numel(o.nav_rms);
    gammas = -30:5:-5;
    nG = numel(gammas);
    i0 = find(abs(g) < 1e-9);
    j0 = find(abs(c) < 1e-9);
    px = cfg.sar_pixel_m;
    sm = @(M) conv2(M, ones(5), 'same') ./ conv2(ones(size(M)), ones(5), 'same');   % 5x5 local mean
    geo.g = g; geo.c = c; geo.px = px; geo.train = [8, 8]; geo.gate = [1.5, 3];
    pbox_g = max(i0-6, 1):min(i0+6, ng);                       % where to look for the target peak
    pbox_c = max(j0-round(3/px(2)), 1):min(j0+round(3/px(2)), nc);
    peak_pow = @(It) mean(arrayfun(@(k) max(max(abs(It(pbox_g, pbox_c, k)).^2)), 1:size(It, 3)));
    iTn = find(abs(o.T_list - cfg.sar_nav_T) < 1e-9, 1);

    SCR = nan(no, ncase, nG); SNR = nan(no, ncase);
    Pd = nan(no, ncase, nG); pos_rmse = nan(no, ncase, nG); pos_med = nan(no, ncase, nG);
    fa_km2 = nan(no, ncase, nG); fa_count = zeros(no, ncase, nG); alpha = nan(no, ncase, nG);
    tested_m2 = nan(no, ncase); guards = nan(no, ncase, 2); width3 = nan(no, ncase, 2);
    for io = 1:no
        for ic = 1:ncase
            It = double(squeeze(IMG(:, :, io, ic, 1, :)));
            Ic = double(squeeze(IMG(:, :, io, ic, 2, :)));
            In = double(squeeze(IMG(:, :, io, ic, 3, :)));
            mu_c = sm(mean(abs(Ic).^2, 3));
            mu_n = sm(mean(abs(In).^2, 3));
            Pt = peak_pow(It);
            SNR(io, ic) = 10*log10(Pt / mu_n(i0, j0));
            ib = min(ic, nT);
            if ic > nT
                ib = iTn;
            end
            Ib = abs(double(IMG(:, :, io, ib, 1, 1))).^2;
            Ib = Ib / max(Ib(:));
            [rm, cm] = find(Ib >= 0.01);
            geo.guard = [max(abs(rm - i0)) + 1, max(abs(cm - j0)) + 1];
            guards(io, ic, :) = geo.guard;
            [r3, c3] = find(Ib >= 0.5);
            width3(io, ic, :) = [(max(r3) - min(r3) + 1) * px(1), (max(c3) - min(c3) + 1) * px(2)];
            Rt = geo.guard + geo.train;
            if 2 * Rt(1) >= ng || 2 * Rt(2) >= nc || abs(c(1 + Rt(2))) < geo.gate(2)
                continue;   % the tile is too small for this mainlobe
            end
            for iG = 1:nG
                gr = 10^((gammas(iG) - cfg.sar_gamma_ref_dB) / 10);
                SCR(io, ic, iG) = 10*log10(Pt / (gr * mu_c(i0, j0)));
                X = sqrt(gr) * Ic + In;
                r = crossfit_eval(It, X, X, geo, cfg.cfar_Pfa, sm);
                alpha(io, ic, iG) = r.alpha;
                tested_m2(io, ic) = r.tested_m2;
                Pd(io, ic, iG) = mean(r.hit);
                pos_rmse(io, ic, iG) = sqrt(mean(r.err(r.hit).^2));
                pos_med(io, ic, iG) = median(r.err(r.hit));
                fa_count(io, ic, iG) = r.fa_count;
                fa_km2(io, ic, iG) = r.fa_count / (r.tested_m2 * K) * 1e6;
            end
        end
    end

    % ---- autofocus cases (beam output) ----
    SCR_af = nan(n_nav, nA); Pd_af = nan(n_nav, nA); Pd_noaf = nan(n_nav, nA);
    pos_rmse_af = nan(n_nav, nA); pos_med_af = nan(n_nav, nA); fa_af = zeros(n_nav, nA);
    alpha_af = nan(n_nav, nA); fa_km2_af = nan(n_nav, nA);
    Ic = double(squeeze(IMG(:, :, 1, iTn, 2, :)));
    mu_c = sm(mean(abs(Ic).^2, 3));
    geo.guard = squeeze(guards(1, iTn, :)).';
    for in = 1:n_nav
        for ia = 1:nA
            gr = 10^((af_g(ia) - cfg.sar_gamma_ref_dB) / 10);
            It = double(squeeze(AF_t(:, :, in, ia, :)));
            X = double(squeeze(AF_x(:, :, in, ia, :)));
            Xc = double(squeeze(AF_c(:, :, in, ia, :)));
            SCR_af(in, ia) = 10*log10(peak_pow(It) / (gr * mu_c(i0, j0)));
            r = crossfit_eval(It, X, Xc, geo, cfg.cfar_Pfa, sm);
            alpha_af(in, ia) = r.alpha;
            Pd_af(in, ia) = mean(r.hit);
            pos_rmse_af(in, ia) = sqrt(mean(r.err(r.hit).^2));
            pos_med_af(in, ia) = median(r.err(r.hit));
            fa_af(in, ia) = r.fa_count;
            fa_km2_af(in, ia) = r.fa_count / (r.tested_m2 * K) * 1e6;
            Pd_noaf(in, ia) = Pd(1, nT + in, gammas == af_g(ia));
        end
    end

    names_out = {'8-element beam', 'single element'};
    case_names = [arrayfun(@(T) sprintf('%.2f s', T), o.T_list, 'UniformOutput', false), ...
                  arrayfun(@(e) sprintf('%.2f s, %.0f mm path error', cfg.sar_nav_T, 1e3 * e), o.nav_rms, 'UniformOutput', false)];
    iG = find(gammas == -15);
    for io = 1:no
        for ic = 1:ncase
            fprintf(['%-9s %-15s %-24s -3 dB cell %.2f x %.2f m | SCR@-15 dB %5.1f dB | Pd over gamma %s %s | ' ...
                     'pos RMSE@-15 %.1f cm (median %.1f) | false/km2 %s | SNR %.1f dB\n'], cfg.target_labels{t}, ...
                names_out{io}, case_names{ic}, width3(io, ic, 1), width3(io, ic, 2), SCR(io, ic, iG), mat2str(gammas), ...
                mat2str(squeeze(Pd(io, ic, :)).', 2), 100 * pos_rmse(io, ic, iG), 100 * pos_med(io, ic, iG), ...
                mat2str(round(squeeze(fa_km2(io, ic, :)).', 1)), SNR(io, ic));
        end
    end
    for in = 1:n_nav
        fprintf(['%-9s AUTOFOCUS %.0f mm (phase error %.2f rad RMS after const+linear): gamma %s | residual %s rad | ' ...
                 'SCR %s dB | Pd no AF %s -> AF %s | median position %s cm | false alarms %s (alpha %s dB)\n'], ...
            cfg.target_labels{t}, 1e3 * o.nav_rms(in), mean(resid0(in, :)), mat2str(af_g), ...
            mat2str(round(mean(resid(in, :, :), 3), 2)), mat2str(round(SCR_af(in, :), 1)), mat2str(Pd_noaf(in, :), 2), ...
            mat2str(Pd_af(in, :), 2), mat2str(round(100 * pos_med_af(in, :))), mat2str(fa_af(in, :)), ...
            mat2str(round(10*log10(alpha_af(in, :)), 1)));
    end
    iT = find(abs(o.T_list - 0.2) < 1e-9);
    ex_img = abs(IMG(:, :, 1, iT, 1, 1) + IMG(:, :, 1, iT, 2, 1) + IMG(:, :, 1, iT, 3, 1)).^2;   % gamma_ref
    ia15 = find(af_g == -15, 1);
    in3 = find(abs(o.nav_rms - 3e-3) < 1e-6, 1);
    ex_noaf = abs(IMG(:, :, 1, nT + in3, 1, 1) + IMG(:, :, 1, nT + in3, 2, 1) + IMG(:, :, 1, nT + in3, 3, 1)).^2;
    ex_af = abs(AF_t(:, :, in3, ia15, 1) + AF_x(:, :, in3, ia15, 1)).^2;
    ex_g = g; ex_c = c;
    resid_af = mean(resid, 3); resid_noaf = mean(resid0, 2);
    cross_res = o.cross_res; ground_res = o.ground_res; T_list = o.T_list; nav_rms = o.nav_rms;
    label = cfg.target_labels{t};
    save(fullfile(out_dir, sprintf('sar_study_%d.mat', part)), 'pass', 'gammas', 'SCR', 'SNR', 'Pd', 'pos_rmse', 'pos_med', ...
        'fa_km2', 'fa_count', 'alpha', 'tested_m2', 'guards', 'width3', 'names_out', 'case_names', 'cross_res', ...
        'ground_res', 'T_list', 'nav_rms', 'ex_img', 'ex_noaf', 'ex_af', 'ex_g', 'ex_c', 'label', 'K', ...
        'af_g', 'SCR_af', 'Pd_af', 'Pd_noaf', 'pos_rmse_af', 'pos_med_af', 'fa_af', 'fa_km2_af', 'alpha_af', ...
        'resid_af', 'resid_noaf');
    fprintf('sar_study(%d) complete (%.1f min).\n', part, toc(t_all) / 60);
end

function r = crossfit_eval(It, X, Xcal, geo, Pfa, sm)
% Held-out CA-CFAR evaluation over K intervals: calibrate the threshold on
% half of them (their target-free images Xcal and local mean power), then
% detect on the other half (It + X) and count its false alarms on that
% half's target-free images; swap the halves.
    K = size(X, 3);
    halves = {1:2:K, 2:2:K};
    r.hit = false(1, K); r.err = nan(1, K); r.pos = nan(2, K); r.fa_count = 0;
    a = zeros(1, 2);
    for h = 1:2
        cal = halves{h}; ev = halves{3 - h};
        mu = sm(mean(abs(Xcal(:, :, cal)).^2, 3));
        c = sar_cfar_eval([], X(:, :, cal), Xcal(:, :, cal), mu, geo, Pfa);           % threshold only
        e = sar_cfar_eval(It(:, :, ev), X(:, :, ev), Xcal(:, :, ev), mu, geo, Pfa, c.alpha);
        r.hit(ev) = e.hit; r.err(ev) = e.err; r.pos(:, ev) = e.pos;
        r.fa_count = r.fa_count + e.fa_count;
        a(h) = c.alpha;
        r.tested_m2 = e.tested_m2;
    end
    r.alpha = mean(a);
end
