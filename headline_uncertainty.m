function headline_uncertainty(part, seeds)
% HEADLINE_UNCERTAINTY Independent-seed repeats and paired intervals for the
%   NOMA advantage at the 27 dBm operating point.
%
%   headline_uncertainty('run', seeds) - one comm run per seed at the
%       operating point (Eb/No 29.6 dB, the main run's settings), each with
%       rng(seed) and 600 frames, all decoded; per-frame block error rates
%       to results/headline_uncertainty_seed<seed>.mat. Seeds can be split
%       across parallel sessions.
%   headline_uncertainty('analyze') - pools every seed file (refusing any
%       made by another configuration or code version) and reports, for the
%       Survivor and the Rescue Team:
%         - per seed: BLER, NOMA and OMA, and their ratio;
%         - between seeds: mean ratio and its 95 % t-interval;
%         - pooled and paired: NOMA and OMA see the same fading and noise in
%           every frame (common random numbers), so the frame-by-frame
%           difference gives a paired 95 % interval on BLER(NOMA) -
%           BLER(OMA), and a paired bootstrap over frames (10,000 resamples)
%           an interval on the ratio BLER(NOMA) / BLER(OMA);
%         - zero-error points: "0 in N" with zero_error_bound.
%       Saves results/headline_uncertainty.mat.
%
%   Frames are the independent trials (fresh fading, noise and data); seeds
%   are independent repeats of the whole run.

    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    cfg = op_cfg();
    % The seed files depend on the comm simulation (comm_sweep and what it
    % calls) and on cfg, not on this file's reporting code.
    cache_fp = cache_fingerprint(cfg, 'comm_sweep');
    switch part
        case 'run'
            rehash toolboxreset;
            maxNumCompThreads(2);
            for s = seeds(:).'
                t0 = tic;
                rng(s);
                r = comm_sweep(cfg, true);
                F = reshape(r.bler_frames(1, 1:r.coded_frames, :), [], 4);   % [frames x 4]
                bler = r.bler;
                save(fullfile(out_dir, sprintf('headline_uncertainty_seed%d.mat', s)), 'F', 'bler', 's', 'cache_fp');
                fprintf('seed %d: %d frames, BLER NOMA/OMA Survivor %.3e / %.3e, Rescue %.3e / %.3e (%.1f min)\n', ...
                    s, size(F, 1), bler(2), bler(4), bler(1), bler(3), toc(t0) / 60);
            end
        case 'analyze'
            analyze(out_dir, cfg, cache_fp);
    end
end

function cfg = op_cfg()
% The main run's comm settings, at the 27 dBm operating point only, with a
% fixed 600 decoded frames per seed.
    cfg = parameters_config();
    op = comm_operating_point(cfg, cfg.P_tx_dBm);
    cfg.EbNo_dB_range = op.EbNo_dB;
    cfg.num_monte_carlo = 600;
    cfg.mc_max_frames = 600;
    cfg.coded_max_frames = 600;
end

function analyze(out_dir, cfg, cache_fp)
    files = dir(fullfile(out_dir, 'headline_uncertainty_seed*.mat'));
    if isempty(files)
        error('headline_uncertainty:NoSeeds', 'No seed files; run headline_uncertainty(''run'', seeds) first.');
    end
    S = struct('seed', {}, 'F', {});
    for k = 1:numel(files)
        f = fullfile(out_dir, files(k).name);
        [ok, why] = cache_matches(f, cache_fp);
        if ~ok
            error('headline_uncertainty:StaleCache', '%s: %s. Run that seed again.', files(k).name, why);
        end
        D = load(f, 'F', 's');
        S(k).seed = D.s; S(k).F = D.F;
    end
    ns = cfg.num_symbols;
    nS = numel(S);
    names = {'Rescue Team', 'Survivor'};
    cols = [1 3; 2 4];                         % [NOMA OMA] columns per user
    rng(1);
    for u = 1:2
        cN = cols(u, 1); cO = cols(u, 2);
        per = arrayfun(@(x) mean(x.F(:, [cN cO]), 1), S, 'UniformOutput', false);
        per = vertcat(per{:});                 % [seeds x 2]
        F = vertcat(S.F);
        nF = size(F, 1);
        R.(names{u}(1:4)).seeds = [S.seed];
        R.(names{u}(1:4)).per_seed = per;
        R.(names{u}(1:4)).frames = nF;
        R.(names{u}(1:4)).codewords = nF * ns;
        m = mean(F(:, [cN cO]), 1);
        R.(names{u}(1:4)).bler = m;
        fprintf('\n%s, %d seeds x %d frames = %d frames (%d codewords per link)\n', names{u}, nS, nF / nS, nF, nF * ns);
        for k = 1:nS
            fprintf('  seed %5d: NOMA %.3e | OMA %.3e | ratio %s\n', S(k).seed, per(k, 1), per(k, 2), ratio_txt(per(k, 1), per(k, 2)));
        end
        if all(m == 0)
            ub = [zero_error_bound(nF * ns), zero_error_bound(nF)];
            R.(names{u}(1:4)).zero_ub = ub;
            fprintf('  pooled: 0 errors in %d codewords per scheme; 95 %% bound %.1e (independent codewords) / %.1e (frames)\n', ...
                nF * ns, ub(1), ub(2));
            continue;
        end
        d = F(:, cN) - F(:, cO);               % paired per-frame difference
        ci_d = 1.96 * std(d) / sqrt(nF);
        B = 10000;                             % paired bootstrap over frames, in chunks
        FN = F(:, cN); FO = F(:, cO);
        rb = zeros(1, B);
        for b0 = 1:1000:B
            idx = randi(nF, nF, 1000);
            rb(b0:b0+999) = sum(FN(idx), 1) ./ sum(FO(idx), 1);
        end
        rb = sort(rb);
        ci_r = rb([round(0.025 * B), round(0.975 * B)]);
        r_seed = per(:, 1) ./ per(:, 2);
        r_seed = r_seed(per(:, 2) > 0);        % seeds with OMA errors only
        nR = numel(r_seed);
        tq = tinv_975(max(nR - 1, 1));
        ci_rs = mean(r_seed) + [-1 1] * tq * std(r_seed) / sqrt(nR);
        R.(names{u}(1:4)).diff = [mean(d), ci_d];
        R.(names{u}(1:4)).ratio = m(1) / m(2);
        R.(names{u}(1:4)).ratio_ci_boot = ci_r;
        R.(names{u}(1:4)).ratio_seeds = [mean(r_seed), ci_rs];
        R.(names{u}(1:4)).frames_noma_better = mean(d < 0);
        R.(names{u}(1:4)).frames_oma_better = mean(d > 0);
        fprintf('  pooled BLER: NOMA %.3e | OMA %.3e\n', m(1), m(2));
        fprintf('  paired difference NOMA - OMA: %.3e, 95 %% CI [%.3e, %.3e] (frame-level)\n', mean(d), mean(d) - ci_d, mean(d) + ci_d);
        fprintf('  ratio NOMA / OMA: %.3f, paired bootstrap 95 %% CI [%.3f, %.3f] (failed codewords NOMA %d, OMA %d)\n', ...
            m(1) / m(2), ci_r, round(m(1) * nF * ns), round(m(2) * nF * ns));
        if ci_r(2) < 1
            fprintf('  -> NOMA has %.0f %% fewer block errors, 95 %% CI [%.0f, %.0f] %%\n', ...
                100 * (1 - m(1) / m(2)), 100 * (1 - ci_r(2)), 100 * (1 - ci_r(1)));
        elseif ci_r(1) > 1
            fprintf('  -> OMA has fewer block errors (ratio CI above 1)\n');
        else
            fprintf('  -> no significant difference (ratio CI includes 1)\n');
        end
        fprintf('  between seeds: mean ratio %.3f, 95 %% t-interval [%.3f, %.3f] (%d of %d seeds with OMA errors); range %.3f-%.3f\n', ...
            mean(r_seed), ci_rs, nR, nS, min(r_seed), max(r_seed));
        fprintf('  frames with fewer NOMA errors %.1f %%, fewer OMA errors %.1f %%, equal %.1f %%\n', ...
            100 * mean(d < 0), 100 * mean(d > 0), 100 * mean(d == 0));
    end
    R.EbNo_dB = cfg.EbNo_dB_range;
    save(fullfile(out_dir, 'headline_uncertainty.mat'), '-struct', 'R');
end

function s = ratio_txt(a, b)
    if b == 0
        s = 'n/a';
    else
        s = sprintf('%.3f', a / b);
    end
end

function t = tinv_975(dof)
% Student-t 97.5 % quantile (base MATLAB has no tinv): bisection on the
% regularised incomplete beta function.
    f = @(x) 1 - 0.5 * betainc(dof / (dof + x^2), dof / 2, 0.5) - 0.975;
    lo = 0; hi = 50;
    for k = 1:100
        mid = (lo + hi) / 2;
        if f(mid) > 0, hi = mid; else, lo = mid; end
    end
    t = (lo + hi) / 2;
end
