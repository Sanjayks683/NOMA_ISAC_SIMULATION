function tests = test_noma_isac
% TEST_NOMA_ISAC Regression tests for the simulator's building blocks.
%
%   Run all of them with run_tests (about 30 seconds). Each test pins a
%   property the results depend on, so a change that breaks it fails here
%   instead of quietly moving the numbers:
%     - configuration invariants and derived limits
%     - QAM mapping and both channel codes (noise-free round trips)
%     - Jakes fading: correlation J0(2*pi*fd*k*T) at many lags, unit power
%     - simulated uncoded BER of all four links against the exact analytic BER
%     - zero-error bounds, and that 1/N is not reported as one
%     - SAR: the requested sub-aperture count is the one used, and the
%       sub-aperture images add up to the full image
%     - cache fingerprints: a changed configuration or code is detected,
%       an edited comment is not
%     - the buried Survivor's echo carries its link's rubble twice; the
%       fixed sector's loss at long range (the range sweep's second variant)
%     - random streams: study seeds repeat their draws, and building a
%       configuration neither resets nor advances the global stream (its
%       fixed pilots and interleaver are pinned)
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.TestData.root = root;
    addpath(root);
    rehash toolboxreset;
end

function testConfigInvariants(tc)
    cfg = parameters_config();
    verifyEqual(tc, cfg.lambda, 299792458 / 28e9, 'RelTol', 1e-12);
    verifyEqual(tc, cfg.fd_max_nlos, 15 / cfg.lambda, 'RelTol', 1e-12);
    verifyEqual(tc, cfg.T_ofdm, 640 / 100e6, 'RelTol', 1e-12);
    % NOMA and OMA carry the same payload per symbol
    verifyEqual(tc, cfg.num_data_sc * log2(cfg.mod_order_user1), ...
        numel(cfg.oma_sc_u1) * log2(cfg.mod_order_oma));
    verifyEqual(tc, cfg.sar_af_subap, 64);
    verifyEqual(tc, cfg.alpha1 + cfg.alpha2, 1, 'AbsTol', 1e-12);
end

function testQamRoundTrip(tc)
    rng(1);
    for M = [4, 16]
        b = randi([0 1], 4000 * log2(M), 1);
        s = qam_modulate(b, M);
        verifyEqual(tc, mean(abs(s).^2), 1, 'RelTol', 0.02);
        verifyEqual(tc, qam_demodulate(s, M), b);
    end
end

function testStudyStreamsRepeatWaveforms(tc)
    initial = rng;
    cleanup = onCleanup(@() rng(initial));
    cfg = parameters_config();
    entries = {'main', 'default'; 'link', 'flat'; 'link', 'multipath'; ...
        'link', 'iterflat'; 'link', 'itermultipath'; 'link', 'sensing'; ...
        'impairment', 'comm'; 'impairment', 'sensing'; 'clutter', 'default'; 'window', 'default'};
    seeds = zeros(1, size(entries, 1));
    for k = 1:size(entries, 1)
        meta = reproducibility_seed(entries{k, 1}, entries{k, 2});
        seeds(k) = meta.seed;
        a = phase1_waveform(cfg);
        rng(999, 'twister'); randn(100, 1); % an unrelated job changes the stream
        reproducibility_seed(entries{k, 1}, entries{k, 2});
        parameters_config();                 % as every study does after seeding
        b = phase1_waveform(cfg);
        verifyEqual(tc, a, b);
    end
    verifyEqual(tc, numel(unique(seeds)), numel(seeds));
end

function testConfigLeavesGlobalStream(tc)
    % parameters_config draws its pilots and interleaver from a private
    % stream: it must not reset or advance the global one, or it would
    % silently override the study seeds set before it.
    initial = rng;
    cleanup = onCleanup(@() rng(initial));
    rng(123, 'twister'); a = rand(1, 5);
    rng(123, 'twister'); cfg = parameters_config(); b = rand(1, 5);
    verifyEqual(tc, b, a);
    % and the fixed pilots and interleaver are the ones every saved result used
    verifyEqual(tc, cfg.interleaver(1:8).', [58 100 99 509 671 120 492 482]);
    p = cfg.pilot_sequence(1:6);
    verifyEqual(tc, [sign(real(p)); sign(imag(p))], [-1 1 -1 -1 1 -1; -1 -1 1 -1 -1 -1]);
    verifyEqual(tc, [nnz(real(cfg.pilot_sequence) > 0), nnz(imag(cfg.pilot_sequence) > 0)], [14601, 14586]);
end

function testSurvivorBuriedEcho(tc)
    % The buried Survivor's echo crosses its link's rubble twice; the
    % distance part of the link penalty is in the radar equation already.
    cfg = parameters_config();
    sv = cfg.user2_target_idx;
    R = [cfg.targets([cfg.user1_target_idx, sv]).target_range];
    rubble = cfg.weak_user_penalty_dB - 20 * log10(R(2) / R(1));
    verifyEqual(tc, cfg.survivor_rubble_dB, rubble, 'AbsTol', 1e-12);
    verifyEqual(tc, cfg.targets(sv).echo_loss_dB, 2 * rubble, 'AbsTol', 1e-12);
    verifyEqual(tc, [cfg.targets(setdiff(1:cfg.num_targets, sv)).echo_loss_dB], [0 0]);
    s = target_echo_snr(cfg, cfg.P_tx_dBm);
    s0 = radar_snr(cfg, [cfg.targets.target_range], [cfg.targets.rcs], cfg.P_tx_dBm);
    verifyEqual(tc, s(sv) / s0(sv), 10^(-2 * rubble / 10), 'RelTol', 1e-12);
    % surface targets: no rubble on the echo
    cfg2 = parameters_config(struct('survivor_buried', false));
    verifyEqual(tc, [cfg2.targets.echo_loss_dB], [0 0 0]);
end

function testFixedSectorLoss(tc)
    % The range sweep's fixed-sector variant: the scenario targets sit
    % inside the sector (no loss); at 520 m slant range the 15 deg sector
    % pointed 24 deg down misses the target (transmit + receive floor).
    cfg = parameters_config();
    h = cfg.uav_pos(3);
    az = atan2d(cfg.targets(1).pos(2) - cfg.uav_pos(2), cfg.targets(1).pos(1) - cfg.uav_pos(1));
    g = @(R) sector_gain(cfg, az, asind(h / R), 'tx') * sector_gain(cfg, az, asind(h / R), 'rx');
    verifyEqual(tc, g(cfg.targets(1).target_range), 1, 'AbsTol', 1e-12);
    verifyEqual(tc, -10 * log10(g(520)), -2 * cfg.sector_sll_dB, 'AbsTol', 1e-9);
end

function testFingerprintIgnoresComments(tc)
    % Fingerprints hash code, not comments: no comment line survives, and a
    % '%' inside a string (a format) is kept.
    fp = cache_fingerprint(parameters_config(), 'sar_study');
    code = fp.code{strcmp(fp.files, 'sar_study')};
    verifyFalse(tc, any(startsWith(strtrim(splitlines(code)), '%')));
    verifySubstring(tc, code, '%d intervals simulated');
    verifyFalse(tc, contains(code, 'Stationary-target mode in ground clutter'));   % its H1 comment
end

function testChannelCodesRoundTrip(tc)
    rng(2);
    for code = {'conv', 'ldpc'}
        cfg = parameters_config(struct('code_type', code{1}));
        info = randi([0 1], cfg.code_info_bits, 8);
        coded = channel_encode(info, cfg);
        verifySize(tc, coded, [cfg.code_coded_bits, 8]);
        llr = 8 * (1 - 2 * double(coded));          % noise-free, confident
        verifyEqual(tc, double(channel_decode(llr, cfg)), double(info), code{1});
    end
end

function testJakesCorrelation(tc)
    % Correlation across many lags, not only the first: the process must
    % follow J0 through its zero (43 symbols) and its negative lobe.
    cfg = parameters_config();
    rng(3);
    N = cfg.num_symbols;
    R = 3000;
    g = jakes_process(N, cfg.fd_max_nlos, cfg.T_ofdm, R);
    verifySize(tc, g, [N, R]);
    verifyEqual(tc, mean(abs(g(:)).^2), 1, 'AbsTol', 0.03);
    for k = [1, 10, 27, 43, 47, 80, 150, 255]
        est = mean(mean(g(1+k:end, :) .* conj(g(1:end-k, :))));
        J = besselj(0, 2 * pi * cfg.fd_max_nlos * k * cfg.T_ofdm);
        verifyEqual(tc, real(est), J, 'AbsTol', 0.04, sprintf('lag %d', k));
        verifyEqual(tc, imag(est), 0, 'AbsTol', 0.04, sprintf('lag %d (imag)', k));
    end
    % Clarke: correlation 0.5 near 27 symbols, negative at 47
    verifyLessThan(tc, besselj(0, 2 * pi * cfg.fd_max_nlos * 47 * cfg.T_ofdm), -0.1);
end

function testUncodedBerMatchesAnalytic(tc)
    % All four links against the exact analytic BER (Rician, perfect CSI;
    % the LS estimate over 114 pilots costs < 0.05 dB). Frame-level 95%
    % intervals; 300 frames hold ~1500 coherence times.
    cfg = parameters_config();
    cfg.EbNo_dB_range = 12;
    cfg.num_monte_carlo = 300; cfg.mc_max_frames = 300; cfg.coded_max_frames = 1;
    rng(4);
    r = comm_sweep(cfg, true);
    ab = analytic_ber(cfg, 12);
    sim = [r.ber_u1_noma, r.ber_u2_noma, r.ber_u1_oma, r.ber_u2_oma];
    ci = [r.ber_ci_u1_noma, r.ber_ci_u2_noma, r.ber_ci_u1_oma, r.ber_ci_u2_oma];
    ex = [ab.noma_u1, ab.noma_u2, ab.oma_u1, ab.oma_u2];
    names = {'NOMA strong', 'NOMA weak', 'OMA strong', 'OMA weak'};
    for k = 1:4
        verifyGreaterThan(tc, sim(k), 0, names{k});
        % within the larger of 25% and twice the frame-level CI
        verifyLessThan(tc, abs(sim(k) - ex(k)), max(0.25 * ex(k), 2 * ci(k)), names{k});
    end
    % zero-error fields: plotting position and bounds kept separate
    verifyEqual(tc, r.ber_plot_floor, 1 ./ r.ber_bits);
    verifyGreaterThan(tc, r.ber_ub_indep, r.ber_plot_floor);
    verifyGreaterThan(tc, r.ber_ub_frame, r.ber_ub_indep);
    verifyEqual(tc, r.bler_codewords, r.coded_frames * cfg.num_symbols);
end

function testZeroErrorBound(tc)
    verifyEqual(tc, zero_error_bound(153600), 1.950e-5, 'RelTol', 1e-3);
    verifyEqual(tc, zero_error_bound(600), 1 - 0.05^(1/600), 'RelTol', 1e-12);
    n = [10, 1e3, 1e6];
    verifyGreaterThan(tc, zero_error_bound(n), 1 ./ n);        % 1/N is not a bound
    verifyEqual(tc, zero_error_bound(1e6) * 1e6, -log(0.05), 'RelTol', 1e-4);   % rule of three
    verifyEqual(tc, zero_error_bound(100, 0.99), 1 - 0.01^(1/100), 'RelTol', 1e-12);
end

function testSarSubapertures(tc)
    % A small tile: one 0.05 s interval with one 3 mm path-error case.
    cfg = parameters_config();
    cfg.sar_T_cpi = 0.05; cfg.sar_nav_T = 0.05; cfg.sar_nav_rms_mm = 3;
    cfg.sar_tile_m = [6, 6]; cfg.sar_az_span_deg = 3;
    tg.pos = cfg.targets(1).pos; tg.rcs = cfg.targets(1).rcs;
    for Q = [64, 16]
        rng(5);
        o = sar_tile(cfg, tg, cfg.P_tx_dBm, struct('subap', Q));
        verifySize(tc, o.phi_err, [Q, 1], sprintf('phi_err, Q = %d', Q));
        verifyEqual(tc, size(o.sub, 2), Q, sprintf('sub, Q = %d', Q));
        % the sub-aperture images of the error case add up to its full image
        full = reshape(o.img(:, :, 1, 2, :), [], 3);
        verifyEqual(tc, double(squeeze(sum(o.sub(:, :, 1, :), 2))), full, ...
            'AbsTol', 1e-3 * max(abs(full(:))), sprintf('sum of sub-apertures, Q = %d', Q));
    end
    rng(5);
    o = sar_tile(cfg, tg, cfg.P_tx_dBm);
    verifyFalse(tc, isfield(o, 'sub'), 'no sub-apertures unless requested');
end

function testCacheFingerprint(tc)
    cfg = parameters_config();
    fp = cache_fingerprint(cfg, 'search_mission');
    verifyTrue(tc, all(ismember({'search_mission', 'sar_tile', 'sar_autofocus', 'parameters_config'}, fp.files)));
    verifyFalse(tc, ismember('plot_studies', fp.files));
    f = [tempname, '.mat'];
    cleanup = onCleanup(@() delete(f));
    cache_fp = fp; x = 1;
    save(f, 'x', 'cache_fp');
    verifyTrue(tc, cache_matches(f, fp));
    cfg2 = cfg; cfg2.sar_af_subap = 32;
    [ok, why] = cache_matches(f, cache_fingerprint(cfg2, 'search_mission'));
    verifyFalse(tc, ok);
    verifySubstring(tc, why, 'configuration');
    fp3 = fp; fp3.code{strcmp(fp3.files, 'sar_tile')} = [fp.code{strcmp(fp.files, 'sar_tile')}, ' '];
    [ok, why] = cache_matches(f, fp3);
    verifyFalse(tc, ok);
    verifySubstring(tc, why, 'sar_tile');
    save(f, 'x');
    [ok, why] = cache_matches(f, fp);
    verifyFalse(tc, ok);
    verifySubstring(tc, why, 'no fingerprint');
end
