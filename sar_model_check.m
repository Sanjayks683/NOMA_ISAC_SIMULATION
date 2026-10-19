function chk = sar_model_check()
% SAR_MODEL_CHECK The focused mode's reduced signal model against the raw
%   NOMA waveform, for one point target.
%
%   chk = sar_model_check()   saves results/sar_model_check.mat
%
%   The focused-mode studies (sar_tile, sar_swath_tile) do not push the
%   transmitted frames through the radar receiver: they write each presummed
%   pulse's range profile directly as A * psf(r - R) * exp(-j*4*pi*R/lambda),
%   psf being the windowed band's point-spread function, with white noise
%   per subcarrier. This check builds the same 0.2 s interval from the
%   waveform itself, for the Survivor's position (1 m^2, on the surface) on
%   the forward and the side-looking pass, single element:
%     raw     - NOMA OFDM frames from phase1_waveform, the echo of radar_echo
%               (fractional delay, Doppler within the frame) with the carrier
%               phase of the range at each frame's start, unit receiver noise
%               per sample; per symbol the receiver's FFT and matched filter
%               Y.*conj(X)/mean|X|^2 (phase4_radar_processor), Doppler-
%               centroid correction and presumming over cfg.sar_presum
%               symbols, then the windowed range profile;
%     reduced - sar_tile's model at the same pulse times.
%   Both go through the same backprojection (Taylor 40 dB slow-time taper)
%   onto the same pixels around the target, signal and noise separately.
%   Reported per pass: the peak power of raw over reduced (dB), the -3 dB
%   widths in ground and cross range, the floor (median power outside the
%   -20 dB mainlobe, dB below the peak: the reduced model has only the
%   window's sidelobes, the raw waveform adds the self-noise of the NOMA
%   symbols' varying power) and the output SNR (peak over mean noise power).
%   Runtime: a few minutes.

    rehash toolboxreset;
    out_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
    cfg0 = parameters_config(struct('survivor_buried', false));
    reproducibility_seed('sar_model_check');
    T = 0.2;
    pt = cfg0.targets(1).pos;
    passes = {'forward', [15; 0; 0]; 'side-looking', [0; 15; 0]};
    for ip = 1:size(passes, 1)
        cfg = cfg0;
        cfg.uav_velocity = passes{ip, 2};
        r = one_pass(cfg, pt, T);
        r.pass = passes{ip, 1};
        chk(ip) = r; %#ok<AGROW>
        fprintf(['%-12s raw vs reduced: peak %+.2f dB | -3 dB width ground %.3f vs %.3f m, cross %.3f vs %.3f m | ' ...
                 'floor %.1f vs %.1f dB below the peak | output SNR %.1f vs %.1f dB\n'], r.pass, r.peak_dB, ...
            r.width_g(1), r.width_g(2), r.width_c(1), r.width_c(2), r.floor_dB(1), r.floor_dB(2), r.snr_dB(1), r.snr_dB(2));
    end
    save(fullfile(out_dir, 'sar_model_check.mat'), 'chk');
end

function r = one_pass(cfg, pt, T)
    c1 = cfg;                                   % one element
    c1.num_rx = 1; c1.beam_u = 0; c1.beam_weights = 1; c1.beam_guard = 0; c1.array_reject_dB = Inf;
    lam = cfg.lambda; Nf = cfg.N_fft; Ncp = cfg.N_cp; Ns = cfg.num_symbols; Q = cfg.sar_presum;
    P = 2 * round(T / (Q * cfg.T_ofdm) / 2);    % presummed pulses, as sar_tile
    Ntot = P * Q;                               % symbols
    nfr = ceil(Ntot / Ns);
    kk = cfg.sense_rows - Nf / 2 - 1;           % subcarrier index, DC = 0
    w = sense_window(cfg, numel(kk)); w(kk == 0) = 0;
    L = 8192; dr = cfg.c / (2 * cfg.delta_f * L);
    kidx = mod(kk, L) + 1;
    % symbol times: the centre of each FFT window, the interval centred on 0
    tsym = ((0:Ntot - 1).' - (Ntot - 1) / 2) * cfg.T_ofdm + ((Ncp + Nf / 2) / cfg.fs - cfg.T_ofdm / 2);
    tpul = mean(reshape(tsym, Q, P), 1).';      % pulse centres
    R0 = norm(pt - cfg.uav_pos);
    a = sqrt(radar_snr(cfg, R0, 1, cfg.P_tx_dBm));   % per resource element, boresight
    pos = @(t) cfg.uav_pos + cfg.uav_velocity * t(:).';
    rng_of = @(t) sqrt(sum((pt - pos(t)).^2, 1)).';
    vr_of = @(t) sum(cfg.uav_velocity .* (pt - pos(t)), 1).' ./ rng_of(t);
    % ---- raw waveform: matched filter, Doppler-centroid correction to the
    % target (the tile centre) and presumming, frame by frame (a frame holds
    % Ns/Q whole pulses) ----
    assert(mod(Ns, Q) == 0, 'a frame must hold whole pulses');
    nk = numel(kk);
    Zs = zeros(nk, P); Zn = Zs;
    base = (1:Nf).' + Ncp + (0:Ns - 1) * (Nf + Ncp);
    fd = 2 * vr_of(tsym) / lam;                  % per symbol
    tc = repelem(tpul, Q);
    for f = 1:nfr
        j0 = (f - 1) * Ns;                      % global index of the frame's first symbol
        js = j0 + (1:Ns); keepj = js <= Ntot; js = js(keepj);
        tf0 = tsym(j0 + 1) - (Ncp + Nf / 2) / cfg.fs;   % frame start
        tx = phase1_waveform(c1);
        tg.target_range = rng_of(tf0); tg.v_radial = vr_of(tf0); tg.u = 0;
        e = radar_echo(tx, c1, tg, a) * exp(-1i * 4 * pi * tg.target_range / lam);
        n = radar_noise(c1);
        X = fftshift(fft(reshape(tx(base(:)), Nf, Ns), Nf, 1), 1) / sqrt(Nf);
        Ye = fftshift(fft(reshape(e(base(:)), Nf, Ns), Nf, 1), 1) / sqrt(Nf);
        Yn = fftshift(fft(reshape(n(base(:)), Nf, Ns), Nf, 1), 1) / sqrt(Nf);
        Xs = X(cfg.sense_rows, :);
        act = abs(Xs) > 0;
        Xc = conj(Xs) / mean(abs(Xs(act)).^2);
        rot = exp(-1i * 2 * pi * fd(js) .* (tsym(js) - tc(js))).';
        np = numel(js) / Q; pidx = j0 / Q + (1:np);
        Zs(:, pidx) = squeeze(sum(reshape(Ye(cfg.sense_rows, keepj) .* Xc(:, keepj) .* rot, nk, Q, np), 2)) / sqrt(Q);
        Zn(:, pidx) = squeeze(sum(reshape(Yn(cfg.sense_rows, keepj) .* Xc(:, keepj) .* rot, nk, Q, np), 2)) / sqrt(Q);
    end
    % ---- range profiles on the dr grid around the target ----
    Rp = rng_of(tpul);
    b_lo = floor((min(Rp) - 10) / dr); b_hi = ceil((max(Rp) + 10) / dr);
    rows = mod((b_lo:b_hi).', L) + 1; rb = (b_lo:b_hi).' * dr;
    prof = @(Z) profile_of(Z, w, kidx, L, rows);
    raw_s = prof(Zs); raw_n = prof(Zn);
    % ---- the reduced model at the same pulses ----
    Wfull = zeros(L, 1); Wfull(kidx) = w;
    hfull = L * ifft(Wfull);
    Kh = ceil(8 / dr);
    psf = @(d) interp1((-Kh:Kh).' * dr, [hfull(end - Kh + 1:end); hfull(1:Kh + 1)], d, 'linear', 0);
    A = a * sqrt(Q);
    red_s = A * psf(rb - Rp.') .* exp(-1i * 4 * pi * Rp.' / lam);
    red_n = prof((randn(numel(kk), P) + 1i * randn(numel(kk), P)) / sqrt(2));   % white per subcarrier
    % ---- backprojection onto the same pixels ----
    er = (pt(1:2) - cfg.uav_pos(1:2)) / norm(pt(1:2) - cfg.uav_pos(1:2)); ex = [-er(2); er(1)];
    g = -4:0.05:4; cc = -3:0.025:3;
    [Gm, Cm] = ndgrid(g, cc);
    px = pt(1) + Gm(:) * er(1) + Cm(:) * ex(1); py = pt(2) + Gm(:) * er(2) + Cm(:) * ex(2);
    wt = sense_window(struct('window_type', 'taylorwin', 'window_sll_dB', 40, 'taylor_nbar', 4), P);
    bp = @(Pr) backproject(Pr, rb, pos(tpul), px, py, wt, lam, numel(g), numel(cc));
    I = {bp(raw_s), bp(red_s)}; N = {bp(raw_n), bp(red_n)};
    for m = 1:2
        Pw = abs(I{m}).^2; [pk, ix] = max(Pw(:)); [i0, j0] = ind2sub(size(Pw), ix);
        r.width_g(m) = width3(Pw(:, j0), 0.05); r.width_c(m) = width3(Pw(i0, :).', 0.025);
        main = Pw >= 0.01 * pk;
        main = imdilate_box(main, 3);
        r.floor_dB(m) = 10 * log10(pk / median(Pw(~main)));
        r.snr_dB(m) = 10 * log10(pk / mean(abs(N{m}(:)).^2));
        r.peak(m) = pk;
    end
    r.peak_dB = 10 * log10(r.peak(1) / r.peak(2));
    r.pulses = P; r.symbols = Ntot;
end

function prof = profile_of(Z, w, kidx, L, rows)
% windowed range profiles of per-subcarrier pulses Z [numel(w) x P]
    Wf = zeros(L, size(Z, 2));
    Wf(kidx, :) = w(:) .* Z;
    full = L * ifft(Wf);
    prof = full(rows, :);
end

function img = backproject(Pr, rb, uav, px, py, wt, lam, ng, nc)
% sum over pulses of each pixel's profile at its own range, re-phased
    acc = zeros(numel(px), 1);
    for p = 1:size(Pr, 2)
        R = sqrt((px - uav(1, p)).^2 + (py - uav(2, p)).^2 + uav(3, p)^2);
        acc = acc + wt(p) * interp1(rb, Pr(:, p), R, 'linear', 0) .* exp(1i * 4 * pi * R / lam);
    end
    img = reshape(acc, ng, nc);
end

function wd = width3(v, step)
% -3 dB width of a power cut through its peak (linear interpolation)
    [pk, i0] = max(v); h = pk / 2;
    i1 = find(v(1:i0) < h, 1, 'last'); i2 = i0 - 1 + find(v(i0:end) < h, 1, 'first');
    if isempty(i1) || isempty(i2), wd = NaN; return; end
    x1 = i1 + (h - v(i1)) / (v(i1 + 1) - v(i1));
    x2 = i2 - 1 + (v(i2 - 1) - h) / (v(i2 - 1) - v(i2));
    wd = (x2 - x1) * step;
end

function m = imdilate_box(m, k)
% grow a logical mask by k pixels in each direction (no toolbox)
    m = conv2(double(m), ones(2 * k + 1), 'same') > 0;
end
