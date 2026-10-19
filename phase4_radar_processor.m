function [range_doppler_map, cfar_detections, range_axis, velocity_axis, detected_ranges, detected_velocities, cfar_info, detected_u] = phase4_radar_processor(rx_radar, tx_time_signal, cfg, si_ref)
% phase4_radar_processor Implements Phase IV: Radar Data Cube Formation and Integrated Sensing Processing
%
% Inputs:
%   rx_radar       - Received radar signal, [cfg.num_rx_samples x cfg.num_rx]
%                    (one column per receive element)
%   tx_time_signal - Transmitted ISAC signal in time domain (column vector),
%                    the digital waveform the radar knows
%   cfg            - Configuration struct from parameters_config()
%   si_ref         - optional reference for the self-interference canceller
%                    (e.g. an observation of the PA output); defaults to
%                    tx_time_signal
%
% Outputs:
%   range_doppler_map - 2D range-Doppler power [N_range_keep x N_doppler];
%                       with an array, the maximum over the detection beams
%   cfar_detections   - Binary matrix of CFAR threshold crossings (any beam)
%   range_axis        - Physical range axis (meters)
%   velocity_axis     - Physical velocity axis (m/s)
%   detected_ranges   - Ranges of detected targets (vector)
%   detected_velocities - Velocities of detected targets (vector)
%   cfar_info         - struct: power (the tested map(s), [range x Doppler x
%                       beam]), noise_average (NaN where untested), tested
%                       (logical mask), alpha (threshold factor used), n_train
%   detected_u        - direction cosine of each detection along
%                       cfg.array_axis (NaN for a single receive channel)

    % Extract parameters from config
    N_fft = cfg.N_fft;
    N_cp = cfg.N_cp;
    num_symbols = cfg.num_symbols;

    c = cfg.c; % Speed of light
    fc = cfg.fc; % Carrier frequency
    delta_f = cfg.delta_f; % Subcarrier spacing
    lambda = c / fc; % Wavelength

    % OFDM symbol duration calculations
    T_samp = 1 / (N_fft * delta_f);
    T_ofdm = (N_fft + N_cp) * T_samp;

    rx = reshape(rx_radar, cfg.num_rx_samples, []);
    num_ch = size(rx, 2);

    % --- Step 0: Self-interference cancellation ---
    % The Tx-to-Rx leakage is static and short, so a least-squares FIR fit of
    % the known transmit signal to the received one, subtracted, removes it
    % down to what the reference does not describe (PA distortion, if the
    % reference is the digital waveform). The echoes and the noise are
    % uncorrelated with the reference at these lags and barely bias the fit.
    if cfg.si_cancel && isfinite(cfg.si_isolation_dB)
        if nargin < 4 || isempty(si_ref)
            si_ref = tx_time_signal;
        end
        rx = cancel_si(rx, si_ref, cfg.si_est_taps);
    end

    % --- Step 1: Reference symbols ---
    % FFT (scaled by 1/sqrt(N_fft)) of each transmitted symbol after its CP.
    % fftshift returns the centred grid that cfg.sense_rows is defined
    % against, which also makes the rows monotonic in frequency -- required
    % for the range IFFT.
    tx_mat = reshape(tx_time_signal, N_fft + N_cp, num_symbols);
    tx_fft = fftshift(fft(tx_mat(N_cp + 1:end, :), N_fft, 1), 1) / sqrt(N_fft);

    % --- Step 2: Channel Transfer Function over the Whole Occupied Band ---
    % Every active subcarrier is used, not only the pilots: the transmitter
    % knows its data symbols, and four times the samples is +6 dB of
    % integration gain and half the range CRB standard deviation. The band is
    % contiguous (sense_rows), so the samples are uniformly spaced by delta_f;
    % the DC null inside it has X = 0 and simply contributes nothing.
    %
    % Matched filter Y.*conj(X) rather than division Y./X: the superposed NOMA
    % symbols form a 16-point constellation whose inner points have |X|^2 = 0.2,
    % and dividing by them amplifies the noise on those cells five-fold.
    X = tx_fft(cfg.sense_rows, :);
    active = abs(X) > 0;
    Xc = conj(X) / mean(abs(X(active)).^2);

    % --- Step 3: Fast-Time Processing (Range Estimation), gate by gate ---
    % Gate g takes each symbol's FFT window g*N_cp samples later than the
    % usual one. An echo delayed by tau samples, g*N_cp <= tau <= (g+1)*N_cp,
    % then fills that window with a cyclic shift of its own symbol by
    % tau - g*N_cp: the CP condition holds again, relative to the shifted
    % window. Each gate's range profile is valid for its own N_cp delays
    % (range_gate_bins bins); the gates are stitched into one profile. An echo
    % from another gate reaches a window partly from the next or previous
    % symbol, so it adds a noise-like floor there instead of a peak; a target
    % close to a gate edge loses coherence gradually, not abruptly.
    N_band = numel(cfg.sense_rows);
    range_window = sense_window(cfg, N_band);
    G = cfg.num_range_gates;
    bpg = cfg.range_gate_bins;
    range_profiles = zeros(cfg.N_range_keep, num_symbols, num_ch);
    base = (1:N_fft).' + N_cp + (0:num_symbols-1) * (N_fft + N_cp);
    for g = 0:G-1
        idx = base + g * N_cp;
        Y = reshape(rx(idx(:), :), N_fft, num_symbols, num_ch);
        Y = fftshift(fft(Y, N_fft, 1), 1) / sqrt(N_fft);
        rp = ifft(Y(cfg.sense_rows, :, :) .* Xc .* range_window, cfg.N_range, 1);
        if g < G - 1
            rows = 1:bpg;
        else
            % The last gate also supplies the CFAR training rows beyond it:
            % no echo lies there, so they hold noise.
            rows = 1:(cfg.N_range_keep - g * bpg);
        end
        range_profiles(g * bpg + rows, :, :) = rp(rows, :, :);
    end

    % --- Step 4: Slow-Time Processing (Doppler/Velocity Estimation) ---
    N_doppler = cfg.N_doppler; % Zero-padding for Doppler resolution
    doppler_window = sense_window(cfg, num_symbols).'; % Row vector
    cube = fftshift(fft(range_profiles .* doppler_window, N_doppler, 2), 2);
    N_range = size(cube, 1);

    % --- Step 4b: Digital beamforming ---
    % One tapered beam per cfg.beam_u direction; unit-norm weights keep the
    % noise power per cell the same as on a single element.
    if num_ch > 1
        P = abs(reshape(reshape(cube, [], num_ch) * conj(cfg.beam_weights), N_range, N_doppler, [])).^2;
    else
        P = abs(cube).^2;
    end

    % --- Step 5: Generate Physical Axes ---
    % These must match the actual DFT bin centres. linspace(0, max, N) and
    % linspace(-fmax, fmax, N) both include BOTH endpoints, which stretches the
    % bin spacing by N/(N-1) and, for the two-sided Doppler axis, leaves no bin
    % at zero Doppler.
    range_axis = (0:N_range-1) * (c / (2 * delta_f * cfg.N_range));

    % Velocity axis (physics: velocity = fd * lambda / 2).
    % Slow-time sampling rate is 1/T_ofdm; fftshifted bins run -N/2 .. N/2-1.
    doppler_axis = (-N_doppler/2 : N_doppler/2 - 1) * (1 / (N_doppler * T_ofdm));
    velocity_axis = doppler_axis * lambda / 2;

    % --- Step 6: 2D CA-CFAR Target Detection, on every beam ---
    [det3, cfar_info] = ca_cfar_2d(P, cfg);
    range_doppler_map = max(P, [], 3);
    cfar_detections = any(det3, 3);

    % --- Step 7: Extract Detected Target Parameters ---
    % Peaks are taken strongest first. Each accepted peak claims every
    % threshold crossing inside its mainlobe box (cfg.nms_box in range and
    % Doppler, the beam guard across beams), which is non-maximum
    % suppression: a fixed +-3-cell cluster would split one 12-cell-wide
    % mainlobe into two reports.
    detected_ranges = [];
    detected_velocities = [];
    detected_u = [];
    lin = find(det3);
    if isempty(lin)
        return;
    end
    [det_r, det_d, det_b] = ind2sub(size(P), lin);
    det_p = P(lin);
    [det_p, order] = sort(det_p, 'descend');
    det_r = det_r(order);
    det_d = det_d(order);
    det_b = det_b(order);

    Rg = cfg.nms_box(1);
    Dg = cfg.nms_box(2);
    Bg = cfg.beam_guard;
    sidelobe_ratio = 10^(-cfg.sidelobe_reject_dB / 10);
    array_ratio = 10^(-cfg.array_reject_dB / 10);
    claimed = false(size(det_r));
    peaks = zeros(0, 3); % [range_idx, doppler_idx, power] of accepted peaks

    % Sub-bin peak refinement uses the log-magnitude of the peak cell and
    % its two neighbours in each dimension. Without it the estimate is
    % quantised to the bin grid and the reported RMSE just measures half a
    % bin width rather than estimator accuracy.
    dr_bin = range_axis(2) - range_axis(1);
    dv_bin = velocity_axis(2) - velocity_axis(1);
    log_map = @(r, d, b) 10*log10(P(r, d, b) + realmin);

    for i = 1:numel(det_r)
        if claimed(i)
            continue;
        end
        box = abs(det_r - det_r(i)) <= Rg & abs(det_d - det_d(i)) <= Dg & abs(det_b - det_b(i)) <= Bg;
        claimed(box) = true;

        % Processing artefacts of a strong return lie along its range row and
        % Doppler column: the DC-null pedestal (-46.8 dB, flat in range) and
        % the window sidelobes. A peak on either strip of a stronger accepted
        % peak, and more than sidelobe_reject_dB below it, is such an artefact.
        % Without this, a stronger link budget turns them into ghost targets.
        on_strip = abs(peaks(:, 1) - det_r(i)) <= Rg | abs(peaks(:, 2) - det_d(i)) <= Dg;
        if any(on_strip & det_p(i) < sidelobe_ratio * peaks(:, 3))
            continue;
        end
        % The array's sidelobes put a copy of every strong return into the
        % other beams at the same range and Doppler, array_psl_dB down.
        same_cell = abs(peaks(:, 1) - det_r(i)) <= Rg & abs(peaks(:, 2) - det_d(i)) <= Dg;
        if any(same_cell & det_p(i) < array_ratio * peaks(:, 3))
            continue;
        end
        peaks(end+1, :) = [det_r(i), det_d(i), det_p(i)]; %#ok<AGROW>

        best_r_idx = det_r(i);
        best_d_idx = det_d(i);
        b = det_b(i);

        % Refine the peak to sub-bin resolution in both dimensions, then
        % convert to physical units.
        delta_r = 0;
        if best_r_idx > 1 && best_r_idx < N_range
            delta_r = parabolic_offset(log_map(best_r_idx-1, best_d_idx, b), ...
                                       log_map(best_r_idx,   best_d_idx, b), ...
                                       log_map(best_r_idx+1, best_d_idx, b));
        end

        delta_d = 0;
        if best_d_idx > 1 && best_d_idx < N_doppler
            delta_d = parabolic_offset(log_map(best_r_idx, best_d_idx-1, b), ...
                                       log_map(best_r_idx, best_d_idx,   b), ...
                                       log_map(best_r_idx, best_d_idx+1, b));
        end

        r_peak = range_axis(best_r_idx)    + delta_r * dr_bin;
        v_peak = velocity_axis(best_d_idx) + delta_d * dv_bin;

        % Direction: maximum-likelihood single-source fit to the element
        % snapshot at the peak cell (untapered, so the full aperture is used)
        if num_ch > 1
            u_peak = estimate_angle(reshape(cube(best_r_idx, best_d_idx, :), [], 1), cfg, cfg.beam_u(b));
        else
            u_peak = NaN;
        end

        % Velocity constraint: ignore implausibly fast detections
        if abs(v_peak) <= cfg.max_target_speed
            detected_ranges = [detected_ranges, r_peak]; %#ok<AGROW>
            detected_velocities = [detected_velocities, v_peak]; %#ok<AGROW>
            detected_u = [detected_u, u_peak]; %#ok<AGROW>
        end
    end

end

function rx = cancel_si(rx, ref, L)
% CANCEL_SI Least-squares FIR fit of ref (lags 0..L-1) to every channel, subtracted.
    n = size(rx, 1);
    r = zeros(n, 1);
    r(1:numel(ref)) = ref(:);
    A = zeros(n, L);
    for l = 0:L-1
        A(l+1:end, l+1) = r(1:end-l);
    end
    rx = rx - A * (A \ rx);
end

function u_hat = estimate_angle(z, cfg, u_centre)
% ESTIMATE_ANGLE Beamscan (single-source ML) over +-2 beam spacings around the
%   detecting beam, then parabolic refinement of the peak in dB.
    du = 1 / cfg.num_rx;
    step = du / 50;
    ug = u_centre + (-2*du:step:2*du);
    ug = ug(abs(ug) <= 1);
    pw = 10*log10(abs(array_steering(cfg, ug)' * z).^2 + realmin);
    [~, k] = max(pw);
    u_hat = ug(k);
    if k > 1 && k < numel(ug)
        u_hat = u_hat + step * parabolic_offset(pw(k-1), pw(k), pw(k+1));
    end
end

function [detections, info] = ca_cfar_2d(P, cfg)
% CA_CFAR_2D Cell-averaging CFAR over each 2D range-Doppler map P(:, :, b),
%   vectorised with a summed-area table (bit-identical to the original nested
%   loop). Uses cfg.cfar_alpha when cfar_calibrate has set it, otherwise the
%   textbook factor for independent exponential training cells.
    [N_range, N_doppler, ~] = size(P);
    num_guard = cfg.cfar_guard; % [range_guard, doppler_guard]
    num_train = cfg.cfar_train; % [range_train, doppler_train]

    % Number of training cells = Total window size - Guard window size
    total_cells = (2 * (num_train(1) + num_guard(1)) + 1) * ...
                  (2 * (num_train(2) + num_guard(2)) + 1);
    guard_cells = (2 * num_guard(1) + 1) * (2 * num_guard(2) + 1);
    N_train_cells = total_cells - guard_cells;

    if isfield(cfg, 'cfar_alpha') && ~isempty(cfg.cfar_alpha)
        alpha_cfar = cfg.cfar_alpha;
    else
        alpha_cfar = N_train_cells * (cfg.cfar_Pfa^(-1/N_train_cells) - 1);
    end

    detections = false(size(P));
    noise_average = nan(size(P));
    tested = false(size(P));

    S = zeros(N_range + 1, N_doppler + 1, size(P, 3));
    S(2:end, 2:end, :) = cumsum(cumsum(P, 1), 2);

    Rt = num_train(1) + num_guard(1); % half-height of the full window
    Dt = num_train(2) + num_guard(2); % half-width of the full window
    Rg = num_guard(1);
    Dg = num_guard(2);

    if N_range > 2*Rt && N_doppler > 2*Dt
        r = (1 + Rt : N_range - Rt).';  % CUT rows    (column vector)
        d = (1 + Dt : N_doppler - Dt);  % CUT columns (row vector)

        % Sum over the full training+guard+CUT window
        outer = S(r+Rt+1, d+Dt+1, :) - S(r-Rt, d+Dt+1, :) - S(r+Rt+1, d-Dt, :) + S(r-Rt, d-Dt, :);
        % Sum over the guard+CUT window only
        inner = S(r+Rg+1, d+Dg+1, :) - S(r-Rg, d+Dg+1, :) - S(r+Rg+1, d-Dg, :) + S(r-Rg, d-Dg, :);

        noise_average(r, d, :) = (outer - inner) / N_train_cells;
        tested(r, d, :) = true;
        detections(r, d, :) = P(r, d, :) > alpha_cfar * noise_average(r, d, :);
    end

    info.power = P;
    info.noise_average = noise_average;
    info.tested = tested;
    info.alpha = alpha_cfar;
    info.n_train = N_train_cells;
end

function delta = parabolic_offset(y_minus, y_zero, y_plus)
% PARABOLIC_OFFSET Sub-bin peak offset, in bins, from three log-magnitude samples.
%   Fits a parabola through the points at x = -1, 0, +1 and returns the vertex
%   position. Returns 0 when the samples do not describe a concave peak or when
%   the implied shift exceeds half a bin, so that a noisy or edge-clipped
%   cluster is never pushed further from the truth than the raw bin index.
    denom = y_minus - 2*y_zero + y_plus;
    if ~isfinite(denom) || denom >= 0
        delta = 0;
        return;
    end
    delta = 0.5 * (y_minus - y_plus) / denom;
    if ~isfinite(delta) || abs(delta) > 0.5
        delta = 0;
    end
end
