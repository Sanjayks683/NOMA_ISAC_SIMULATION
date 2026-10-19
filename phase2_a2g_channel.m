function [rx_user1, rx_user2, h_u1, h_u2, rlz] = phase2_a2g_channel(tx_grid, cfg, EbNo_dB, rlz)
    % PHASE2_A2G_CHANNEL Implements Phase II: Air-to-Ground Communication Channels.
    % Models time-correlated Rician fading for the two NOMA users, applies the
    % channel in the frequency domain, converts back to time domain and adds
    % AWGN for the given Eb/No. The radar echo (the sensing half of Phase II)
    % is generated separately by radar_echo.m, because its SNR follows the
    % radar link budget rather than the comm Eb/No axis.
    %
    % rlz (optional input and output) holds the random draws of the two comm
    % links: the unit-power NLoS processes, the unit-variance noise vectors
    % and the oscillator phase noise. Passing the rlz returned by the NOMA
    % call into the OMA call runs both schemes through identical fading and
    % noise (common random numbers), so the NOMA-OMA difference is not buried
    % in independent channel draws.
    %
    % h_u1, h_u2: the channel on every subcarrier. Flat fading (the default,
    % cfg.delay_spread_ns = 0) gives one gain per symbol, [1 x num_symbols];
    % with multipath the scattered part is spread over cfg.ce_taps delay
    % taps with an exponential power profile, and h is [N_fft x num_symbols].
    % Either way each subcarrier sees the same Rician marginal (K unchanged).

    % Extract configuration parameters
    N_fft = cfg.N_fft;
    cp_len = cfg.N_cp;
    fs = cfg.fs;
    num_symbols = size(tx_grid, 2);
    num_samples = (N_fft + cp_len) * num_symbols;
    num_taps = cfg.ce_taps;

    if nargin < 4 || isempty(rlz)
        % Scattered component: Clarke/Jakes correlation J0(2*pi*fd*k*T_ofdm)
        % at every lag k (jakes_process).
        rlz.g_u1 = jakes_process(num_symbols, cfg.fd_max_nlos, cfg.T_ofdm, num_taps);
        rlz.g_u2 = jakes_process(num_symbols, cfg.fd_max_nlos, cfg.T_ofdm, num_taps);
        rlz.w_u1 = (randn(num_samples, 1) + 1i * randn(num_samples, 1)) / sqrt(2);
        rlz.w_u2 = (randn(num_samples, 1) + 1i * randn(num_samples, 1)) / sqrt(2);
        % UAV transmitter and ground receiver oscillators: independent Wiener
        % processes, so the linewidths (and the 1 MHz levels) add.
        L_link = 10*log10(10^(cfg.pn_uav_dBc / 10) + 10^(cfg.pn_ue_dBc / 10));
        rlz.pn_u1 = phase_noise(cfg, num_samples, L_link);
        rlz.pn_u2 = phase_noise(cfg, num_samples, L_link);
    end

    % --- A. Rician Fading Channel for Both Users ---
    % Time vector for each OFDM symbol start time
    % Physics: t_sym represents the absolute time at the start of each symbol block
    t_sym = (0:num_symbols-1) * (N_fft + cp_len) / fs;

    % Each user is co-located with a radar target, so it carries that target's
    % one-way LoS Doppler rather than a single shared one.
    % Physics: the LoS component has a deterministic Doppler phase rotation;
    % the NLoS component is a time-correlated complex Gaussian process.
    h_u1 = rician_channel(cfg, cfg.K_factor_dB_strong, cfg.fd_user1, t_sym, rlz.g_u1);
    h_u2 = rician_channel(cfg, cfg.K_factor_dB_weak, cfg.fd_user2, t_sym, rlz.g_u2);

    % --- B. Apply Channel to Frequency-Domain Grid ---
    % Flat fading: each frequency column scaled by that symbol's gain (implicit
    % expansion of the row vector). Multipath: element by element. The largest
    % delay stays inside the CP, so either is exact for CP-OFDM.
    rx_grid_u1 = tx_grid .* h_u1;
    rx_grid_u2 = tx_grid .* h_u2;

    % Convert back to time domain using IFFT + CP insertion (all symbols at once)
    ifft_u1 = sqrt(N_fft) * ifft(ifftshift(rx_grid_u1, 1), N_fft, 1);
    ifft_u2 = sqrt(N_fft) * ifft(ifftshift(rx_grid_u2, 1), N_fft, 1);

    rx_time_u1 = reshape([ifft_u1(end-cp_len+1:end, :); ifft_u1], [], 1) .* exp(1i * rlz.pn_u1);
    rx_time_u2 = reshape([ifft_u2(end-cp_len+1:end, :); ifft_u2], [], 1) .* exp(1i * rlz.pn_u2);

    % --- C. SNR and AWGN ---
    % Noise is referenced to the transmitted power (see link_noise_power), so a
    % deep fade genuinely lowers the received SNR. The weak user additionally
    % pays weak_user_penalty_dB of path loss (rubble and distance).
    [noise_strong, noise_weak] = link_noise_power(cfg, EbNo_dB);
    rx_user1 = rx_time_u1 + sqrt(noise_strong) * rlz.w_u1;
    rx_user2 = rx_time_u2 + sqrt(noise_weak) * rlz.w_u2;
end

function h = rician_channel(cfg, K_dB, fd_los, t_sym, g)
% RICIAN_CHANNEL LoS + scattered channel: [1 x M] for one tap, [N_fft x M]
%   for several (tap l at delay l/fs, power profile exp(-l/(fs*tau_rms))).
    K = 10^(K_dB / 10);
    h_los = sqrt(K / (K + 1)) * exp(1i * 2 * pi * fd_los * t_sym);
    num_taps = size(g, 2);
    if num_taps == 1
        h = h_los + sqrt(1 / (K + 1)) * g.';
        return;
    end
    p = exp(-(0:num_taps-1) / (cfg.fs * cfg.delay_spread_ns * 1e-9));
    p = p / sum(p);
    f = ((1:cfg.N_fft).' - cfg.N_fft/2 - 1) * cfg.delta_f;   % centred grid
    steer = exp(-1i * 2 * pi * f * (0:num_taps-1) / cfg.fs);   % [N_fft x taps]
    h = h_los + sqrt(1 / (K + 1)) * steer * (sqrt(p.') .* g.');
end
