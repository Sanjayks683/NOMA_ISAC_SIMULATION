function si = radar_si(tx_sig, cfg, P_tx_dBm, pn)
% RADAR_SI Transmitter self-interference at the radar receiver.
%
%   si = radar_si(tx_sig, cfg, P_tx_dBm, pn) returns the Tx-to-Rx leakage on
%   every receive channel, [cfg.num_rx_samples x cfg.num_rx], in the same
%   units as radar_echo (unit receiver noise per sample). Zero when
%   cfg.si_isolation_dB is Inf.
%
%   The UAV transmits and receives at the same time, so the transmitted signal
%   couples straight into the receiver cfg.si_isolation_dB below the transmit
%   power (antenna separation plus any analog cancellation). The coupling is
%   modelled as a static 3-tap channel at 0-2 samples (power profile 1, 0.1,
%   0.01, random phases per element and per frame): it sits at zero range and
%   zero Doppler, and at 60 dB isolation it is ~40 dB above the noise per
%   sample. The shared oscillator's phase noise cancels at this short delay.
%   phase4_radar_processor removes it with a least-squares canceller.
    si = zeros(cfg.num_rx_samples, cfg.num_rx);
    if isinf(cfg.si_isolation_dB)
        return;
    end
    if nargin < 4
        pn = [];
    end
    P_t = 10^((P_tx_dBm - 30) / 10);
    N = cfg.k_B * cfg.T0 * 10^(cfg.NF_radar_dB / 10) * cfg.fs;
    P_x = (cfg.num_data_sc + cfg.num_pilot_sc) / cfg.N_fft;
    scale = sqrt(P_t * 10^(-cfg.si_isolation_dB / 10) / N / P_x);

    x = zeros(cfg.num_rx_samples, 1);
    x(1:numel(tx_sig)) = tx_sig(:);
    if ~isempty(pn)
        x = x .* exp(1i * pn);
    end
    profile = [1, 0.1, 0.01];
    profile = sqrt(profile / sum(profile));
    for ch = 1:cfg.num_rx
        h = scale * profile .* exp(1i * 2 * pi * rand(1, numel(profile)));
        si(:, ch) = filter(h, 1, x);
    end
    if ~isempty(pn)
        si = si .* exp(-1i * pn);
    end
end
