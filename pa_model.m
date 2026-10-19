function y = pa_model(cfg, x)
% PA_MODEL Rapp solid-state power amplifier, unit small-signal gain.
%
%   y = pa_model(cfg, x): y = x ./ (1 + (|x|/A)^(2p))^(1/(2p)), with the
%   saturation amplitude A set cfg.pa_ibo_dB above the waveform's average
%   power, (num_data_sc + num_pilot_sc)/N_fft per sample. OFDM peaks sit
%   ~10 dB above the average, so a few dB of back-off clips them and leaves
%   in-band distortion (EVM) on every subcarrier. cfg.pa_ibo_dB = Inf is an
%   ideal, linear transmitter.
    if isinf(cfg.pa_ibo_dB)
        y = x;
        return;
    end
    P_in = (cfg.num_data_sc + cfg.num_pilot_sc) / cfg.N_fft;
    A = sqrt(P_in * 10^(cfg.pa_ibo_dB / 10));
    p = cfg.pa_rapp_p;
    y = x ./ (1 + (abs(x) / A).^(2 * p)).^(1 / (2 * p));
end
