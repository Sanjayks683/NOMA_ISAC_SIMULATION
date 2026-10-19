function echo = radar_echo(tx_sig, cfg, targets, amp, pn)
% RADAR_ECHO Noise-free monostatic echo of the ISAC waveform (Phase II, sensing half).
%
%   echo = radar_echo(tx_sig, cfg, targets, amp, pn)
%     tx_sig  - transmitted time signal [num_samples x 1]: phase1's waveform,
%               after pa_model when the PA is modelled
%     targets - struct array with fields target_range, v_radial and, for an
%               array, u (direction cosine along cfg.array_axis; 0 if absent)
%     amp     - per-target amplitude per resource element and per element,
%               normally sqrt(radar_snr(...)); a scalar applies to every target
%     pn      - optional phase of the UAV oscillator [cfg.num_rx_samples x 1]
%               (phase_noise); the transmitter and the radar receiver share it
%     echo    - [cfg.num_rx_samples x cfg.num_rx]
%
%   The caller adds receiver noise of unit variance per sample (radar_noise),
%   so that sqrt(radar_snr) amplitudes give the link-budget SNR. Splitting the
%   noise out lets the range sweep reuse one echo shape across several
%   transmit powers and RCS values.
%
%   The delay is applied to the whole frame as a band-limited (fractional)
%   delay: one long FFT, a linear phase ramp, one inverse FFT. Unlike the
%   former per-symbol cyclic phase ramp, this is right for ANY delay, so an
%   echo from beyond the cyclic prefix spills into the next symbol exactly as
%   it would in the air; the receiver records cfg.num_rx_samples, past the end
%   of the transmission, for the late range gates.

    num_samples = numel(tx_sig);
    Nrx = cfg.num_rx_samples;
    if nargin < 5 || isempty(pn)
        pn = [];
    end
    if isscalar(amp)
        amp = repmat(amp, 1, numel(targets));
    end

    x = tx_sig(:);
    if ~isempty(pn)
        x = x .* exp(1i * pn(1:num_samples));
    end
    % Zero padding keeps the delayed frame from wrapping round.
    Nf = 2^nextpow2(Nrx + 64);
    X = fft(x, Nf);
    f = [0:Nf/2-1, -Nf/2:-1].' * (cfg.fs / Nf);
    t = (0:Nrx-1).' / cfg.fs;   % time of every received sample

    echo = zeros(Nrx, cfg.num_rx);
    for tgt_idx = 1:numel(targets)
        tgt = targets(tgt_idx);
        tau = 2 * tgt.target_range / cfg.c;           % round-trip delay
        delayed = ifft(X .* exp(-1i * 2 * pi * f * tau));
        % Two-way Doppler, continuous across the frame (includes the small
        % intra-symbol ICI)
        fd = 2 * tgt.v_radial / cfg.lambda;
        s = amp(tgt_idx) * delayed(1:Nrx) .* exp(1i * 2 * pi * fd * t);
        if isfield(tgt, 'u') && ~isempty(tgt.u)
            u = tgt.u;
        else
            u = 0;
        end
        echo = echo + s * array_steering(cfg, u).';
    end
    if ~isempty(pn)
        % Mixing with the same oscillator leaves pn(t - tau) - pn(t).
        echo = echo .* exp(-1i * pn);
    end
end
