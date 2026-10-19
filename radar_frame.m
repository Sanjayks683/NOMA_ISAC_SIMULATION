function [rx, tx_time, si_ref, tx_grid] = radar_frame(cfg, targets, amp, P_tx_dBm)
% RADAR_FRAME One received radar frame with everything cfg switches on.
%
%   [rx, tx_time, si_ref, tx_grid] = radar_frame(cfg, targets, amp, P_tx_dBm)
%     targets, amp - as radar_echo (amp per element, sqrt(radar_snr))
%     rx      - [cfg.num_rx_samples x cfg.num_rx]: target echoes + receiver
%               noise, plus ground clutter (cfg.clutter_on) and transmitter
%               self-interference (finite cfg.si_isolation_dB)
%     tx_time - the digital waveform, the radar's matched-filter reference
%     si_ref  - the canceller's reference: tx_time, or the PA output when
%               cfg.si_ref is 'pa_output'
%   The transmitted signal passes through the PA model and carries the UAV
%   oscillator's phase noise, which the receiver shares.
    [tx_time, tx_grid] = phase1_waveform(cfg);
    tx_sig = pa_model(cfg, tx_time);
    pn = [];
    if ~(isinf(cfg.pn_uav_dBc) && cfg.pn_uav_dBc < 0)
        pn = phase_noise(cfg, cfg.num_rx_samples, cfg.pn_uav_dBc);
    end
    rx = radar_echo(tx_sig, cfg, targets, amp, pn) + radar_noise(cfg);
    if cfg.clutter_on
        rx = rx + radar_clutter(tx_sig, cfg, P_tx_dBm, pn);
    end
    if isfinite(cfg.si_isolation_dB)
        rx = rx + radar_si(tx_sig, cfg, P_tx_dBm, pn);
    end
    if strcmp(cfg.si_ref, 'pa_output')
        si_ref = tx_sig;
    else
        si_ref = tx_time;
    end
end
