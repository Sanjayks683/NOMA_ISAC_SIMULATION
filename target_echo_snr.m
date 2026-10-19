function snr_re = target_echo_snr(cfg, P_tx_dBm, targets)
% TARGET_ECHO_SNR Echo SNR per resource element of each scenario target.
%
%   snr_re = target_echo_snr(cfg, P_tx_dBm)          - cfg.targets
%   snr_re = target_echo_snr(cfg, P_tx_dBm, targets) - the given targets
%
%   radar_snr (free-space radar equation) times each target's echo loss:
%   targets(t).echo_loss_dB, the two-way rubble loss of a buried target
%   (parameters_config: the Survivor carries twice its link's rubble loss
%   unless survivor_buried is false). A target without the field has none.
    if nargin < 3
        targets = cfg.targets;
    end
    loss_dB = zeros(1, numel(targets));
    if isfield(targets, 'echo_loss_dB')
        loss_dB = [targets.echo_loss_dB];
    end
    snr_re = radar_snr(cfg, [targets.target_range], [targets.rcs], P_tx_dBm) .* 10.^(-loss_dB / 10);
end
