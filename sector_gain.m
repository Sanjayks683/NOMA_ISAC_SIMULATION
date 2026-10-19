function g = sector_gain(cfg, az_deg, dep_deg, which)
% SECTOR_GAIN Normalised power pattern (<= 1) of the transmit sector or a
%   receive element, at azimuth az_deg (from the x axis) and depression
%   dep_deg (below the horizon). Inputs broadcast.
%
%   which = 'tx' - the sector beam, cfg.sector_beamwidth_deg wide
%           'rx' - one receive element, cfg.rx_element_beamwidth_deg wide
%   Both point at cfg.sector_center_deg. The pattern is flat over the
%   beamwidth (the link budget's constant-gain assumption), then falls
%   linearly in dB over cfg.sector_rolloff_deg to cfg.sector_sll_dB, the
%   sidelobe and back-lobe floor.
    switch which
        case 'tx'
            width = cfg.sector_beamwidth_deg;
        case 'rx'
            width = cfg.rx_element_beamwidth_deg;
        otherwise
            error('sector_gain:Which', 'which must be ''tx'' or ''rx''.');
    end
    d_az = abs(mod(az_deg - cfg.sector_center_deg(1) + 180, 360) - 180);
    d_el = abs(dep_deg - cfg.sector_center_deg(2));
    floor_dB = -cfg.sector_sll_dB;
    loss_dB = floor_dB / cfg.sector_rolloff_deg * ...
        (max(d_az - width(1)/2, 0) + max(d_el - width(2)/2, 0));
    g = 10.^(-min(loss_dB, floor_dB) / 10);
end
