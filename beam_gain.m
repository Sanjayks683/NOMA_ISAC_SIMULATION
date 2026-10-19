function g = beam_gain(cfg, u)
% BEAM_GAIN Power gain of the best detection beam towards direction cosine u.
%
%   g = beam_gain(cfg, u) returns max_b |w_b' * a(u)|^2 for each u: num_rx for
%   a beam centred on u without taper, less the taper and straddle losses on
%   the actual beam grid. Used where one target in noise is simulated through
%   a single channel standing in for the beamformed one (the range sweep).
    if cfg.num_rx == 1
        g = ones(size(u));
        return;
    end
    g = reshape(max(abs(cfg.beam_weights' * array_steering(cfg, u)).^2, [], 1), size(u));
end
