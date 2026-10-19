function [err_r, err_v, n_false, match] = associate_detections(det_r, det_v, truth_r, truth_v, cfg)
% ASSOCIATE_DETECTIONS Credit detections to targets inside BOTH the range and
%   the velocity gate (normalised Chebyshev distance < 1). A range-only gate
%   let noise hits with arbitrary velocity count as detections at low SNR.
%   Everything left unmatched is a false target. match(t) is the index of the
%   detection credited to target t (NaN if missed), so that callers can pick
%   up its angle.
    num_tgt = numel(truth_r);
    err_r = nan(1, num_tgt);
    err_v = nan(1, num_tgt);
    match = nan(1, num_tgt);
    matched = false(size(det_r));
    for t = 1:num_tgt
        if isempty(det_r)
            break;
        end
        dist = max(abs(det_r - truth_r(t)) / cfg.detection_gate_m, ...
                   abs(det_v - truth_v(t)) / cfg.detection_gate_mps);
        dist(matched) = Inf;
        [d_min, j] = min(dist);
        if d_min < 1
            matched(j) = true;
            match(t) = j;
            err_r(t) = det_r(j) - truth_r(t);
            err_v(t) = det_v(j) - truth_v(t);
        end
    end
    n_false = sum(~matched);
end
