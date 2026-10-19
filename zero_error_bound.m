function ub = zero_error_bound(n, conf)
% ZERO_ERROR_BOUND Upper confidence bound on a probability after zero failures.
%
%   ub = zero_error_bound(n) is the exact one-sided 95% (Clopper-Pearson)
%   upper limit on the failure probability after 0 failures in n independent
%   trials, 1 - 0.05^(1/n), about 3/n (the "rule of three"). For 153,600
%   trials it is 1.95e-5. zero_error_bound(n, conf) uses confidence conf.
%
%   1/n is only where a zero-error point is plotted; it is not a bound.
%   Errors within one frame are correlated (flat fading over ~47 symbols), so
%   Phase V reports two bounds for a point with no errors:
%     - independent trials (n = codewords or bits): valid only if every
%       codeword (bit) fails independently; with fading, failures cluster
%       within a frame, so this value is optimistic;
%     - frames (n = frames): a bound on the probability that a frame holds
%       any failure, which is never below the per-codeword (or per-bit)
%       rate, so it needs no assumption about dependence inside a frame,
%       only independent frames (fresh fading, noise and data). It is
%       conservative.
%   A bound under the actual within-frame dependence is not computed; with
%   positively correlated failures it would be expected between the two,
%   but only the frame-level value is guaranteed.
    if nargin < 2
        conf = 0.95;
    end
    ub = 1 - (1 - conf) .^ (1 ./ n);
end
