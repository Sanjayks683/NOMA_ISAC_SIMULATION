function [phi, c] = sar_autofocus_poly(B, order, n_sweeps)
% SAR_AUTOFOCUS_POLY Sharpness autofocus over a smooth phase only.
%
%   [phi, c] = sar_autofocus_poly(B, order, n_sweeps)
%     B     - [Npix x Q] sub-aperture images that sum to the image
%     order - highest Legendre order of the correction (orders 2..order)
%     phi   - [Q x 1] correction, I = B * exp(j*phi); c its Legendre coefficients
%
%   sar_autofocus optimises Q free phases and projects them onto a smooth
%   curve after each sweep. That works on a large window, but in a small
%   window free phases can gather clutter energy from well outside it (each
%   sub-aperture image is Q times coarser than the image) into one bright
%   spot, which then outweighs a weak target. Here the search is over the
%   smooth curve itself: the Legendre coefficients of orders 2..order. The
%   constant and linear parts are left out, because they do not blur the
%   image and a linear phase would shift energy into or out of the window.
%   Sharpness sum(|I|^4) is maximised by coordinate search: the first sweep
%   scans each coefficient over +-6 rad in 1 rad steps and refines to 0.1 rad,
%   and later sweeps refine around the current values (+-0.3 rad). The grid
%   makes the search robust to the side maxima a large phase error produces;
%   two sweeps take about 155 sharpness evaluations.
    if nargin < 3 || isempty(n_sweeps)
        n_sweeps = 2;
    end
    Q = size(B, 2);
    t = linspace(-1, 1, Q).';
    L = zeros(Q, order - 1);
    for m = 2:order
        L(:, m - 1) = legendre_p(m, t);
    end
    B = single(B / sqrt(mean(abs(sum(B, 2)).^2)));
    S = @(c) double(sum(abs(B * single(exp(1i * (L * c)))).^4));
    c = zeros(order - 1, 1);
    for sweep = 1:n_sweeps
        for m = 1:order - 1
            if sweep == 1
                steps = {-6:1:6, -0.5:0.1:0.5};
                base = [0, NaN];
            else
                steps = {-0.3:0.1:0.3};
                base = c(m);
            end
            for s = 1:numel(steps)
                if isnan(base(min(s, end))), b0 = c(m); else, b0 = base(s); end
                vals = zeros(size(steps{s}));
                for g = 1:numel(steps{s})
                    cc = c; cc(m) = b0 + steps{s}(g);
                    vals(g) = S(cc);
                end
                [~, k] = max(vals);
                c(m) = b0 + steps{s}(k);
            end
        end
    end
    phi = L * c;
end

function y = legendre_p(m, t)
% Legendre polynomial P_m(t) by the three-term recurrence.
    y0 = ones(size(t));
    if m == 0, y = y0; return; end
    y1 = t;
    for k = 2:m
        y2 = ((2*k - 1) * t .* y1 - (k - 1) * y0) / k;
        y0 = y1; y1 = y2;
    end
    y = y1;
end
