function g = jakes_process(num_symbols, fd, T, num_taps)
% JAKES_PROCESS Unit-power complex Gaussian fading with Clarke/Jakes correlation.
%
%   g = jakes_process(num_symbols, fd, T, num_taps) returns [num_symbols x
%   num_taps] samples, one column per independent tap, taken every T seconds
%   from a process whose autocorrelation is exactly Clarke's
%       E[g(m+k) g(m)^*] = J0(2*pi*fd*k*T)
%   at every lag k, not only the first. Each column is C^(1/2)*w, with C the
%   Toeplitz covariance of the frame and w white CN(0,1), so it starts in the
%   stationary distribution and its marginal is CN(0,1).
%
%   C is the covariance of a band-limited (U-shaped Jakes) spectrum, so it is
%   positive semidefinite but numerically singular; its square root comes from
%   an eigendecomposition with the round-off negative eigenvalues set to zero
%   (they change the unit power by < 1e-12). The factor is cached per
%   (num_symbols, fd, T), so it is computed once per session.
%
%   At 15 m/s and 28 GHz (fd = 1.40 kHz) and T = 6.4 us the correlation falls
%   to 0.5 after 27 symbols, crosses zero at 43 and is -0.12 at 47 (Clarke's
%   coherence time 0.423/fd = 302 us); a 256-symbol frame spans about five
%   coherence times.

    persistent key L
    if nargin < 4
        num_taps = 1;
    end
    k = [num_symbols, fd, T];
    if ~isequal(key, k)
        r = besselj(0, 2 * pi * fd * T * (0:num_symbols-1));
        C = toeplitz(r);
        [V, D] = eig((C + C') / 2);
        L = V * diag(sqrt(max(diag(D), 0)));
        key = k;
    end
    w = (randn(num_symbols, num_taps) + 1i * randn(num_symbols, num_taps)) / sqrt(2);
    g = L * w;
end
