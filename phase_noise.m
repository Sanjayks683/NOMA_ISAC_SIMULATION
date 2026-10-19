function phi = phase_noise(cfg, n, L_dBc)
% PHASE_NOISE Wiener (free-running oscillator) phase process, n samples.
%
%   phi = phase_noise(cfg, n, L_dBc) with L_dBc the single-sideband phase
%   noise in dBc/Hz at 1 MHz offset. The phase takes independent Gaussian
%   steps of variance 2*pi*beta/fs per sample (beta = 3 dB linewidth). -Inf
%   (or empty) returns zeros: an ideal oscillator. The starting phase is
%   uniform; a receiver's per-symbol channel estimate absorbs it, as it does
%   the common phase error of each symbol.
%
%   KNOWN ISSUE (found 16 Oct 2026, after the final suite). A Wiener process
%   has L(f) = beta/(2*pi*f^2) away from the carrier, so the intended linewidth
%   is beta = 2*pi*(1e6)^2*10^(L/10). The line below uses pi instead of 2*pi:
%   it sets half that linewidth, and a configured level L acts as L - 3 dB.
%   It is left as run so that the published results reproduce; they are
%   reported at the effective levels (README, Known issues). Use 2*pi for new
%   studies.
    if isempty(L_dBc) || (isinf(L_dBc) && L_dBc < 0)
        phi = zeros(n, 1);
        return;
    end
    beta = pi * 1e12 * 10^(L_dBc / 10);
    phi = 2 * pi * rand + cumsum(sqrt(2 * pi * beta / cfg.fs) * randn(n, 1));
end
