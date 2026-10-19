function A = afdm_matrix(N)
% AFDM_MATRIX Unitary discrete affine Fourier transform A = L(c2)*F*L(c1),
%   L(c) = diag(exp(-j*2*pi*c*n^2)), F the unitary N-point DFT.
%   c1 = 1/(2N) is the AFDM choice for a Doppler spread below one subcarrier
%   spacing (here 1.4 kHz against 195 kHz); c2 = 1/(pi*N^2) is an arbitrary
%   irrational value. Cached per N.
    persistent cache_N cache_A
    if ~isempty(cache_N) && cache_N == N
        A = cache_A;
        return;
    end
    n = (0:N-1).';
    c1 = 1 / (2 * N);
    c2 = 1 / (pi * N^2);
    F = fft(eye(N)) / sqrt(N);
    A = exp(-1i * 2 * pi * c2 * n.^2) .* F .* exp(-1i * 2 * pi * c1 * (n.^2).');
    cache_N = N;
    cache_A = A;
end
