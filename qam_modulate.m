function sym = qam_modulate(bits, M)
% QAM_MODULATE Gray-coded square M-QAM with unit average power (column vector).
%
%   sym = qam_modulate(bits, M)
%     bits - column of 0/1, length a multiple of log2(M)
%     M    - 4, 16, 64, ... (a square constellation)
%
%   Replaces qammod(bits, M, 'InputType', 'bit', 'UnitAveragePower', true) so
%   the simulation needs no Communications Toolbox. Each symbol's bits are
%   split in half: the first half selects the in-phase level, the second the
%   quadrature level, each through a Gray code, so neighbouring levels differ
%   in one bit. The bit-to-point labelling differs from qammod's, which does
%   not change any error rate: modulation and demodulation (qam_demodulate)
%   use the same map throughout.

    k = log2(M);
    m = sqrt(M);
    if k ~= round(k) || m ~= round(m)
        error('qam_modulate:NotSquare', 'M must be a power of 4 (square QAM); got %d.', M);
    end
    kh = k / 2;
    b = reshape(bits(:), k, []).';          % one row per symbol
    weights = 2.^(kh-1:-1:0).';
    level_i = gray_to_binary(b(:, 1:kh) * weights, kh);
    level_q = gray_to_binary(b(:, kh+1:end) * weights, kh);
    sym = ((2*level_i - (m-1)) - 1i * (2*level_q - (m-1))) / sqrt(2 * (M - 1) / 3);
end

function n = gray_to_binary(g, nbits)
% GRAY_TO_BINARY Integer Gray code -> binary index, element-wise.
    n = g;
    shift = floor(g / 2);
    for s = 1:nbits-1
        n = bitxor(n, shift);
        shift = floor(shift / 2);
    end
end
