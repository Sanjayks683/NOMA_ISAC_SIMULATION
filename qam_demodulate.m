function bits = qam_demodulate(sym, M)
% QAM_DEMODULATE Hard-decision demodulator for qam_modulate (column of bits).
%
%   bits = qam_demodulate(sym, M) returns log2(M) bits per symbol, in the
%   same order qam_modulate consumed them. Replaces
%   qamdemod(sym, M, 'OutputType', 'bit', 'UnitAveragePower', true): each
%   dimension is sliced to the nearest level independently, which is the
%   minimum-distance decision for square QAM.

    k = log2(M);
    m = sqrt(M);
    kh = k / 2;
    s = sym(:) * sqrt(2 * (M - 1) / 3);
    idx_i = min(max(round((real(s) + (m-1)) / 2), 0), m-1);
    idx_q = min(max(round((-imag(s) + (m-1)) / 2), 0), m-1);
    gray_i = bitxor(idx_i, floor(idx_i / 2));
    gray_q = bitxor(idx_q, floor(idx_q / 2));
    shifts = kh-1:-1:0;
    b = [mod(floor(gray_i ./ 2.^shifts), 2), mod(floor(gray_q ./ 2.^shifts), 2)];
    bits = reshape(b.', [], 1);
end
