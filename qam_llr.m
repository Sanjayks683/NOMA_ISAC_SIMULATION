function llr = qam_llr(y, M, noise_var)
% QAM_LLR Max-log bit LLRs ln(P(b=0)/P(b=1)) for qam_modulate's constellation.
%
%   llr = qam_llr(y, M, noise_var)
%     y         - received symbols on the unit-power constellation, any shape
%     M         - constellation size (4, 16, 64, ...)
%     noise_var - complex noise variance per symbol: scalar, or anything that
%                 broadcasts to size(y) (e.g. one value per OFDM symbol)
%     llr       - column, log2(M) values per symbol in the order qam_modulate
%                 consumes bits (in-phase bits first, then quadrature)
%
%   Each dimension is Gray-coded independently, so the LLRs are computed per
%   dimension: (min over levels labelled 1 - min over levels labelled 0) of the
%   squared distance, divided by noise_var (each real dimension carries
%   noise_var / 2).

    k = log2(M);
    m = sqrt(M);
    kh = k / 2;
    levels = (2 * (0:m-1) - (m - 1)) / sqrt(2 * (M - 1) / 3);
    idx = 0:m-1;
    labels = mod(floor(bitxor(idx, floor(idx / 2)).' ./ 2.^(kh-1:-1:0)), 2);   % [m x kh]

    nv = noise_var .* ones(size(y));
    nv = nv(:);
    llr_i = dim_llr(real(y(:)), levels, labels, nv);
    llr_q = dim_llr(-imag(y(:)), levels, labels, nv);   % Q axis is inverted in qam_modulate
    llr = reshape([llr_i, llr_q].', [], 1);
end

function L = dim_llr(x, levels, labels, nv)
    d = (x - levels).^2;                    % [N x m]
    L = zeros(numel(x), size(labels, 2));
    for b = 1:size(labels, 2)
        d0 = min(d(:, labels(:, b) == 0), [], 2);
        d1 = min(d(:, labels(:, b) == 1), [], 2);
        L(:, b) = (d1 - d0) ./ nv;
    end
end
