function coded = ldpc_encode(info, code)
% LDPC_ENCODE Systematic encoding of info [code.k x C] into [code.n x C]
%   codewords (see ldpc_code): information on the free positions, parity on
%   the pivots.
    C = size(info, 2);
    u = zeros(numel(code.info_pos) + numel(code.fixed_zero), C);
    u(1:code.k, :) = info;
    coded = zeros(code.n, C);
    coded([code.info_pos; code.fixed_zero], :) = u;
    coded(code.pivots, :) = mod(code.Pmat * u, 2);
end
