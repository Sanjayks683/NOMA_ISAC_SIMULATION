function info = ldpc_decode(llr, code)
% LDPC_DECODE Normalised min-sum belief propagation, all codewords at once.
%
%   info = ldpc_decode(llr, code)
%     llr  - [code.n x C] channel LLRs ln(P(0)/P(1)), codeword order
%     info - [code.k x C] decoded information bits
%
%   Flooding schedule: every check node sends each neighbour the product of
%   the other incoming signs times the smallest other incoming magnitude,
%   scaled by code.scale; every variable node sums its channel LLR and all
%   incoming messages. A codeword stops as soon as its hard decisions
%   satisfy every parity check, or after code.max_iter iterations.
    [~, C] = size(llr);
    m = code.m;
    E = numel(code.edge_var);
    dmax = size(code.chk_edges, 2);
    valid = code.chk_edges <= E;
    Lch = llr;
    Lch(code.fixed_zero, :) = 1e3;            % known zeros
    R = zeros(E, C);
    Lq = Lch(code.edge_var, :);
    hard = Lch < 0;
    active = 1:C;
    for it = 1:code.max_iter
        A = numel(active);
        Q = [Lq(:, active); inf(1, A)];         % row E+1 pads short checks
        Qm = reshape(Q(code.chk_edges(:), :), m, dmax, A);
        sgn = sign(Qm);
        sgn(sgn == 0) = 1;
        mag = abs(Qm);
        [min1, pos1] = min(mag, [], 2);
        at_min = (1:dmax) == pos1;              % [m x dmax x A]
        mag(at_min) = inf;
        min2 = min(mag, [], 2);
        Rm = code.scale * prod(sgn, 2) .* sgn .* (min1 .* ~at_min + min2 .* at_min);
        Rm = reshape(Rm, m * dmax, A);
        Ra = zeros(E, A);
        Ra(code.chk_edges(valid), :) = Rm(valid(:), :);
        R(:, active) = Ra;

        Ltot = Lch(:, active) + code.Svar * Ra;
        h = Ltot < 0;
        hard(:, active) = h;
        ok = ~any(mod(code.H * double(h), 2), 1);
        keep = ~ok;
        active = active(keep);
        if isempty(active)
            break;
        end
        Lq(:, active) = Ltot(code.edge_var, keep) - Ra(:, keep);
    end
    info = double(hard(code.info_pos, :));
end
