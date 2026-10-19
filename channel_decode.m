function info = channel_decode(llr, cfg)
% CHANNEL_DECODE De-interleave and soft-decision Viterbi decode.
%
%   info = channel_decode(llr, cfg)
%     llr  - [cfg.code_coded_bits x C] log-likelihood ratios ln(P(0)/P(1)) in
%            transmitted (interleaved) order, one codeword per column
%     info - [cfg.code_info_bits x C] decoded information bits (tail removed)
%
%   Maximum-likelihood sequence decoding with the correlation metric
%   sum_j (1 - 2 c_j) * llr_j, all codewords decoded in parallel (states x
%   codewords matrices). Traceback starts from state 0, which the zero tail
%   of channel_encode guarantees. cfg.code_type = 'ldpc' decodes the LDPC
%   code instead (ldpc_decode).

    deint = zeros(size(llr));
    deint(cfg.interleaver, :) = llr;
    if strcmp(cfg.code_type, 'ldpc')
        info = ldpc_decode(deint, cfg.ldpc);
        return;
    end
    tr = cfg.trellis;
    ns = tr.num_states;
    [num_coded, C] = size(deint);
    L = num_coded / tr.n;

    p1 = tr.pred(:, 1) + 1;          % predecessor rows (states are stored 0-based)
    p2 = tr.pred(:, 2) + 1;
    sign1 = 1 - 2 * reshape(tr.pred_out(:, 1, :), ns, tr.n);   % +1 for a 0 bit, -1 for a 1 bit
    sign2 = 1 - 2 * reshape(tr.pred_out(:, 2, :), ns, tr.n);

    metric = -inf(ns, C);
    metric(1, :) = 0;                % encoder starts in state 0
    choice = false(ns, C, L);
    for t = 1:L
        branch_llr = deint(tr.n * (t - 1) + (1:tr.n), :);   % [n x C]
        m1 = metric(p1, :) + sign1 * branch_llr;
        m2 = metric(p2, :) + sign2 * branch_llr;
        pick2 = m2 > m1;
        metric = max(m1, m2);
        choice(:, :, t) = pick2;
    end

    bits = zeros(L, C);
    state = zeros(1, C);
    cols = 0:C-1;
    for t = L:-1:1
        pick2 = choice(state + 1 + ns * cols + ns * C * (t - 1));
        bits(t, :) = floor(state / 2^(tr.K - 2));   % input bit that led into this state
        state = tr.pred(state + 1 + ns * pick2);
    end
    info = bits(1:L - (tr.K - 1), :);
end
