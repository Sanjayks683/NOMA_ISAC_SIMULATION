function tr = conv_trellis(K, gens_octal)
% CONV_TRELLIS Trellis tables of a rate-1/n feedforward convolutional code.
%
%   tr = conv_trellis(K, gens_octal), e.g. conv_trellis(7, [133 171]) for
%   the IEEE 802.11a code.
%
%   State = the K-1 most recent input bits, newest in the most significant
%   position. With register reg = u*2^(K-1) + state (u = current input), output
%   j is the parity of bitand(reg, g_j), where the generator's MSB taps the
%   current input.
%
%   Fields:
%     num_states, K, n (outputs per input bit)
%     next     [num_states x 2]      next state for input 0 / 1
%     out      [num_states x 2 x n]  output bits for (state, input)
%     pred     [num_states x 2]      the two predecessor states of each state
%     pred_out [num_states x 2 x n]  output bits on those two branches
%   All states are 0-based values stored in 1-based arrays.

    num_states = 2^(K - 1);
    g = arrayfun(@(x) base2dec(num2str(x), 8), gens_octal);
    n = numel(g);

    tr.num_states = num_states;
    tr.K = K;
    tr.n = n;
    tr.next = zeros(num_states, 2);
    tr.out = zeros(num_states, 2, n);
    for s = 0:num_states-1
        for u = 0:1
            reg = u * 2^(K - 1) + s;
            tr.next(s+1, u+1) = floor(reg / 2);
            for j = 1:n
                tr.out(s+1, u+1, j) = mod(sum(bitget(bitand(reg, g(j)), 1:K)), 2);
            end
        end
    end

    % Every state n_s is reached from states 2*mod(n_s, 2^(K-2)) + {0, 1}, with
    % input u = the most significant bit of n_s.
    tr.pred = zeros(num_states, 2);
    tr.pred_out = zeros(num_states, 2, n);
    for ns = 0:num_states-1
        u = floor(ns / 2^(K - 2));
        for b = 0:1
            s = 2 * mod(ns, 2^(K - 2)) + b;
            tr.pred(ns+1, b+1) = s;
            tr.pred_out(ns+1, b+1, :) = tr.out(s+1, u+1, :);
        end
    end
end
