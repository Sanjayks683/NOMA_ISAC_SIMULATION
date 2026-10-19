function coded = channel_encode(info, cfg)
% CHANNEL_ENCODE Convolutional encoding with zero tail, then bit interleaving.
%
%   coded = channel_encode(info, cfg)
%     info  - [cfg.code_info_bits x C] information bits, one codeword per column
%     coded - [cfg.code_coded_bits x C] interleaved coded bits
%
%   Each column is one codeword: K-1 zero tail bits return the encoder to
%   state 0, so the decoder can trace back from a known state. The fixed
%   random interleaver cfg.interleaver spreads each codeword's bits over the
%   reliable and unreliable bit positions of the constellation (BICM). All
%   columns are encoded at once. With cfg.code_type = 'ldpc' the LDPC code
%   (ldpc_encode) replaces the convolutional one; the interleaver is kept.

    if strcmp(cfg.code_type, 'ldpc')
        coded = ldpc_encode(info, cfg.ldpc);
        coded = coded(cfg.interleaver, :);
        return;
    end
    tr = cfg.trellis;
    u = [info; zeros(tr.K - 1, size(info, 2))];
    [L, C] = size(u);
    ns = tr.num_states;
    coded = zeros(tr.n * L, C);
    s = zeros(1, C);                  % 0-based encoder state per codeword
    for t = 1:L
        idx = s + 1 + ns * u(t, :);   % linear index into next / out(:, :, 1)
        for j = 1:tr.n
            coded(tr.n * (t - 1) + j, :) = tr.out(idx + 2 * ns * (j - 1));
        end
        s = tr.next(idx);
    end
    coded = coded(cfg.interleaver, :);
end
