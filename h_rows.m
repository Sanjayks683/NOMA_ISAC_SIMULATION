function h = h_rows(h, idx)
% H_ROWS Channel gains on subcarrier rows idx: a per-symbol row vector
%   [1 x num_symbols] (flat fading) is returned as is, a full grid
%   [N_fft x num_symbols] (multipath) is indexed.
    if size(h, 1) > 1
        h = h(idx, :);
    end
end
