function code = ldpc_code(n, k, seed)
% LDPC_CODE Rate-k/n LDPC code: parity-check matrix, systematic encoder and
%   the decoder's edge tables.
%
%   code = ldpc_code(n, k, seed), e.g. ldpc_code(684, 336, 7), the code that
%   link_study.m compares with the K = 7 convolutional code at the same
%   length and payload.
%
%   Construction: every column (variable node) gets weight 3; its three
%   check nodes are picked greedily among the least-used rows, excluding any
%   row that already shares a variable with one of the column's other rows,
%   so the Tanner graph has no 4-cycles (girth >= 6). Rows end up with
%   weight 5-7. The seed fixes the code; it uses its own random stream.
%
%   Encoder: Gaussian elimination over GF(2) brings H to reduced row-echelon
%   form with pivot columns P; the other columns are free. Parity bits on P
%   follow from the free bits: c(P) = Hr(:, free) * c(free) mod 2. The first
%   k free positions carry information. If H is rank-deficient there are more
%   than k free positions; the extras are fixed to 0 and the decoder treats
%   them as known.
%
%   Fields: n, k, H (sparse), pivots, info_pos, fixed_zero, Pmat, and for
%   ldpc_decode: m, edge_var, chk_edges (padded with E+1), Svar, scale,
%   max_iter.
    m = n - k;
    st = RandStream('mt19937ar', 'Seed', seed);
    wc = 3;
    H = false(m, n);
    deg = zeros(m, 1);
    for j = 1:n
        chosen = zeros(1, 0);
        for w = 1:wc
            cand = setdiff(1:m, chosen);
            if ~isempty(chosen)
                conflict = any(H(:, any(H(chosen, :), 1)), 2);
                ok = cand(~conflict(cand));
                if ~isempty(ok)
                    cand = ok;
                end
            end
            cand = cand(deg(cand) == min(deg(cand)));
            r = cand(randi(st, numel(cand)));
            chosen(end+1) = r; %#ok<AGROW>
            deg(r) = deg(r) + 1;
        end
        H(chosen, j) = true;
    end

    % GF(2) reduced row-echelon form
    A = H;
    rank_H = 0;
    pivots = zeros(1, m);
    for col = 1:n
        r = find(A(rank_H+1:end, col), 1) + rank_H;
        if isempty(r)
            continue;
        end
        A([rank_H+1, r], :) = A([r, rank_H+1], :);
        rank_H = rank_H + 1;
        others = A(:, col);
        others(rank_H) = false;
        A(others, :) = xor(A(others, :), A(rank_H, :));
        pivots(rank_H) = col;
        if rank_H == m
            break;
        end
    end
    pivots = pivots(1:rank_H);
    free = setdiff(1:n, pivots);

    code.n = n;
    code.k = k;
    code.m = m;
    code.H = sparse(double(H));
    code.pivots = pivots(:);
    code.info_pos = free(1:k).';
    code.fixed_zero = free(k+1:end).';
    code.Pmat = double(A(1:rank_H, free));

    % Decoder tables: edges ordered by check node
    [edge_var, edge_chk] = find(H.');
    E = numel(edge_var);
    dc = accumarray(edge_chk, 1, [m, 1]);
    dmax = max(dc);
    chk_edges = (E + 1) * ones(m, dmax);
    first = [0; cumsum(dc(1:end-1))];
    for c = 1:m
        chk_edges(c, 1:dc(c)) = first(c) + (1:dc(c));
    end
    code.edge_var = edge_var;
    code.chk_edges = chk_edges;
    code.Svar = sparse(edge_var, (1:E).', 1, n, E);
    code.scale = 0.8;       % normalised min-sum factor
    code.max_iter = 30;
end
