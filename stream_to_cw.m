function cw = stream_to_cw(v, cfg)
% STREAM_TO_CW Received per-bit values (e.g. LLRs) in transmitted order ->
%   [code_coded_bits x num_symbols], one codeword per column. Inverse of
%   cw_to_stream.
    v = v(:);
    if strcmp(cfg.interleave, 'frame')
        tmp = zeros(size(v));
        tmp(cfg.frame_interleaver) = v;
        v = tmp;
    end
    cw = reshape(v, cfg.code_coded_bits, []);
end
