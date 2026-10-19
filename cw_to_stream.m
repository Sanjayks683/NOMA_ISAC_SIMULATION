function v = cw_to_stream(cw, cfg)
% CW_TO_STREAM Coded bits [code_coded_bits x num_symbols] -> the transmitted
%   bit stream (column), one codeword per OFDM symbol, or with
%   cfg.interleave = 'frame' every codeword's bits scattered over the whole
%   frame by cfg.frame_interleaver. Inverse: stream_to_cw.
    v = cw(:);
    if strcmp(cfg.interleave, 'frame')
        v = v(cfg.frame_interleaver);
    end
end
