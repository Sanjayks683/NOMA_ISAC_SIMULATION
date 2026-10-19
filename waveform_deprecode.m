function S = waveform_deprecode(cfg, X)
% WAVEFORM_DEPRECODE Inverse of waveform_precode.
    [rows, M] = size(X);
    switch cfg.waveform
        case 'ofdm'
            S = X;
        case 'otfs'
            S = ifft(fft(X, [], 2), [], 1) * sqrt(rows / M);
        case 'afdm'
            S = afdm_matrix(rows) * X;
        otherwise
            error('waveform_deprecode:Unknown', 'Unknown waveform ''%s''.', cfg.waveform);
    end
end
