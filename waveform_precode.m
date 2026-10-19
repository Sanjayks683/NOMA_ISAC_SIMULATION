function X = waveform_precode(cfg, S)
% WAVEFORM_PRECODE Map data symbols S [rows x num_symbols] onto the
%   resource elements of those rows, per cfg.waveform:
%     'ofdm' - X = S, one symbol per resource element
%     'otfs' - S is a delay-Doppler grid; X is its inverse symplectic FFT
%              (DFT along the subcarriers, inverse DFT along the symbols), so
%              every symbol is spread over the whole frame
%     'afdm' - each column is spread over its symbol's subcarriers by the
%              inverse discrete affine Fourier transform A' (afdm_matrix)
%   All three are unitary, so the average power per element is unchanged.
%   Inverse: waveform_deprecode.
    [rows, M] = size(S);
    switch cfg.waveform
        case 'ofdm'
            X = S;
        case 'otfs'
            X = fft(ifft(S, [], 2), [], 1) * sqrt(M / rows);
        case 'afdm'
            X = afdm_matrix(rows)' * S;
        otherwise
            error('waveform_precode:Unknown', 'Unknown waveform ''%s''.', cfg.waveform);
    end
end
