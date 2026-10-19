function g = pa_grid(cfg, grid)
% PA_GRID A transmit grid [N_fft x num_symbols] after the power amplifier.
%   Each symbol goes to the time domain, through pa_model sample by sample,
%   and back. The CP samples copy the symbol's tail and are distorted
%   identically, so the distorted symbol stays cyclic and the channel can
%   still be applied per subcarrier. Identity for an ideal PA.
    if isinf(cfg.pa_ibo_dB)
        g = grid;
        return;
    end
    N = cfg.N_fft;
    t = sqrt(N) * ifft(ifftshift(grid, 1), N, 1);
    g = fftshift(fft(pa_model(cfg, t), N, 1), 1) / sqrt(N);
end
