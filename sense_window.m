function w = sense_window(cfg, N)
% SENSE_WINDOW Taper applied in both range and Doppler processing (column vector).
%
%   w = sense_window(cfg, N) returns the N-point window selected by
%   cfg.window_type:
%     'chebwin'   - Dolph-Chebyshev, equiripple sidelobes at -cfg.window_sll_dB
%     'taylorwin' - Taylor, cfg.taylor_nbar near-in sidelobes at -cfg.window_sll_dB
%     'hann'      - Hann (-31.5 dB peak sidelobe)
%     'rect'      - no taper
%
%   A heavier taper lowers sidelobes (more dynamic range between a strong and
%   a weak target on the same row or column) but widens the mainlobe and
%   loses integration gain, which moves the RMSE further from the
%   Cramer-Rao bound. parameters_config derives the CFAR guard band and the
%   artefact-rejection threshold from whichever window is chosen.
%
%   The windows are computed here from their standard definitions (the same
%   algorithms as chebwin, taylorwin and hann), so no Signal Processing
%   Toolbox is needed. Only the shape matters downstream; scaling does not.

    switch lower(cfg.window_type)
        case 'chebwin'
            w = chebyshev_window(N, cfg.window_sll_dB);
        case 'taylorwin'
            w = taylor_window(N, cfg.taylor_nbar, cfg.window_sll_dB);
        case 'hann'
            w = 0.5 * (1 - cos(2 * pi * (0:N-1).' / (N - 1)));
        case 'rect'
            w = ones(N, 1);
        otherwise
            error('sense_window:UnknownType', 'Unknown window type ''%s''.', cfg.window_type);
    end
    w = w(:);
end

function w = chebyshev_window(N, sll_dB)
% CHEBYSHEV_WINDOW Dolph-Chebyshev window: the inverse DFT of the Chebyshev
%   polynomial T_{N-1}(x0*cos(pi*k/N)) sampled on the unit circle, with
%   x0 = cosh(acosh(10^(sll/20))/(N-1)). Peak-normalised.
    if N == 1
        w = 1;
        return;
    end
    order = N - 1;
    x0 = cosh(acosh(10^(sll_dB / 20)) / order);
    k = (0:N-1).';
    x = x0 * cos(pi * k / N);
    p = zeros(N, 1);
    inside = abs(x) <= 1;
    p(inside) = cos(order * acos(x(inside)));
    p(~inside) = cosh(order * acosh(abs(x(~inside)))) .* sign(x(~inside)).^order;
    if mod(N, 2) == 1
        W = real(fft(p));
        half = (N + 1) / 2;
        w = [W(half:-1:2); W(1:half)];
    else
        W = real(fft(p .* exp(1i * pi * k / N)));
        half = N / 2 + 1;
        w = [W(half:-1:2); W(2:half)];
    end
    w = w / max(w);
end

function w = taylor_window(N, nbar, sll_dB)
% TAYLOR_WINDOW Taylor window with nbar near-in sidelobes at -sll_dB.
    A = acosh(10^(sll_dB / 20)) / pi;
    sigma2 = nbar^2 / (A^2 + (nbar - 0.5)^2);
    m = (1:nbar-1).';
    Fm = zeros(nbar - 1, 1);
    for i = 1:nbar-1
        num = prod(1 - m(i)^2 / sigma2 ./ (A^2 + (m - 0.5).^2));
        others = m(m ~= m(i));
        den = prod(1 - m(i)^2 ./ others.^2);
        Fm(i) = (-1)^(m(i) + 1) * num / (2 * den);
    end
    xi = ((0:N-1).' - (N - 1) / 2) / N;
    w = 1 + 2 * cos(2 * pi * xi * m.') * Fm;
    w = w / max(w);
end
