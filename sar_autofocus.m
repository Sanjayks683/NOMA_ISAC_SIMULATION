function [phi, I, info] = sar_autofocus(B, n_sweeps, order)
% SAR_AUTOFOCUS Sharpness-maximising autofocus of a backprojected image.
%
%   [phi, I, info] = sar_autofocus(B, n_sweeps, order)
%     B   - [Npix x Q] sub-aperture images: backprojections of Q consecutive
%           blocks of pulses onto the same pixels, which sum to the image
%     phi - [Q x 1] phase correction per sub-aperture
%     I   - the corrected image, B * exp(j*phi)
%     info.S - sharpness after each sweep, info.sweeps - sweeps used
%     order - if given, after every sweep the (unwrapped) phases are projected
%           onto Legendre polynomials up to this order: a smooth correction
%           with order+1 degrees of freedom instead of Q. Free phases let
%           the optimiser sharpen pure speckle into false peaks; UAV sway is
%           smooth over 0.2 s, so a low-order curve fits it and not the noise.
%
%   A residual path error delta(t) after navigation multiplies the echoes by
%   exp(-j*4*pi*delta/lambda), smearing the image in cross range. Within one
%   sub-aperture (~3 ms) the error barely changes, so it is one unknown phase
%   per sub-aperture, and the focused image is sum_q exp(j*phi_q) B_q.
%   phi maximises the sharpness S = sum |I|^4 (Ash, "An autofocus method for
%   backprojection imagery in SAR", IEEE GRSL 2012) by coordinate descent:
%   with every other phase fixed, S as a function of phi_q is
%       const + 4 Re(e^{j phi_q} X1) + 2 Re(e^{j 2 phi_q} X2),
%   X1 = sum_n A_n C_n, X2 = sum_n C_n^2, A = |a|^2 + |B_q|^2, C = conj(a) B_q,
%   a = the image without sub-aperture q, so each update is a 1D search on a
%   known trigonometric polynomial (1 deg grid).
%   Sharpness cannot see a constant phase (no effect) or a linear phase (a
%   shift of the whole image): those parts of the error remain, the second as
%   a position error of a few tens of centimetres. Sharpness needs a dominant
%   scatterer in the scene; in homogeneous speckle it has nothing to lock on to.
    if nargin < 2 || isempty(n_sweeps)
        n_sweeps = 8;
    end
    if nargin < 3
        order = [];
    end
    Q = size(B, 2);
    if ~isempty(order)
        t = linspace(-1, 1, Q).';
        Lb = zeros(Q, order + 1);
        for m = 0:order
            Lb(:, m + 1) = legendre_p(m, t);
        end
    end
    phi = zeros(Q, 1);
    I = sum(B, 2);
    th = (0:359).' * pi / 180;
    e1 = exp(1i * th);
    e2 = exp(2i * th);
    info.S = zeros(1, n_sweeps);
    info.sweeps = n_sweeps;
    for sweep = 1:n_sweeps
        phi_old = phi;
        for q = 1:Q
            b = B(:, q);
            a = I - b * exp(1i * phi(q));
            A = abs(a).^2 + abs(b).^2;
            C = conj(a) .* b;
            S = 4 * real(e1 * sum(A .* C)) + 2 * real(e2 * sum(C.^2));
            [~, k] = max(S);
            phi(q) = th(k);
            I = a + b * exp(1i * phi(q));
        end
        if ~isempty(order)
            pu = unwrap(phi);
            phi = mod(Lb * (Lb \ pu), 2 * pi);
            I = B * exp(1i * phi);
        end
        info.S(sweep) = sum(abs(I).^4);
        if max(abs(angle(exp(1i * (phi - phi_old))))) < 2 * pi / 360
            info.sweeps = sweep;
            info.S = info.S(1:sweep);
            break;
        end
    end
end

function y = legendre_p(m, t)
% Legendre polynomial P_m(t) by the three-term recurrence.
    y0 = ones(size(t));
    if m == 0, y = y0; return; end
    y1 = t;
    for k = 2:m
        y2 = ((2*k - 1) * t .* y1 - (k - 1) * y0) / k;
        y0 = y1; y1 = y2;
    end
    y = y1;
end
