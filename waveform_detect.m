function [y, nv] = waveform_detect(cfg, y_zf, nv_zf, C)
% WAVEFORM_DETECT Per-symbol estimates of the data symbols and their noise.
%
%   [y, nv] = waveform_detect(cfg, y_zf, nv_zf, C)
%     y_zf  - zero-forcing equalised resource elements [rows x num_symbols]
%     nv_zf - their noise variance, noise/|h|^2 (anything broadcasting)
%     C     - the stream's constellation (column of points, unit average
%             power); needed only by the iterative detector
%     y, nv - unbiased estimates of the transmitted symbols S of
%             waveform_precode, and the variance of their error
%
%   OFDM: y = y_zf, nv = nv_zf. For the spread waveforms zero-forcing
%   would carry a deep fade's noise into every symbol, so each element is
%   first LMMSE-weighted, b = 1/(1 + nv_zf) (unit-power symbols), then
%   de-spread. Every symbol then sees the average weight bbar over its
%   spreading set, and after dividing by bbar an error of variance
%   1/bbar - 1: the classic "SNR averaging" of linearly equalised
%   spread-spectrum and single-carrier systems. The set is the whole frame
%   for OTFS and one OFDM symbol for AFDM.
%
%   cfg.detector = 'vamp' replaces the one-shot LMMSE by cfg.detector_iters
%   iterations of vector approximate message passing (the "cross-domain"
%   iterative detector of the OTFS literature). Each iteration runs:
%     1. the element-wise LMMSE above, in the time-frequency domain, with
%        the symbols' prior taken from the last soft decisions instead of
%        zero mean and unit power;
%     2. a symbol-by-symbol posterior-mean estimate over the constellation C
%        in the delay-Doppler (AFDM: chirp) domain.
%   The two exchange extrinsic estimates and precisions, one per spreading
%   set. The soft decisions tell the LMMSE step which symbols are already
%   reliable, so it can stop averaging deep fades across the set. That
%   averaging is the diversity loss of the linear detector.
%   The output is the last extrinsic LMMSE estimate and its error variance,
%   which the decoder takes as in the linear case. With one iteration VAMP is exactly the
%   LMMSE detector above.
    switch cfg.waveform
        case 'ofdm'
            y = y_zf;
            nv = nv_zf;
            return;
        case 'otfs'
            set_of = @(v) mean(v(:));              % one spreading set: the frame
        case 'afdm'
            set_of = @(v) mean(v, 1);              % one set per OFDM symbol
        otherwise
            error('waveform_detect:Unknown', 'Unknown waveform ''%s''.', cfg.waveform);
    end
    nvz = nv_zf .* ones(size(y_zf));
    iters = 1;
    if isfield(cfg, 'detector') && strcmp(cfg.detector, 'vamp') && nargin >= 4
        iters = cfg.detector_iters;
    end
    r2 = zeros(size(y_zf));
    g2 = ones(1, size(set_of(nvz), 2));            % prior precision: unit-power symbols
    lim = @(a) min(max(a, 1e-6), 1 - 1e-6);
    for it = 1:iters
        % 1. LMMSE in the time-frequency domain, prior N(U r2, 1/g2)
        g2e = g2 .* ones(size(y_zf));
        vx = 1 ./ (1 ./ nvz + g2e);
        xh = vx .* (y_zf ./ nvz + g2e .* waveform_precode(cfg, r2));
        s2 = waveform_deprecode(cfg, xh);
        a2 = lim(set_of(vx .* g2e));               % divergence of the linear step
        r1 = (s2 - a2 .* r2) ./ (1 - a2);          % extrinsic estimate
        g1 = g2 .* (1 - a2) ./ a2;
        if it == iters
            break;
        end
        % 2. symbol-by-symbol posterior over the constellation
        [sm, sv] = qam_posterior(r1, 1 ./ (g1 .* ones(size(r1))), C);
        a1 = lim(set_of(sv) .* g1);
        r2 = (sm - a1 .* r1) ./ (1 - a1);
        g2 = g1 .* (1 - a1) ./ a1;
    end
    y = r1;
    nv = 1 ./ g1;
end

function [m, v] = qam_posterior(r, v_in, C)
% Posterior mean and variance of equiprobable points C given r = s + CN(0, v_in).
    C = C(:).';
    d = -abs(r(:) - C).^2 ./ v_in(:);
    w = exp(d - max(d, [], 2));
    w = w ./ sum(w, 2);
    m = reshape(w * C.', size(r));
    v = reshape(w * abs(C.').^2, size(r)) - abs(m).^2;
end
