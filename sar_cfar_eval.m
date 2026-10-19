function r = sar_cfar_eval(It, X, Xcal, mucal, geo, Pfa, alpha)
% SAR_CFAR_EVAL CA-CFAR detection, localisation and false alarms on focused tiles.
%
%   r = sar_cfar_eval(It, X, Xcal, mucal, geo, Pfa, alpha)
%     It    - [ng x nc x K] target images (complex), one per interval; [] for none
%     X     - [ng x nc x K] clutter + noise in the same images
%     Xcal  - [ng x nc x Kc] target-free images: calibrate the threshold and
%             count false alarms on these
%     mucal - [ng x nc] expected power of Xcal per pixel (or a scalar)
%     geo   - struct: g, c (pixel axes, m, target at 0), px (pixel size),
%             guard, train ([ground-range, cross-range] pixels), gate
%             ([ground-range, cross-range] half-widths of the detection gate, m)
%     Pfa   - design false-alarm probability per pixel
%     alpha - optional fixed threshold factor (skips the calibration)
%   r.alpha      - threshold factor used
%   r.hit        - [1 x K] strongest pixel in the gate around the truth crosses
%   r.err, r.pos - [1 x K] ground-position error (m), [2 x K] offsets (dg, dc)
%   r.fa_count   - crossings in Xcal after non-maximum suppression (one per mainlobe)
%   r.tested_m2  - area tested per image (m^2)
%
%   Calibration solves mean over tested pixels of exp(-alpha*Z) = Pfa, with
%   Z = CA estimate / expected power: the conditional P_fa of an exponential
%   (speckle) cell given its noise estimate, averaged, as cfar_calibrate.
    [ng, nc, ~] = size(X);
    Rt = geo.guard + geo.train;
    rows = (1 + Rt(1)):(ng - Rt(1));
    cols = (1 + Rt(2)):(nc - Rt(2));
    r.tested_m2 = numel(rows) * numel(cols) * prod(geo.px);
    if nargin < 7 || isempty(alpha)
        edges = exp(log(1e-3):5e-4:log(1e3));
        Zc = sqrt(edges(1:end-1) .* edges(2:end));
        counts = zeros(1, numel(edges) - 1);
        mu = mucal .* ones(ng, nc);
        for k = 1:size(Xcal, 3)
            est = ca_image(abs(Xcal(:, :, k)).^2, geo.guard, geo.train);
            Z = est(rows, cols) ./ mu(rows, cols);
            counts = counts + histcounts(Z(:), edges);
        end
        wts = counts / sum(counts);
        f = @(la) log(sum(wts .* exp(-exp(la) * Zc))) - log(Pfa);
        alpha = exp(fzero(f, [log(1), log(1e3)]));
    end
    r.alpha = alpha;
    r.fa_count = 0;
    for k = 1:size(Xcal, 3)
        Pf = abs(Xcal(:, :, k)).^2;
        est = ca_image(Pf, geo.guard, geo.train);
        r.fa_count = r.fa_count + count_peaks(Pf(rows, cols), alpha * est(rows, cols), geo.guard);
    end
    K = size(X, 3);
    r.hit = false(1, K);
    r.err = nan(1, K);
    r.pos = nan(2, K);
    if isempty(It)
        return;
    end
    gbox = abs(geo.g(rows)) <= geo.gate(1);
    cbox = abs(geo.c(cols)) <= geo.gate(2);
    for k = 1:K
        Pw = abs(It(:, :, k) + X(:, :, k)).^2;
        est = ca_image(Pw, geo.guard, geo.train);
        Ps = Pw(rows, cols);
        Es = est(rows, cols);
        sub = Ps(gbox, cbox);
        Eb = Es(gbox, cbox);
        [pmax, ix] = max(sub(:));
        [a1, b1] = ind2sub(size(sub), ix);
        rr = rows(find(gbox, 1) + a1 - 1);
        cc = cols(find(cbox, 1) + b1 - 1);
        r.hit(k) = pmax > alpha * Eb(ix);
        if r.hit(k)
            dg = geo.g(rr) + geo.px(1) * parab(Pw, rr, cc, 1);
            dc = geo.c(cc) + geo.px(2) * parab(Pw, rr, cc, 2);
            r.pos(:, k) = [dg; dc];
            r.err(k) = hypot(dg, dc);
        end
    end
end

function est = ca_image(P, guard, train)
% Cell-averaging noise estimate over the training ring (summed-area table);
% NaN where the window does not fit.
    [n1, n2] = size(P);
    S = zeros(n1 + 1, n2 + 1);
    S(2:end, 2:end) = cumsum(cumsum(P, 1), 2);
    Rt = guard + train;
    est = nan(n1, n2);
    r = (1 + Rt(1)):(n1 - Rt(1));
    d = (1 + Rt(2)):(n2 - Rt(2));
    box = @(a, b) S(r' + a + 1, d + b + 1) - S(r' - a, d + b + 1) - S(r' + a + 1, d - b) + S(r' - a, d - b);
    n_train = prod(2 * Rt + 1) - prod(2 * guard + 1);
    est(r, d) = (box(Rt(1), Rt(2)) - box(guard(1), guard(2))) / n_train;
end

function n = count_peaks(P, thr, guard)
% Number of threshold crossings after non-maximum suppression in a
% (2*guard+1) box: one per mainlobe.
    [r, c] = find(P > thr);
    if isempty(r)
        n = 0;
        return;
    end
    v = P(sub2ind(size(P), r, c));
    [~, o] = sort(v, 'descend');
    r = r(o); c = c(o);
    taken = false(size(r));
    n = 0;
    for i = 1:numel(r)
        if taken(i), continue; end
        n = n + 1;
        taken(abs(r - r(i)) <= guard(1) & abs(c - c(i)) <= guard(2)) = true;
    end
end

function d = parab(P, r, c, dim)
% Sub-pixel peak offset along dim from the log power at the peak and its neighbours.
    L = 10*log10(P + realmin);
    if dim == 1
        if r <= 1 || r >= size(P, 1), d = 0; return; end
        y = L(r-1:r+1, c);
    else
        if c <= 1 || c >= size(P, 2), d = 0; return; end
        y = L(r, c-1:c+1);
    end
    den = y(1) - 2*y(2) + y(3);
    d = 0;
    if den < 0
        d = 0.5 * (y(1) - y(3)) / den;
        if abs(d) > 0.5, d = 0; end
    end
end
