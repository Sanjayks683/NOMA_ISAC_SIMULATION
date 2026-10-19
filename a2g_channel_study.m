function A = a2g_channel_study(cfg)
% A2G_CHANNEL_STUDY 3GPP air-to-ground channel and datasheet hardware in place
%   of the free-space LoS link budget with generic radio values.
%
%   A = a2g_channel_study(cfg)   saves results/a2g_channel_study.mat
%
%   Channels (3GPP TR 38.901, fc = 28 GHz, UAV as a 50 m transmitter,
%   ground terminals at 1.5 m):
%     free space - the simulation's model: always LoS, free-space loss,
%                  Rician K = 10 / 5 dB (Rescue Team / Survivor), no shadowing
%     RMa        - Rural Macro, the one 38.901 scenario valid for a 50 m
%                  transmitter at 28 GHz (h_BS 10-150 m, fc 0.5-30 GHz):
%                  P_LoS = exp(-(d2D - 10)/1000), LoS / NLoS path loss of
%                  Table 7.4.1-1 (h = 5 m, W = 20 m), shadowing 4 / 8 dB,
%                  LoS K-factor N(7, 4) dB, NLoS Rayleigh
%     UMa        - Urban Macro LoS probability, path loss and shadowing
%                  (4 / 6 dB), LoS K-factor N(9, 3.5) dB. Its LoS probability
%                  is that of a 25 m mast, so for a 50 m UAV it is a
%                  pessimistic bound for an urban debris field.
%   Hardware (EIRP; radar receive gain after beamforming; noise figure):
%     generic  - the simulation: 27 dBm into a 15.2 dBi sector (42.2 dBm),
%                12.2 dBi elements + 9 dB of 8-element beamforming, 7 dB NF
%     Sivers   - Sivers Semiconductors EVK02001 28 GHz evaluation kit
%                (16 + 16 elements, 8 x 2): 32 dBm EIRP, 14 dBi, 6 dB NF,
%                20 deg beam steerable +-45 deg (arXiv:2409.11480)
%     64-el.   - UCSD 64-element 28 GHz transceiver (Kibaroglu et al.,
%                IEEE TMTT 2018): 52 dBm saturated EIRP; receive gain 23 dBi
%                and 6 dB NF assumed (64 patches of ~5 dBi; not in the source)
%   Outputs:
%     - Comms: outage of every link at the 27 dBm operating point, by Monte
%       Carlo over LoS state, shadowing, K-factor and fading. The Survivor
%       keeps the simulation's 8.15 dB penetration loss (its 10 dB penalty
%       less the 1.85 dB distance part), which no 3GPP scenario models.
%     - Radar: P_d against range at 27 dBm. The simulation's sweep
%       (res.sweep) gives P_d against the echo's SNR, pooled over its ranges,
%       powers and RCS values and fitted with a logistic curve; each case
%       shifts the SNR by its hardware and path-loss change, averaged over two-way shadowing
%       (2S, S the one-way value) and multiplied by P_LoS, since a target
%       hidden behind rubble is lost at 28 GHz.
%     - Search: the share of targets in the stationary-target swath (82-169 m
%       ground range) a pass can see, for one look and for two looks
%       (overlapping passes, blockage assumed independent between looks).
    rng(11);
    fc = cfg.fc / 1e9;
    h_bs = cfg.uav_pos(3); h_ut = 1.5;
    chans = {'free space', '3GPP RMa', '3GPP UMa (urban bound)'};
    hw = struct('name', {'generic (simulation)', 'Sivers EVK02001', '64-element array'}, ...
        'eirp', {cfg.P_tx_dBm + cfg.G_tx_dBi, 32, 52}, ...
        'grx', {cfg.G_rx_dBi + 10*log10(cfg.num_rx), 14, 23}, ...
        'nf', {cfg.NF_radar_dB, 6, 6});
    nC = numel(chans); nH = numel(hw);
    A.chans = chans; A.hw = hw;

    % ---- path loss and LoS probability against ground distance ----
    d = 20:5:600;
    A.d2D = d;
    A.fspl = fspl(sqrt(d.^2 + (h_bs - h_ut)^2), fc);
    A.pl_rma_los = pl_rma_los(d, h_bs, h_ut, fc);
    A.pl_rma_nlos = pl_rma_nlos(d, h_bs, h_ut, fc);
    A.pl_uma_los = pl_uma_los(d, h_bs, h_ut, fc);
    A.pl_uma_nlos = pl_uma_nlos(d, h_bs, h_ut, fc);
    A.plos_rma = plos_rma(d);
    A.plos_uma = plos_uma(d);

    % ---- comms: outage at the operating point ----
    op = comm_operating_point(cfg, cfg.P_tx_dBm);
    R = cfg.code_info_bits / cfg.num_data_sc;
    a1 = cfg.alpha1 * cfg.P_total; a2 = cfg.alpha2 * cfg.P_total; t = 2^R - 1;
    th_weak = t / (a2 - t * a1); th_strong = max(t / (a1 - t * cfg.xi * a2), th_weak); th_oma = 2^(2 * R) - 1;
    [~, ~, snr0] = link_noise_power(cfg, 0);                % per-sample SNR at Eb/No = 0 dB
    users = [cfg.user1_target_idx, cfg.user2_target_idx];
    pen = [0, cfg.weak_user_penalty_dB - 20*log10(cfg.targets(users(2)).target_range / cfg.targets(users(1)).target_range)];
    N = 200000;
    A.outage = nan(4, nC, nH);                              % [NOMA strong, NOMA weak, OMA strong, OMA weak]
    A.median_snr_dB = nan(2, nC, nH);
    A.plos_users = nan(2, nC);
    for ic = 1:nC
        g = zeros(2, N, nH);
        for u = 1:2
            Rr = cfg.targets(users(u)).target_range;
            d2 = sqrt(Rr^2 - (h_bs - h_ut)^2);
            snr_fs = op.snr_u1_dB + 20*log10(cfg.targets(users(1)).target_range / Rr) - pen(u);
            switch ic
                case 1
                    los = true(1, N); dPL = zeros(1, N); S = zeros(1, N);
                    Kdb = [cfg.K_factor_dB_strong, cfg.K_factor_dB_weak];
                    K = 10^(Kdb(u) / 10) * ones(1, N);
                    A.plos_users(u, ic) = 1;
                case {2, 3}
                    if ic == 2
                        pl = plos_rma(d2); dL = pl_rma_los(d2, h_bs, h_ut, fc); dN = pl_rma_nlos(d2, h_bs, h_ut, fc);
                        sL = 4; sN = 8; muK = 7; sK = 4;
                    else
                        pl = plos_uma(d2); dL = pl_uma_los(d2, h_bs, h_ut, fc); dN = pl_uma_nlos(d2, h_bs, h_ut, fc);
                        sL = 4; sN = 6; muK = 9; sK = 3.5;
                    end
                    A.plos_users(u, ic) = pl;
                    f0 = fspl(Rr, fc);
                    los = rand(1, N) < pl;
                    dPL = (dL - f0) * los + (dN - f0) * ~los;
                    S = randn(1, N) .* (sL * los + sN * ~los);
                    K = 10.^((muK + sK * randn(1, N)) / 10) .* los;      % NLoS: Rayleigh
            end
            h2 = abs(sqrt(K ./ (K + 1)) + sqrt(1 ./ (K + 1)) .* (randn(1, N) + 1i * randn(1, N)) / sqrt(2)).^2;
            for ih = 1:nH
                snr_dB = snr_fs + (hw(ih).eirp - hw(1).eirp) - dPL - S;
                A.median_snr_dB(u, ic, ih) = median(snr_dB);
                g(u, :, ih) = 10.^(snr_dB / 10) .* h2;               % per-sample SNR
            end
        end
        for ih = 1:nH
            % per-subcarrier SNR = per-sample SNR / (the simulation's snr at 0 dB Eb/No) x its noise at 0 dB
            ns0 = link_noise_power(cfg, 0);
            gs = g(1, :, ih) / 10^(snr0 / 10) / ns0;
            gw = g(2, :, ih) / 10^(snr0 / 10) / ns0;
            A.outage(:, ic, ih) = [mean(gs < th_strong); mean(gw < th_weak); mean(gs < th_oma); mean(gw < th_oma)];
        end
        fprintf('%-24s P_LoS Rescue %.2f Survivor %.2f | outage (NOMA strong/weak, OMA strong/weak), generic: %s | Sivers: %s | 64-el: %s\n', ...
            chans{ic}, A.plos_users(1, ic), A.plos_users(2, ic), mat2str(A.outage(:, ic, 1).', 2), ...
            mat2str(A.outage(:, ic, 2).', 2), mat2str(A.outage(:, ic, 3).', 2));
    end

    % ---- radar: P_d against range ----
    Rs = load(fullfile(fileparts(mfilename('fullpath')), 'results', 'results.mat'), 'res');
    sw = Rs.res.sweep;
    ip = find(sw.ptx_dBm == cfg.P_tx_dBm);
    Rg = sw.range_m(:).';
    A.range_m = Rg; A.rcs = sw.rcs;
    A.Pd = nan(numel(sw.rcs), numel(Rg), nC, nH);
    A.det_range = nan(numel(sw.rcs), nC, nH);
    A.Pd_los = A.Pd;                                          % given line of sight
    A.det_range_los = A.det_range;
    Sg = randn(1, 4000);
    % P_d against the echo's SNR, pooled over every range, power and RCS of
    % the sweep (single element: radar_snr x beam_gain at the target's
    % direction) and fitted with a logistic curve in dB
    [RR, PP, SS] = ndgrid(Rg, sw.ptx_dBm, sw.rcs);
    snr_sw = 10*log10(radar_snr(cfg, RR, SS, PP) .* beam_gain(cfg, repmat(sw.u(:), 1, numel(sw.ptx_dBm), numel(sw.rcs))));
    logi = @(x, q) 1 ./ (1 + exp(-(x - q(1)) / q(2)));
    q = fminsearch(@(q) sum((logi(snr_sw(:), q) - sw.Pd(:)).^2), [median(snr_sw(:)), 1]);
    A.pd_snr_fit = q;
    A.pd_snr_rms = sqrt(mean((logi(snr_sw(:), q) - sw.Pd(:)).^2));
    fprintf('P_d(SNR) logistic: 50 %% at %.1f dB, width %.2f dB, rms misfit %.3f\n', q(1), q(2), A.pd_snr_rms);
    for ir = 1:numel(sw.rcs)
        snr0 = squeeze(snr_sw(:, ip, ir)).';                 % generic, free space
        for ic = 1:nC
            for ih = 1:nH
                dhw = (hw(ih).eirp - hw(1).eirp) + (hw(ih).grx - hw(1).grx) - (hw(ih).nf - hw(1).nf);
                pd = zeros(size(Rg)); pdl = pd;
                for k = 1:numel(Rg)
                    d2 = sqrt(max(Rg(k)^2 - h_bs^2, 1));
                    switch ic
                        case 1, pl = 1; dL = 0; sL = 0;
                        case 2, pl = plos_rma(d2); dL = pl_rma_los(d2, h_bs, h_ut, fc) - fspl(Rg(k), fc); sL = 4;
                        case 3, pl = plos_uma(d2); dL = pl_uma_los(d2, h_bs, h_ut, fc) - fspl(Rg(k), fc); sL = 4;
                    end
                    D = dhw - 2 * dL - 2 * sL * Sg;               % two-way SNR change (dB)
                    pdl(k) = mean(logi(snr0(k) + D, q));
                    pd(k) = pl * pdl(k);
                end
                A.Pd(ir, :, ic, ih) = pd;
                A.Pd_los(ir, :, ic, ih) = pdl;
                k90 = find(pdl >= 0.9, 1, 'last');
                if ~isempty(k90), A.det_range_los(ir, ic, ih) = Rg(k90); end
                k90 = find(pd >= 0.9, 1, 'last');
                if ~isempty(k90), A.det_range(ir, ic, ih) = Rg(k90); end
            end
        end
        fprintf('RCS %.1f m^2: range with P_d >= 0.9 (m), rows free space / RMa / UMa, columns generic / Sivers / 64-el:\n', sw.rcs(ir));
        disp(squeeze(A.det_range(ir, :, :)));
        fprintf('  the same given line of sight (sweep ends at %g m):\n', max(Rg));
        disp(squeeze(A.det_range_los(ir, :, :)));
    end

    % ---- search: visibility of targets in the swath ----
    y = linspace(82, 169, 50);                                % ground range across the swath
    A.vis1 = [1, mean(plos_rma(y)), mean(plos_uma(y))];
    A.vis2 = 1 - (1 - A.vis1).^2;
    fprintf('Targets in the swath visible to one look / either of two looks: RMa %.2f / %.2f, UMa %.2f / %.2f\n', ...
        A.vis1(2), A.vis2(2), A.vis1(3), A.vis2(3));
    A.sar_snr_change_dB = arrayfun(@(k) (hw(k).eirp - hw(1).eirp) + (hw(k).grx - hw(1).grx) - (hw(k).nf - hw(1).nf), 1:nH);
    fprintf('Radar SNR change against the generic radio: %s dB\n', mat2str(round(A.sar_snr_change_dB, 1)));
    A.EbNo_shift_dB = arrayfun(@(k) hw(k).eirp - hw(1).eirp, 1:nH);
    save(fullfile(fileparts(mfilename('fullpath')), 'results', 'a2g_channel_study.mat'), '-struct', 'A');
end

% --- 3GPP TR 38.901 Table 7.4.1-1 and 7.4.2-1 (fc in GHz, distances in m) ---
function L = fspl(d3, fc)
    L = 20 * log10(4 * pi * d3 * fc * 1e9 / 3e8);
end

function L = pl_rma_los(d2, hbs, hut, fc)
    h = 5;
    d3 = sqrt(d2.^2 + (hbs - hut)^2);
    dbp = 2 * pi * hbs * hut * fc * 1e9 / 3e8;
    pl1 = @(x) 20 * log10(40 * pi * x * fc / 3) + min(0.03 * h^1.72, 10) * log10(x) - ...
        min(0.044 * h^1.72, 14.77) + 0.002 * log10(h) * x;
    L = pl1(d3);
    far = d2 > dbp;
    L(far) = pl1(dbp) + 40 * log10(d3(far) / dbp);
end

function L = pl_rma_nlos(d2, hbs, hut, fc)
    h = 5; W = 20;
    d3 = sqrt(d2.^2 + (hbs - hut)^2);
    Ln = 161.04 - 7.1 * log10(W) + 7.5 * log10(h) - (24.37 - 3.7 * (h / hbs)^2) * log10(hbs) + ...
        (43.42 - 3.1 * log10(hbs)) * (log10(d3) - 3) + 20 * log10(fc) - (3.2 * (log10(11.75 * hut))^2 - 4.97);
    L = max(pl_rma_los(d2, hbs, hut, fc), Ln);
end

function L = pl_uma_los(d2, hbs, hut, fc)
    d3 = sqrt(d2.^2 + (hbs - hut)^2);
    dbp = 4 * (hbs - 1) * (max(hut, 1.5) - 1) * fc * 1e9 / 3e8;
    L = 28 + 22 * log10(d3) + 20 * log10(fc);
    far = d2 > dbp;
    L(far) = 28 + 40 * log10(d3(far)) + 20 * log10(fc) - 9 * log10(dbp^2 + (hbs - hut)^2);
end

function L = pl_uma_nlos(d2, hbs, hut, fc)
    d3 = sqrt(d2.^2 + (hbs - hut)^2);
    Ln = 13.54 + 39.08 * log10(d3) + 20 * log10(fc) - 0.6 * (hut - 1.5);
    L = max(pl_uma_los(d2, hbs, hut, fc), Ln);
end

function p = plos_rma(d2)
    p = exp(-(d2 - 10) / 1000);
    p(d2 <= 10) = 1;
end

function p = plos_uma(d2)
    p = 18 ./ d2 + exp(-d2 / 63) .* (1 - 18 ./ d2);             % h_UT <= 13 m: C' = 0
    p(d2 <= 18) = 1;
end
