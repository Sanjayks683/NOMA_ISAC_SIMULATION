# 6G NOMA-ISAC UAV Search & Rescue Simulation

MATLAB simulation of a UAV-borne Integrated Sensing and Communication (ISAC)
system. A single OFDM waveform simultaneously:

- serves two power-domain **NOMA** users (a strong "Rescue Team" user and a weak
  "Survivor" user) over a Rician air-to-ground channel, with imperfect SIC and
  channel coding, and
- illuminates three ground targets, whose echoes an 8-element receive array
  turns into **range-Doppler-angle** detections and ground positions, out to
  575 m through three range gates.

Phase V benchmarks NOMA against an OMA (OFDMA) baseline over a Monte Carlo
Eb/No sweep and reports:

- **Uncoded BER:** simulated with confidence intervals, and exact analytic.
- **Coded block error rate and exact outage.**
- **Rates:** ergodic rates, plus NOMA and RSMA against an optimised OMA.
- **Sensing:** per-target detection probability, false-target rate, and range,
  velocity, angle and position RMSE against the Cramér–Rao bound.

Separate studies cover:

- ground clutter,
- hardware impairments and multipath,
- OTFS and AFDM against OFDM (with linear and iterative detection), LDPC
  against the convolutional code, and frame interleaving,
- NOMA, RSMA, SDMA and OMA with several UAV antennas and imperfect CSIT,
- the 3GPP TR 38.901 RMa/UMa channels (the UAV as a 50 m transmitter) and two datasheet radios in place of free
  space and generic values,
- the range/Doppler window;
- a stationary-target mode (focused long integration, SAR-style) that
  lifts stationary targets out of ground clutter, with autofocus against
  navigation error;
- a full search mission: a lawnmower pattern over a 0.14 km² debris field
  with random survivors, vehicles and debris;
- the same search with every pass imaged whole (no cueing, false alarms
  counted over the whole area) and with overlapping passes, over smooth
  (Rayleigh) and spiky (K-distributed) clutter;
- small debris in rubble (longer integration, texture-aware CFARs, discrete
  strong scatterers), targets on rubble heaps, and absolute position with
  velocity aiding.

---

## Contribution and closest work

**Contribution.** A link-level, end-to-end evaluation of one 28 GHz OFDM
waveform that serves two power-domain NOMA users and senses ground targets
from a UAV, for search and rescue. It shows that in this setting NOMA's value
is reliability, not rate, and that burial pushes NOMA's rate gain to
additional attenuations where single-frame radar has already lost the
Survivor:
- **Reliability.** At a realistic 0.5 W and equal payload, NOMA cuts the
  buried Survivor's block errors by 47.9 % (paired bootstrap 95 % CI
  46.7–49.2 %, ten independent seeds). With imperfect SIC (ξ = 0.01), the
  optimised Rescue Team rate gain over OMA is −0.2 % at a guaranteed Survivor
  rate of 1 bit/data RE.
- **Burial.** Rubble costs the radio link Δ and the radar echo 2Δ, on top of
  a buried baseline: 8.15 dB of rubble one way, so 16.3 dB on the echo. Δ is
  an additional attenuation in dB, not a rubble thickness.
  - With imperfect SIC (ξ = 0.01), a NOMA rate gain of at least 5 % over an
    optimised OMA needs Δ ≥ 17 dB when the Survivor is guaranteed
    1 bit/s/Hz. It needs Δ ≥ 12 dB for 2 bit/s/Hz, and never comes for
    0.5 bit/s/Hz.
  - In the full scene, the detector's beam-agnostic sidelobe-artefact rule
    rejects the Survivor from Δ ≈ 1.0 dB (0.96 dB): P_d is 0.36 at 1 dB and 0
    from 2 dB, against 1.00 with the Survivor alone. This is a property of the
    current detector, not a physical limit.
  - The noise limit comes soon after: alone, the Survivor's P_d passes 0.5
    near Δ = 5.5 dB (0.68 at 5 dB, 0.29 at 6 dB) and is 0 from 9 dB.
  - So both rate-gain onsets (12 and 17 dB) come after the radar has lost the
    Survivor, even with the Survivor alone.
  - The link degrades but keeps working over the same range: the NOMA coded
    BLER is 1.3 % at 5 dB, 6.0 % at 10 dB and 31.4 % at 15 dB.
  - With perfect SIC there is a gain at every Δ.
  - Scope: single 1.64 ms radar frames without clutter. The 0.2 s focused mode
    was not evaluated on the buried Survivor, so this ordering is not
    established for longer integration.

**Closest work.** The source-checked comparison, from the literature review in
`paper/literature_review/`, is the paper's Table I (`paper/tables/`). It also
covers Huang et al. (2025, 2026) on UAV ISAC search and rescue and mission
planning, and Cerna Loli et al. (2022), which already evaluates finite-code,
link-level ISAC. The project therefore claims a controlled coded-reliability
and empirical-detection study under stated assumptions, not a first.

| Work | What it does | Assumptions | What this project adds |
|---|---|---|---|
| Moro et al., *Remote Sensing* 16:3031, 2024 | UAV ISAC for avalanche search and rescue: RSSI-based localisation of victims' devices, SAR with a snow model; measured 10 GHz FMCW radar with OFDM emulation | One emitter link, no multiple access | Two users at link level (coded BLER, NOMA vs optimised OMA, imperfect SIC); detection statistics (P_d, false alarms) in clutter; autofocus; complete missions. It is simulation only: Moro's measurements are physical evidence this project does not have |
| Moro et al., arXiv 2401.10606, 2024 | 5.9 GHz OFDM UAV SAR; bistatic field test with chirp measurements emulating OFDM; QPSK BER, NESZ | One link | As above |
| Yao et al., arXiv 2406.19205 and Globecom Workshops 2024 (CoRSMA-ISAC) | Coordinated multi-UAV RSMA-ISAC for emergency response; RSMA vs SDMA, NOMA and OMA | Achievable-rate formulas with successful SIC; bandwidth-split NOMA/OMA baselines; sensing-SNR constraints | Imperfect SIC and an optimised OMA at equal payload; coded BLER; a full radar chain with clutter and CFAR; RSMA, SDMA and OMA with 1–4 antennas and imperfect CSIT |
| Lyu, Zhu & Xu, IEEE TWC 2023 | UAV ISAC maneuver and beamforming | 0.5 W, reference-gain channel model | The same 0.5 W with clutter, 3GPP blockage and hardware effects |
| Sturm & Wiesbeck, Proc. IEEE 2011 | OFDM radar from the communication frame, with moving-target examples and a road-test demonstrator | Ground-based radar | An airborne platform, an 8-element array, ground positions, three range gates |

**Consistent with selected published trends.** The project does not
reproduce the multi-UAV CoRSMA-ISAC system or its settings. Under the same
simplifications, its results follow the published trends:
- Against an equal-split OMA, the baseline style of CoRSMA-ISAC, NOMA gains
  here too: up to +10 % sum rate (14 dB, fixed α, ξ = 0.01; *Communications*).
- With perfect SIC (ξ = 0), as CoRSMA-ISAC assumes, and both schemes
  optimised, NOMA gains +91 % at 7 dBm and +5.5 % at 27 dBm
  (*Communications*, optimised rates).
- RSMA equals NOMA with one antenna, as theory predicts. With four antennas
  and imperfect CSIT it gains at most +5.3 % over the best simpler scheme
  (*Several UAV antennas*).
- The 0.5 W rate tie appears only once SIC is imperfect and OMA is optimised
  as well.

---

## Requirements

**Base MATLAB R2020a or later. No toolboxes.** R2020a is the first release
with `exportgraphics`, which writes every figure. QAM modulation, bit-error
counting and the Chebyshev / Taylor / Hann windows are implemented locally
(`qam_modulate.m`, `qam_demodulate.m`, `sense_window.m`); the windows match
SciPy's reference implementations to 1e-15. `clim` is used where available
with a `caxis` fallback. Tested on MATLAB R2026b.

**If the project folder sits inside the MATLAB installation folder**
(`matlabroot`, which is `S:\` on this machine), MATLAB caches it like a
toolbox and does not see files added later. Run `rehash toolboxreset` once
after adding or renaming files, or move the project out of `matlabroot`.
When the project is on the path rather than the current folder, run
`rehash toolboxreset` after `addpath`.

## Running

```matlab
cd noma_isac_simulation
main_simulation
```

or, without the desktop, `matlab -batch "rehash toolboxreset; main_simulation"`.

**Regression tests** (about 30 s): `run_tests`, or
`matlab -batch "rehash toolboxreset; run_tests"`, which exits with an error
if a test fails. `tests/test_noma_isac.m` pins the properties the results
depend on:
- the configuration's invariants;
- QAM and both channel codes (noise-free round trips);
- the Jakes fading correlation at eight lags from 1 to 255 symbols;
- the simulated uncoded BER of all four links against the exact analytic BER;
- the zero-error bounds;
- the SAR tile using the requested number of sub-apertures, whose images add
  up to the full image;
- the cache fingerprints detecting a changed configuration or source file.

**Cached raw data.** The long studies (`sar_study`, `search_mission`,
`strip_mission`, `rubble_study`) keep raw images under `tempdir`. Every raw
file carries a fingerprint (`cache_fingerprint.m`):
- the configuration it was simulated with;
- the source of the study file and of every project file it reaches.

A worker re-simulates a file whose fingerprint differs from the current
one, and the analysis refuses such files rather than mix two code versions
(`cache_matches.m`). Editing `plot_studies.m` never invalidates a cache.

**Seeded final suite.** Run `powershell -File .\run_final_suite.ps1` to
regenerate every study in a private source snapshot and an empty raw-cache
directory. `-MaxWorkers 4` lowers the number of concurrent MATLAB processes;
the default is eight. `-CheckOnly` lists the jobs without executing them.
Progress is recorded in `results/final_suite_status.json`. Current datasets
remain available until all study jobs and final validation pass. The runner
then replaces them with the complete suite and records the source SHA-256
hashes and per-job logs. Its private raw cache is removed after publication.

The core entry points use `reproducibility_seed`: main 41001; link flat,
multipath, iterative flat, iterative multipath and sensing 42001–42005;
impairment communications/sensing 43001/43002; clutter 44001; window 45001.
They save `run_meta`, including the generator (`twister`) and MATLAB version.
- **Same starting seed, paired only where the draws match.** In the link,
  impairment, clutter and window studies, every case restarts its study's
  seed right after its configuration is built. Cases share their random
  draws only while they consume random numbers identically. That holds for
  the link study's codes, interleavers and waveforms, the window study's
  windows, the clutter study's clutter levels (for one receiver) and the
  impairment study's PA cases: these are paired (common random numbers).
  Phase noise, multipath taps, self-interference phases, and receivers with
  more elements or symbols draw extra numbers, so those cases diverge from
  their first extra draw and compare as independent repetitions.
- **Other studies.** They keep their scene and repeat seeds.
- **Private stream.** `parameters_config` draws its fixed pilots and
  interleaver from a private stream (seed 42), so it never resets or advances
  the global stream that the study seeds govern. A regression test pins
  both.

The suite initializes every MATLAB process with `twister`. Exact numerical
reproduction needs the recorded MATLAB version, code and thread setting.

**Which datasets come from the seeded code.** All of them. Every dataset,
log and study figure in `results/` was regenerated by `run_final_suite.ps1`
on 15–16 October 2026 from one source snapshot (67 of 67 jobs passed; source
hashes in `results/final_suite_manifest.json`). A rerun with the recorded
MATLAB version and thread setting repeats them.

`paper_metrics` derives the rate normalization and decoded-payload goodput
from saved configurations and BLER, and writes `results/paper_claims.json`
with source fields and derivations. It does not treat achievable Gaussian
rates as decoded payload throughput.

`main_simulation` first calibrates the CFAR threshold on 20 noise-only frames,
then runs:

1. **The comm sweep:** 16 Eb/No points.
   - Each point runs at least 200 frames and continues until every raw-BER
     confidence interval is within 25% (up to 2,000 frames).
   - Every frame carries channel-coded data. Frames are decoded until every
     block-error-rate interval is within 25% (up to 600 frames).
   - The exact outage probability and the exact analytic BER are computed at
     every point.
2. **The rate study** (seconds): NOMA and RSMA against OMA, all optimised.
3. **The three-target sensing scenario** at the configured transmit power:
   200 frames through the full 8-element array.
4. **The sensing range sweep:** 26 ranges (60–560 m) x 3 powers x 3 RCS
   x 100 frames.

A full run takes about an hour on an 8-core laptop (100 minutes in the final
suite, sharing the machine with ten other studies); decoding is most of it. Everything is saved to `results/`: `results.mat` (cfg, res, vis) and
one PNG per figure. For quick iteration, lower `cfg.num_monte_carlo`,
`cfg.mc_max_frames` and `cfg.sense_sweep_frames` in `parameters_config.m`.

The studies are separate and can run in parallel MATLAB sessions:

| Script | What it does | Time |
|---|---|---|
| `clutter_study` | SCR in each target cell, and detection against clutter reflectivity for 1, 8 and 16 elements, with the 2D or range-only CFAR | ≈20 min |
| `impairment_study` | PA back-off, phase noise, multipath (comm); PA, phase noise, self-interference and its cancellation (sensing) | ≈30 min |
| `link_study('flat')`, `('multipath')`, `('sensing')`, then `('plot')` | Convolutional vs LDPC, per-symbol vs frame interleaving, OFDM vs OTFS vs AFDM | ≈50 / 35 / 2 min |
| `window_study` | Range/Doppler tapers with the array | ≈15 min |
| `sar_study(1..6)`, then `('plot')` | Stationary-target mode: focused 0.05–0.4 s integration against clutter, three targets x forward / side-looking pass, with 1 / 3 / 10 mm path error and autofocus | ≈60 min each (six in parallel) |
| `search_mission(1..6)`, then `('analyze')`, `('plot')` | Six random search missions (needs `sar_study(4)` for the thresholds) | ≈13 min each |
| `strip_mission('run', w, 8)` for w = 1..8 in parallel, then `('analyze')`, `('plot')` | The six missions with every pass imaged whole, nine overlapping passes, cued autofocus (`('dry')` tests the pipeline on two short lanes first) | ≈4 h on 8 cores; analysis 3 min |
| the same with a last argument `'K'`: `strip_mission('run', w, 8, 'K')`, `('analyze', 'K')`, `('plot', 'K')` | The six missions over K-distributed clutter, every other random draw as in the Rayleigh run | ≈4.5 h on 8 cores |
| `link_study('iterflat')`, `('itermultipath')` | OTFS and AFDM again with the iterative (VAMP) detector | ≈19 / 17 min |
| `rsma_miso_study(parameters_config())`, then `plot_studies('rsma')` | NOMA, RSMA, SDMA and OMA with 1, 2 and 4 UAV antennas and imperfect CSIT | minutes |
| `a2g_channel_study(parameters_config())`, then `plot_studies('a2g')` | 3GPP RMa / UMa channel and two datasheet radios (needs `results.mat` from `main_simulation`) | ≈1 min |
| `rubble_study('run', w, 8)` for w = 1..8 in parallel, then `('analyze')`, `('terrain')`, `('plot')` | Small debris over spiky clutter: 0.2 vs 0.4 s, four CFARs, discrete scatterers; velocity aiding and a reference reflector; targets on heaps (`('dry')` tests the pipeline on two slices first) | ≈2 h on 8 cores; terrain 2 min |
| `headline_uncertainty('run', seeds)` in parallel sessions (e.g. 101:102 … 109:110), then `('analyze')` | Ten independent seeds at the 27 dBm operating point, paired NOMA–OMA intervals | ≈4 min per seed |
| `buried_survivor_study(parameters_config())`, then `plot_studies('buried')` | The Survivor buried deeper at the cited 27 dBm: extra rubble loss 0-20 dB on the Survivor only (link Δ, echo 2Δ); exact BER, outage, optimised rates and sensing (full scene and Survivor alone, single frames) on a 1 dB grid, simulated coded BLER at 0/5/10/15/20 dB | ≈2 h |

Each saves `results/<study>.mat` and a PNG; `plot_studies` redraws the
study figures from the saved data.

Four figures come from `main_simulation`:

- **Telecom dashboard** — BER with 95% confidence intervals and the exact
  analytic curves (hollow triangles mark points with no errors, drawn at
  1/N; see *Statistics*), ergodic sum-rate with the NOMA-gain window shaded, constellation
  with EVM, per-user ergodic rates. A dotted line marks where the configured
  transmit power puts the users.
- **Sensing dashboard** — range-Doppler map over all three range gates (the
  maximum over the beams), ground-localisation errors of every frame with
  the CRB radius, P_d against range for every transmit power and RCS, range
  / velocity RMSE against range with the Cramér–Rao bound, and a scenario
  summary.
- **NOMA and RSMA vs optimised OMA** — rate regions at the configured power
  for each SIC residual, and the best-NOMA / best-RSMA vs best-OMA gain at a
  guaranteed Survivor rate.
- **Coded link reliability** — coded block error rate with confidence
  intervals and the exact outage probability, NOMA vs OMA, for each user.

## File map

| File | Role |
|---|---|
| `main_simulation.m` | Orchestrator — run this |
| `parameters_config.m` | All parameters, with startup consistency assertions; `parameters_config(overrides)` for the studies |
| `cfar_calibrate.m` | Sets the CFAR threshold factor from noise-only frames (all beams) |
| `link_noise_power.m` | Eb/No → noise power for the comm receivers |
| `qam_modulate.m`, `qam_demodulate.m`, `qam_llr.m` | Gray-coded square QAM, hard decisions, max-log LLRs |
| `phase1_waveform.m` | NOMA superposition, waveform spreading, OFDM modulation |
| `waveform_precode.m`, `waveform_deprecode.m`, `waveform_detect.m`, `afdm_matrix.m` | OFDM / OTFS / AFDM mapping; LMMSE or iterative (VAMP) detection |
| `phase2_a2g_channel.m`, `jakes_process.m` | Rician A2G comm channels (flat or multipath) with Clarke/Jakes-correlated scattering, phase noise, AWGN |
| `ofdm_demod_ls.m` | Shared receiver: delay-domain LS channel estimation + ZF equalisation |
| `phase3_sic_decoder.m` | Imperfect-SIC decoding, raw (uncoded) BER |
| `conv_trellis.m`, `ldpc_code.m`, `ldpc_encode.m`, `ldpc_decode.m` | Convolutional trellis; LDPC construction, encoder, min-sum decoder |
| `channel_encode.m`, `channel_decode.m` | Encoding with bit interleaving; Viterbi or LDPC decoding |
| `cw_to_stream.m`, `stream_to_cw.m` | One codeword per symbol, or frame interleaving |
| `coded_receivers.m` | Coded reception of all four links, codeword-level SIC for NOMA |
| `link_outage.m` | Exact outage probability from the Rician CDF |
| `analytic_ber.m` | Exact average BER of all four links (imperfect SIC included) |
| `comm_sweep.m`, `zero_error_bound.m` | The communications Monte Carlo sweep (used by the studies too); 95% upper bounds for points with no errors |
| `comm_operating_point.m` | Where the transmit power puts the comm users on the Eb/No axis |
| `pa_model.m`, `pa_grid.m`, `phase_noise.m` | Rapp PA, PA on a transmit grid, Wiener phase noise |
| `radar_frame.m` | One received radar frame: echoes, noise, clutter, self-interference, impairments |
| `radar_echo.m` | Target echoes: exact fractional delay, Doppler, array steering |
| `radar_clutter.m`, `sector_gain.m` | Ground clutter (tapped delay line); antenna patterns |
| `radar_si.m`, `radar_noise.m` | Transmitter self-interference; receiver noise |
| `radar_snr.m` | Radar equation: echo SNR per resource element from the link budget |
| `array_steering.m`, `beam_gain.m`, `ground_position.m` | Receive ULA steering, best-beam gain, range + angle → ground position |
| `phase4_radar_processor.m` | SI cancellation, range gates, range-Doppler per element, beams, 2D CA-CFAR, peak extraction, angle estimation |
| `sense_window.m` | Range / Doppler taper (Chebyshev, Taylor, Hann, none) |
| `sensing_scenario.m`, `associate_detections.m` | The three-target scenario; detection-to-target association |
| `sensing_crb.m` | Cramér–Rao bounds on range, velocity, angle and ground position |
| `phase5_benchmarking.m` | Runs the sweeps and the scenario; the sensing range sweep |
| `noma_rate_study.m` | NOMA, RSMA and OMA rate regions, all optimised |
| `dashboard_visualizer.m`, `export_figures.m`, `plot_saved_results.m` | The four main figures; PNG export; redraw from `results.mat` |
| `sar_tile.m` | Stationary-target mode: one coherent interval of a ground tile, simulated after range compression and focused by backprojection (also as 64 sub-aperture images) |
| `sar_autofocus.m` | Sharpness autofocus: sub-aperture phases by coordinate descent, held to a smooth polynomial |
| `sar_cfar_eval.m` | CFAR on focused images: threshold calibration, false alarms, detection and position error |
| `search_mission.m` | Lawnmower search of a random scene, per-target imaging, mission statistics and coverage map |
| `sar_swath_tile.m` | Whole-swath imaging: one 20 m slice of a pass, with the navigation error in the echoes, focused with the true and the believed trajectory; optional ground texture, discrete scatterers and imaging height |
| `strip_mission.m` | Every pass of the six missions imaged whole, nine overlapping lanes; block, gated and cued autofocus; CFAR over the whole mosaic, single vs double coverage; optionally over K-distributed clutter |
| `sar_autofocus_poly.m` | Sharpness autofocus over a smooth phase only (Legendre orders 2–6, grid search), for small windows |
| `rsma_miso_study.m` | NOMA, RSMA, SDMA and OMA with several UAV antennas and imperfect CSIT |
| `a2g_channel_study.m` | 3GPP TR 38.901 RMa / UMa channel and datasheet hardware: comm outage, radar P_d against range, visibility |
| `rubble_study.m` | Small debris over spiky clutter (integration time, texture-aware CFARs, discrete scatterers), targets on heaps, absolute position with velocity aiding |
| `buried_survivor_study.m` | The Survivor buried deeper: NOMA vs OMA and radar detection as the Survivor's link weakens at 27 dBm |
| `clutter_study.m`, `impairment_study.m`, `link_study.m`, `window_study.m`, `sar_study.m`, `plot_studies.m` | The studies and their figures |
| `headline_uncertainty.m` | Independent-seed repeats and paired intervals for the NOMA advantage at the operating point |
| `cache_fingerprint.m`, `cache_matches.m` | Fingerprints of cached raw data (configuration + source), checked before reuse |
| `run_tests.m`, `tests/test_noma_isac.m` | Regression tests |

`presentation/` holds the final project deck (12 slides).

The microcontroller demo is a separate project, `S:\NOMA_ISAC_BOARD_DEMO`. It
is a scaled-down receiver chain on an NXP FRDM-MCXN236 (Cortex-M33,
150 MHz). Its firmware is in `src/` (`main.c`, `ofdm.c`, `comm.c`, `radar.c`,
`isac.h`), its measured results in `results/`, and its web console in
`web/`. It is a demonstration and not part of this simulator's results.

---

## System parameters

| Parameter | Value |
|---|---|
| Carrier / bandwidth | 28 GHz / 100 MHz |
| FFT size / cyclic prefix | 512 / 128 |
| OFDM symbols per frame | 256 |
| Data / pilot subcarriers | 342 / 114 (uniform comb, spacing 4; a different QPSK pilot sequence in every symbol) |
| NOMA power split | alpha1 = 0.2 (strong), alpha2 = 0.8 (weak) |
| SIC residual factor | xi = 0.01 |
| Targets | Survivor 122.47 m, Vehicle 98.99 m, Debris 159.37 m (stationary) |
| Communication user positions | Rescue Team rides Vehicle (98.995 m slant, 85.440 m ground); Survivor terminal shares target 1 (122.474 m slant, 111.803 m ground) |
| Radar receive array | 8 elements, λ/2, horizontal, normal to the sector boresight (3° azimuth) |
| Detection beams | 10, spaced 1/8 in direction cosine, 30 dB Chebyshev taper |

Derived limits, printed and asserted at startup:

| Quantity | Value |
|---|---|
| Sensing band | 457 contiguous subcarriers (456 active + DC null), 89.3 MHz |
| Processed range | 575.6 m: 3 range gates of 191.87 m (one CP each) |
| Unambiguous range (subcarrier grid) | 767.5 m |
| Range resolution / bin spacing | 1.68 m / 0.75 m (≈2.1 m after the Taylor 40 dB window) |
| Velocity resolution / bin spacing | 3.27 m/s / 1.63 m/s |
| Max unambiguous velocity | 418 m/s |
| Array beamwidth | ≈15° at broadside (30 dB taper) |
| CFAR guard / training cells | [5 4] / [4 4] (guard derived from the window mainlobe); range-only mode [5 0] / [16 0] |
| NLoS fading | Clarke/Jakes correlation J₀(2πf_Dτ) at every lag, f_D = 1.40 kHz (15 m/s at 28 GHz): coherence time ≈302 µs ≈ 47 OFDM symbols, about five per 256-symbol frame |

Invariants asserted rather than assumed, because violating them produces
quietly wrong numbers instead of an error:

1. **No target or sweep point beyond the processed range**, the lesser of
   num_range_gates CP lengths and the grid limit `c/(2*delta_f)`.
2. **The range gates must tile the range grid**: `N_cp*N_range/N_fft` must
   be an integer.
3. **The pilot comb must be uniformly spaced.**
4. **Every user must carry exactly one codeword per OFDM symbol**, in both
   schemes.
5. **The multipath delay spread must stay inside the CP.**

A further check warns if the NOMA and OMA payloads differ.

**Link budget** (`parameters_config.m`, section 6b). The radar uses the radar
equation with these physical values; no gain is tuned to the results.

| Parameter | Value |
|---|---|
| UAV transmit power | 27 dBm (0.5 W, the P_max of Lyu et al., IEEE TWC 2023) |
| Transmit sector beam | 50° x 15° (covers −21…+27° azimuth, 18…30° depression) → 15.2 dBi |
| Radar receive | 8 patch elements, 100° x 15° → 12.2 dBi each, +9.0 dB coherent array gain |
| Radar noise figure / system losses | 7 dB / 3 dB |
| Radar noise | kT0·F·fs over 100 MHz = −87 dBm |
| Ground terminals | 5 dBi, noise figure 9 dB |
| Survivor burial | link: 8.15 dB of rubble, which with 1.85 dB of extra distance puts it 10 dB below the Rescue Team; echo: the rubble crossed twice, 16.3 dB (`cfg.survivor_buried`; the clutter, SAR and mission studies use surface targets) |
| Resulting echo SNR per RE per element | Survivor −33.4 dB (−17.1 dB before the 16.3 dB of rubble), Vehicle −6.4 dB, Debris −26.9 dB |
| Coherent integration (456 x 256 x 8) | +59.7 dB |
| Rescue Team link | path loss 101.3 dB, SNR 30.9 dB → **29.6 dB on the Eb/No axis** |

**Eb/No convention.** `link_noise_power` counts one user's bits per data
subcarrier (2 for QPSK). A superposed NOMA symbol carries both users' 4 bits,
so aggregate Eb/No is 3.01 dB below the axis. NOMA and OMA carry equal payload
and share the conversion, so their comparison is unaffected; absolute positions
against other papers shift by 3 dB. E_b is the energy of the whole transmitted
OFDM symbol without its cyclic prefix (both users' layers and the pilots),
divided by one user's coded bits (684 per OFDM symbol, from 336 information
bits), so the per-sample SNR is
Eb/No + 10 log10(2·342/512) = Eb/No + 1.26 dB. Per information bit, Eb/No
would be 3.09 dB higher, or 4.06 dB higher with the cyclic prefix charged too.

---

## Results

**Rate normalization.** One user carries 336 information bits per OFDM
symbol. This is 336/342 = 0.98246 information bits per data resource element
(RE). Over the nominal 100 MHz, with pilots, guard bands and cyclic prefix,
the offered payload is 336/640 = 0.525 bit/s/Hz, or 52.5 Mbit/s per user.
Decoded-payload goodput is `52.5e6 * (1 - BLER)` bit/s, without HARQ or other
protocol overhead. Both schemes use the same normalization. Gaussian
ergodic rates below are per data RE, not measured decoded throughput;
conversion to a nominal-bandwidth rate multiplies by 342/640 = 0.534375.
Optimized rate constraints use the same data-RE convention.

**All numbers below come from MATLAB R2026b**, the final suite of 15–16 Oct
2026 (see *Provenance*):
- `main_simulation`: log in `results/run_log.txt`, data in
  `results/results.mat`.
- `clutter_study`, `impairment_study`, `link_study`, `window_study`,
  `buried_survivor_study` and the other studies: logs in
  `results/*_log.txt`, data in `results/*.mat`.
- `sar_study(1..6)` and `search_mission(1..6)`: one log per part, the
  mission analysis in `results/search_mission_analysis_log.txt`.
- `strip_mission`: eight worker logs `results/strip_worker_*_log.txt`, the
  analysis in `results/strip_mission_analysis_log.txt` and
  `results/strip_mission.mat`.
- `strip_mission(..., 'K')`: worker logs
  `results/strip_K_worker_*_log.txt`, the analysis in
  `results/strip_mission_K_analysis_log.txt` and `results/strip_mission_K.mat`.
- The sensing numbers use the Taylor 40 dB window. The window study
  itself compares windows, and the comm results do not depend on the window.

Sensing follows the physical link budget (27 dBm, see *System parameters*).
Communications are swept over Eb/No, with the 27 dBm operating point marked.
Unless a study says otherwise there is no clutter, no self-interference and
an ideal radio: the study sections show what each of these costs.

### Statistics

- **The frame is the independent trial.** Every comm frame draws new fading,
  noise and data. Within a frame errors are correlated: the fading is flat
  across the band and changes over ~47 symbols, so one fade spoils many bits
  and codewords at once. Every ± on a BER or block error rate is therefore a
  frame-level 95 % confidence interval (1.96 × the standard deviation of the
  per-frame values / √frames), not one computed as if every bit were
  independent.
- **A point with no errors is reported as "0 in N"**, with two one-sided
  95 % upper bounds from the exact binomial (Clopper–Pearson) limit
  1 − 0.05^(1/n) (`zero_error_bound.m`). Each holds only under its own
  independence assumption:
  - *Independent trials* (n = bits or codewords): 1.95×10⁻⁵ for 153,600
    codewords. It assumes every codeword fails independently. Fading makes
    failures cluster within a frame, so here this value is optimistic.
  - *Frames* (n = frames): 5.0×10⁻³ for 600 frames. It bounds the probability
    that a frame holds any failure, which is never below the per-codeword
    failure rate, so it needs no assumption about dependence inside a frame.
    It assumes only that frames are independent, which they are by
    construction (fresh fading, noise and data). It is conservative.

  Neither is the bound under the actual within-frame dependence, which is
  not computed. With failures positively correlated inside a frame, such a
  bound would be expected to fall between the two, but only the frame-level
  value is guaranteed. 1/N (6.5×10⁻⁶ for 153,600) is only where the figures
  draw such a point (hollow triangles): it is a plotting position, not a
  bound.
- **The exact outage probability** (`link_outage.m`) is the limit a long code
  approaches in flat fading with one codeword per symbol. It is not a strict
  lower bound for a finite code, and a finite measurement can fall below it
  by chance. It has no Monte Carlo noise and fills in where zero-error points
  carry little information.

### Sensing at 27 dBm (0.5 W), 8-element receive array

Three targets at their true positions, 200 frames, Taylor 40 dB window:

| Target (RCS, range) | Echo SNR per RE per element / integrated | P_d | Range RMSE (CRB) | Velocity RMSE (CRB) | Angle RMSE in u (CRB) | Ground position RMSE (CRB) |
|---|---|---|---|---|---|---|
| Vehicle (5 m², 99 m) | −6.4 / 53.3 dB | 1.00 | 0.26 cm (0.14) | 0.006 m/s (0.003) | 2.8×10⁻⁴ (2.1×10⁻⁴) | 3.0 cm (2.3) |
| Survivor (1 m², 122 m, buried) | −33.4 / 26.3 dB | 1.00 | 4.89 cm (3.15) | 0.099 m/s (0.061) | 8.1×10⁻³ (4.7×10⁻³) | **108.8 cm** (63.4) |
| Debris (0.3 m², 159 m) | −26.9 / 32.8 dB | 1.00 | 2.48 cm (1.49) | 0.047 m/s (0.029) | 3.2×10⁻³ (2.2×10⁻³) | 51.8 cm (35.9) |

False targets: 0.28 per frame over 10 beams. The design P_fa is 10⁻⁶ per
cell, and ten beam maps test ten times the cells of one.

- **Every target is located on the ground**, not only in range and Doppler.
  The buried Survivor, whose echo crosses the rubble twice and arrives
  16.3 dB weaker, is placed within 109 cm RMS, dominated by the angle error
  across the line of sight.
- **Range and velocity sit at 1.6–2.2× the CRB, angle and position at
  1.3–1.7×.** The angle fit uses the untapered aperture.
- **The array** adds 9 dB of receive gain less 3 dB of element gain over the
  single sector antenna, and permits a lighter window (*Window choice*).
- **Ground clutter is absent here.** On rough ground a stationary target is
  clutter-limited in this mode, and the stationary-target mode below takes
  over (see *Ground clutter* and *Stationary-target mode*).

**Detection against range.** Farthest slant range with P_d ≥ 0.9, for one
target moved along the Survivor's azimuth (60–560 m, 100 frames per point).
These are ideal-sensing ranges:
- free-space line of sight, no clutter and no self-interference;
- a non-fluctuating point target, seen with the best beam's gain;
- the transmit beam assumed steered to keep the target inside it.

They mark the observed noise-limited extent on the 20 m sweep grid, not a range to expect over
rubble (*Ground clutter*, *3GPP RMa/UMa channels*):

| RCS | 7 dBm | 17 dBm | 27 dBm |
|---|---|---|---|
| 0.3 m² (debris) | 100 m | 220 m | 380 m |
| 1 m² (survivor) | 160 m | 280 m | 520 m |
| 5 m² (vehicle) | 240 m | 420 m | ≥ 560 m |

- **The fixed sector is much shorter.** The same sweep with the transmit and
  receive sector left at its configured boresight (the same draws) keeps
  P_d ≥ 0.9 for a 1 m² target only from 100 to 200 m, the sector's
  footprint. The 520 m needs the sector re-aimed at the target.
- **Range gates lift the 192 m cyclic-prefix ceiling.** Detection range is then
  set by the link budget. With the 3GPP channel's shadowing, the generic
  radio's 1 m² range given line of sight falls to 280 m (*3GPP RMa/UMa
  channels*).
- **Accuracy stays within 1.2–3.1× the CRB at every range.** Over all sweep
  points with P_d ≥ 0.5, the medians are range RMSE / CRB 1.59 and velocity
  RMSE / CRB 1.65. A 1 m² target at 27 dBm is ranged to 0.23 cm at 60 m,
  0.75 cm at 120 m, 1.8 cm at 200 m and 7.8 cm at 400 m.
- **No gate artefacts.** Targets straddling a gate boundary are detected
  normally, and false targets average 0.026 per frame across the sweep. The
  pilots differ from symbol to symbol; repeated pilots would leave each target a
  coherent ghost one gate further out.
- **The sweep models the array by its best-beam gain**, which is 8.2 dB
  towards the Survivor's azimuth: 9.0 dB of array gain less the taper and
  beam-straddle loss.

**Window choice with the array** (`window_study.m`, 200 frames per window at
27 dBm):

| Window | Peak sidelobe / artefact rejection | Range RMSE / CRB (Survivor, Vehicle, Debris) | Velocity RMSE / CRB | P_d (Survivor, Vehicle, Debris) | Errors at +40 dB | P_d ≥ 0.9 to (0.3 m² @ 7 / 17 dBm, 1 m² @ 7 dBm) |
|---|---|---|---|---|---|---|
| Chebyshev 60 dB | −60.0 / 34.8 dB | 1.91, 2.41, 2.21 | 2.14, 2.30, 2.21 | 1.00, 1.00, 1.00 | 0.00 / frame | 100 / 180 / 140 m |
| **Taylor 40 dB** (default) | −38.9 / 28.9 dB | **1.46, 2.04, 1.71** | 1.58, 2.34, 1.71 | 1.00, 1.00, 1.00 | 0.12 / frame | 100 / 200 / 160 m |
| Taylor 35 dB | −35.2 / 25.2 dB | —, 2.01, 1.61 | —, 2.54, 1.61 | **0.00**, 1.00, 1.00 | 1.15 / frame | 120 / 200 / 160 m |
| Taylor 30 dB | −30.3 / 20.3 dB | —, 2.05, — | —, 2.94, — | **0.00**, 1.00, **0.01** | 2.20 / frame | 120 / 220 / 160 m |
| Hann | −31.5 / 21.5 dB | —, 2.54, 2.23 | —, 2.51, 2.28 | **0.00**, 1.00, 0.99 | 1.07 / frame | 100 / 180 / 140 m |

(— : P_d below 0.5, so no meaningful RMSE.)

**Why Taylor 40 dB with the array.** It is the lightest taper that keeps the
buried Survivor. The Survivor shares a Doppler column with the Vehicle and
its echo is 27.0 dB weaker. The detector discards a peak that far below a
stronger one on its row or column as a possible sidelobe artefact when the
gap exceeds the window's rejection level. Taylor 40 dB rejects from 28.9 dB
and keeps the Survivor, with 1.9 dB to spare (which is why burial loses it
from Δ ≈ 1 dB); Taylor 35 dB, Taylor 30 dB and Hann reject from 25.2, 20.3
and 21.5 dB and lose it. Chebyshev 60 dB keeps it too, at 1.9–2.4× the CRB
instead of 1.5–2.0× and with 20 m less range for 0.3 m² at 17 dBm. Taylor
30 dB also loses the Debris.

The Taylor 40 dB taper is therefore the default, and every sensing number in
this README uses it.

### Communications

The frame count adapts per point: 200–2,000 frames, 14,200 in total, until
every raw-BER interval is within 25 % of its value or the cap is reached. ± is
the frame-level 95 % confidence interval (*Statistics*). Raw BER is measured
on the coded bits, before decoding.

| Eb/No | Frames | Strong user, NOMA | Strong user, OMA | Weak user, NOMA | Weak user, OMA |
|---|---|---|---|---|---|
| 10 dB | 200 | 9.29e-2 ± 4 % | 4.27e-2 ± 5 % | 2.00e-1 ± 2 % | 2.69e-1 ± 2 % |
| 20 dB | 700 | 8.68e-4 ± 13 % | 2.02e-4 ± 25 % | 4.04e-2 ± 3 % | 5.92e-2 ± 3 % |
| 24 dB | 2,000 | 6.76e-5 ± 21 % | 1.30e-5 ± 51 % | 1.36e-2 ± 4 % | 2.00e-2 ± 3 % |
| 26 dB | 2,000 | 3.22e-5 ± 49 % | 9.68e-6 ± 85 % | 7.09e-3 ± 5 % | 1.04e-2 ± 5 % |
| 30 dB | 2,000 | 2.32e-6 ± 44 % | 3.17e-7 ± 123 % | 2.22e-3 ± 7 % | 3.23e-3 ± 7 % |

- **The exact analytic BER matches the simulation** (thin black lines on the
  BER panel; `analytic_ber.m`).
  - Where the BER is above 10⁻⁴, 48 of the 55 points (87 %) lie within their
    95 % interval of the exact curve, a little below the nominal 95 %. The
    deviations have a median of +0.7 % and range from −6 % to +29 %. The
    small positive bias is the 0.04 dB cost of estimating the channel from
    114 pilots rather than knowing it.
  - The analytic curves include the imperfect-SIC residual and SIC error
    propagation.
- **Below 10⁻⁴ the simulated BER is not reliable, and the exact curve is the
  reference.** That is the strong user above 24 dB.
  - There the bit errors come from rare deep fades of the Rician channel.
    2,000 frames sample them poorly, so the simulated values scatter from
    70 % below to 97 % above the exact curve.
  - Three of the nine points lie below their interval, because the sample
    spread of so skewed a quantity understates its uncertainty.
  - The coded block error rate and the exact outage below are the metrics
    for that region.
- **NOMA helps the weak user and costs the strong user.** With α = (0.2, 0.8)
  and QPSK for both, the superposed symbol is exactly uniform 16-QAM. At equal
  payload the comparison is between bit positions of one constellation
  (hierarchical modulation):
  - the weak user gets the robust sign bits, ≈1.5× lower BER than OMA;
  - the strong user gets the inner bits, ≈4.3× higher BER at 20 dB.

**Ergodic sum-rate, as simulated** (fixed α = 0.2 / 0.8, equal-split OMA):
- NOMA beats OMA over **10–22 dB**, peaking at **+10.1 % at 14 dB**
  (+0.02 % at 22 dB), and falls 21 % behind at 30 dB.
- At the **27 dBm operating point** the Rescue Team is at 29.6 dB on the
  axis and the Survivor 10 dB lower. There NOMA's sum-rate is **20 % below
  OMA's** (6.80 vs 8.52 bit/s/Hz).

**With all schemes optimised** (`noma_rate_study.m`):
- **NOMA:** the best power split.
- **RSMA:** the best common-stream power, private split and common-rate
  share.
- **OMA:** the best power and bandwidth split.
- All three allow time-sharing.

Rescue Team rate gain over OMA at a guaranteed Survivor rate of 1 bit/s/Hz,
the same for NOMA and RSMA. The rates are averaged over 20,000 fading
samples, so the 7 dBm column varies by about ±2 % between runs:

| SIC residual ξ | 7 dBm | 17 dBm | 27 dBm |
|---|---|---|---|
| 0 (perfect SIC) | +91.1 % | +14.1 % | +5.5 % |
| 0.001 | +89.3 % | +12.1 % | +1.9 % |
| 0.01 (simulated) | +74.8 % | +3.0 % | −0.2 % |
| 0.03 | +50.0 % | −1.2 % | −0.2 % |
| 0.1 | +1.7 % | −1.2 % | −0.2 % |

(At 0.5 bit/s/Hz the gains are smaller. At 2 bit/s/Hz they are larger at 17
and 27 dBm, and the target is infeasible at 7 dBm. `main_simulation` prints
all three.)

- **Most of the "20 % behind OMA" was the fixed power split, not NOMA.** With
  α optimised, NOMA at ξ = 0.01 ties the best OMA at 27 dBm (−0.2 %).
- **At 0.5 W, NOMA adds throughput only with near-perfect SIC:** +5.5 % with
  perfect SIC, +1.9 % at ξ = 0.001, nothing at ξ ≥ 0.01. Its throughput case is
  the weak-link regime: +75 % at 7 dBm even with ξ = 0.01.
- **RSMA adds nothing over NOMA here**: the regions coincide to 0.1 %. This
  is what theory predicts. A single-antenna downlink is a degraded broadcast
  channel, whose capacity region superposition coding with SIC already
  achieves. RSMA's published gains need multiple transmit antennas or
  imperfect channel knowledge at the transmitter. In this one-antenna
  setting, the question "why not RSMA?" is therefore answered by the
  theory.

### Coded links

Every frame carries a rate-1/2, K = 7 convolutional code, one 336-bit codeword
per user per OFDM symbol (0.98 information bits/data RE, or 0.525 bit/s/Hz of
the nominal bandwidth, per user in both schemes). The block
error rate (BLER) comes from decoding up to 600 frames per point: 7,100
decoded frames, 153,600 codewords per link at the high-SNR points. The outage
probability is exact.

| Eb/No | Rescue Team BLER, NOMA / OMA | outage NOMA / OMA | Survivor BLER, NOMA / OMA | outage NOMA / OMA |
|---|---|---|---|---|
| 10 dB | 1.1e-1 / 2.9e-2 | 3.0e-2 / 5.1e-3 | 8.6e-1 / 9.9e-1 | 6.1e-1 / 9.1e-1 |
| 16 dB | 9.9e-4 / 3.3e-4 | 4.8e-4 / 1.3e-4 | 2.1e-1 / 4.5e-1 | 1.0e-1 / 2.3e-1 |
| 20 dB | 2.0e-4 / 1.2e-4 | 5.9e-5 / 2.1e-5 | 5.3e-2 / 1.3e-1 | 2.8e-2 / 6.2e-2 |
| 24 dB | 3.9e-5 / 3.3e-5 | 1.2e-5 / 5.5e-6 | 1.7e-2 / 3.6e-2 | 9.0e-3 / 1.8e-2 |
| **29.6 dB (27 dBm)** | **0 / 0 in 153,600** | 2.2e-6 / 1.2e-6 | **3.8e-3 / 7.1e-3** | 2.2e-3 / 4.1e-3 |

- **NOMA makes the Survivor's link about 2.5 dB more reliable.** Its BLER
  reaches 10⁻¹ at 18.3 dB with NOMA and 20.7 dB with OMA (2.4 dB), and 10⁻²
  at 25.7 and 28.4 dB (2.7 dB); the link study's independent run gives
  2.2 dB at 10⁻¹. At the 27 dBm operating point NOMA nearly halves the
  Survivor's lost codewords (3.8×10⁻³ vs 7.1×10⁻³ here; 3.77×10⁻³ vs
  7.23×10⁻³, 48 % fewer, over ten independent seeds: see *Uncertainty of the
  NOMA advantage*).
- **The Rescue Team pays about 1.5 dB** (BLER 10⁻³ at 16.0 vs 14.5 dB). Around
  27 dBm neither scheme has a block error at 28 or 30 dB: 0 in 153,600
  codewords each. The 95 % upper bound is then 2.0×10⁻⁵ if codewords failed
  independently and 5.0×10⁻³ for whole frames (*Statistics*), against an
  exact outage of 2.2×10⁻⁶ / 1.2×10⁻⁶.
- **So NOMA's case at 0.5 W is Survivor reliability, not throughput.** With
  its power split optimised it matches OMA's sum-rate, and it cuts the
  Survivor's block errors, the link a search-and-rescue system can least
  afford to lose. The advantage survives LDPC coding, interleaving, OTFS,
  AFDM and multipath (link study).
- **With one codeword per symbol the code does not matter much.** It runs at
  1.6–2.2× the outage probability, about 2 dB from it, and LDPC gains only
  0.1–0.4 dB. Interleaving over the frame gains about 2.5 dB at 10⁻¹ and
  6–8 dB at 10⁻² (link study).

### Uncertainty of the NOMA advantage at 27 dBm (`headline_uncertainty`)

The comm run at the operating point (29.6 dB) was repeated with ten
independent seeds (101–110), 600 decoded frames each: 6,000 frames and
1,536,000 codewords per scheme and user. NOMA and OMA see the same fading and
noise in every frame, so the comparison is paired. Log in
`results/headline_uncertainty_log.txt`, data in
`results/headline_uncertainty*.mat`.

| | NOMA | OMA | NOMA / OMA |
|---|---|---|---|
| Survivor BLER, pooled | 3.77×10⁻³ (5,787 failed) | 7.23×10⁻³ (11,109 failed) | **0.521**, paired bootstrap 95 % CI [0.508, 0.533] |
| Survivor, per seed | 2.99–4.69×10⁻³ | 5.96–8.37×10⁻³ | 0.490–0.560; mean 0.520, 95 % t-interval [0.503, 0.537] |
| Rescue Team BLER, pooled | 7.8×10⁻⁶ (12 failed) | 5.2×10⁻⁶ (8 failed) | 1.5, CI [1.0, 2.3]: no significant difference |

- **NOMA cuts the Survivor's block errors by 48 %** (95 % CI 47–49 %). Every
  one of the ten seeds shows a cut of 44–51 %.
- **The advantage holds frame by frame.** NOMA had fewer Survivor block errors
  in 1,532 of the 6,000 frames and OMA in 2; the other 4,466 were equal. The
  paired difference is −3.47×10⁻³ (95 % CI −3.66 to −3.27×10⁻³).
- **The Rescue Team's cost is invisible at 0.5 W.** It pays about 1.5 dB in
  the waterfall region (*Coded links*). At 0.5 W both schemes sit near
  10⁻⁶–10⁻⁵ (exact outage 2.2×10⁻⁶ / 1.2×10⁻⁶), where 1.5 million codewords
  cannot separate them.
- **These are the numbers to quote.** The main sweep's 3.8×10⁻³ / 7.1×10⁻³ is
  interpolated between its 28 and 30 dB points. The values above are measured
  at 29.6 dB directly, with ten times the frames and independent seeds.

### Ground clutter in the range-Doppler mode (`clutter_study`, figure `x6GNOMA_ISAC_ClutterStudy.png`)

The three targets are stationary. Their Doppler comes only from the UAV's
motion, so each one shares its range, Doppler and direction with the ground
around it. Doppler cannot separate them from clutter; only a smaller
resolution cell can. This study, like the stationary-target and mission
studies below, uses survivor-sized targets on the surface, with no rubble
loss on the echo.

Signal-to-clutter ratio in each target's own range-Doppler-beam cell at
γ = −15 dB, one 1.6 ms frame. That γ is typical of rough ground at Ka band;
the SCR scales as 1/γ. Averages are over 10 clutter frames and the cells
around the target:

| Receiver | Survivor | Vehicle | Debris | Clutter-to-noise in the cell |
|---|---|---|---|---|
| 1 element (sector antenna) | −2.8 dB | +4.7 dB | −6.4 dB | 31–40 dB |
| 8 elements | +1.7 dB | +11.1 dB | −2.8 dB | 32–39 dB |
| 16 elements | +3.1 dB | +13.3 dB | −1.6 dB | 34–39 dB |
| 8 elements, 1024 symbols (6.6 ms) | +2.4 dB | +9.8 dB | −1.8 dB | 37–46 dB |

The CFAR needs 12.6–14.6 dB. In one frame the clutter in a target's cell
sits 31–46 dB above the receiver noise:
- **Array size:** going from 1 to 8 elements gains 4–6 dB, and doubling to
  16 elements another 1–2 dB.
- **Frame length:** a 4× longer frame changes the SCR by only −1.3 to
  +1.0 dB.

Detection over 40 frames per point. "On target" counts only detections
within 0.5 m and 1 m/s of the target, a third of a resolution cell, so a
clutter peak that happens to land in the 3 m / 3 m/s association gate does
not count:

| Receiver | Survivor P_d on target, γ = −30 / −25 / −20 / −15 / −10 dB | False targets per frame |
|---|---|---|
| 1 element, 2D CFAR | 0.98 / 0.68 / 0.18 / 0.13 / 0.05 | 3.9 – 7.7 |
| 8 elements, 2D CFAR | 1.00 / 1.00 / 0.68 / 0.30 / 0.13 | 12 – 25 |
| 8 elements, range-only CFAR | 0.98 / 0.40 / 0 / 0 / 0 | 0.23 – 3.2 |
| 16 elements, range-only CFAR | 1.00 / 0.63 / 0.03 / 0 / 0 | 0.65 – 8.4 |

- **The 2D CA-CFAR fires along the clutter ridge.** Its Doppler training
  cells reach past the ridge's edges and underestimate the clutter at its
  centre. It finds the Survivor more often, but among 12–25 false targets per
  frame with 8 elements.
- **The range-only CFAR** trains inside one Doppler bin, where the clutter is
  homogeneous. It has fewer false targets, and finds the Survivor only on
  smooth ground (γ ≤ −25 dB).
- **Even on-target detections are clutter-degraded.** At γ = −30 dB the
  median ground-position error is 40 cm with 16 elements and about 1 m with 8
  (range-only CFAR), against 4–5 cm for the same target focused over 0.2 s
  even on γ = −15 dB ground (*Stationary-target mode*).

In one frame, stationary targets on rough ground are clutter-limited, whatever
the CFAR. The stationary-target mode below is the fix.

### Stationary-target mode (`sar_study`, figure `x6GNOMA_ISAC_StationaryTargetMode.png`)

The mode integrates the same echoes coherently over 0.05–0.4 s of flight and
focuses them by backprojection onto a ground tile (24 m × 20 m) around each
candidate.
- **Why it works.** The synthetic aperture shrinks the cross-range cell to
  λR/(2vT·|sin(azimuth)|). For the Survivor that is ~30 m in one frame against
  0.49 m at 0.2 s, and the clutter sharing the target's cell shrinks with it.
- **What limits it.** Near the flight direction the cell stays wide: 2.2 m
  for the Debris at 7.6° azimuth. The study therefore also flies a
  side-looking pass, with the UAV moving across the sector instead of into
  it.
- **Statistics.** 40 independent intervals per case. The CFAR on the image is
  calibrated to 10⁻⁶ per pixel.
- **False alarms.** A detection counts inside a 1.5 m × 3 m gate around the
  target. Thresholds are cross-fitted: calibrated on the odd intervals'
  target-free images and applied to the even ones, then the other way round.
  There were no false alarms in 1.16 km² of target-free image (8-element
  beam, all four integration times, all six clutter levels, 40 intervals
  each).

8-element beam, γ = −15 dB (rough ground). SCR is target peak over mean
clutter; "position" is the median (RMS) ground-position error of the
detections:

| Pass | Target | Cross-range cell at 0.2 s | 0.1 s | 0.2 s | 0.4 s |
|---|---|---|---|---|---|
| Forward | Survivor | 0.49 m | 13.9 dB, P_d 0.50 | **16.7 dB, P_d 0.97, 5 cm (10 cm)** | 19.9 dB, P_d 1.00, 2 cm (3 cm) |
| Forward | Vehicle | 0.50 m | 20.9 dB, P_d 1.00 | 23.3 dB, P_d 1.00, 2 cm (8 cm) | 26.0 dB, P_d 1.00, 1 cm |
| Forward | Debris | 2.2 m | — (mainlobe wider than the tile) | 6.2 dB, P_d 0 | 8.8 dB, P_d 0.03 |
| Side-looking | Survivor | 0.24 m | 16.6 dB, P_d 0.97 | **19.9 dB, P_d 1.00, 4 cm (6 cm)** | — |
| Side-looking | Vehicle | 0.19 m | 24.7 dB, P_d 1.00 | 27.2 dB, P_d 1.00, 2 cm (3 cm) | — |
| Side-looking | Debris | 0.29 m | 12.3 dB, P_d 0.15 | **15.7 dB, P_d 0.88, 8 cm (14 cm)** | — |

(A 0.4 s side-looking cell is finer than the 0.15 m clutter-patch spacing of
the model, so it is not reported.)

- **The clutter problem is solved for the Survivor and the Vehicle.** At
  γ = −15 dB, 0.2 s of integration lifts the Survivor from 2 dB SCR in one
  frame to 17 dB on the forward pass and 20 dB side-looking. It is then
  detected in 39 of 40 intervals forward and in all 40 side-looking, and
  located to 4–5 cm median.
- **Clutter tolerance.** The Survivor stays detectable up to γ = −10 dB with
  0.4 s forward (P_d 0.95) or 0.2 s side-looking (P_d 0.88). The Vehicle
  holds up to −5 dB (0.2 s side-looking or 0.4 s forward).
- **Flight geometry matters as much as integration time.** Near the flight
  direction, forward-looking SAR resolves poorly: the small Debris gets only
  6–9 dB forward, and P_d is about 0 at γ = −15 dB. On a side-looking pass
  the same 0.2 s gives it 16 dB and P_d 0.88. Search patterns should fly
  across the area to be searched, not towards it.
- **The array is not what beats the clutter here.** A single element gives
  the same SCR (Survivor 16.7 dB for both): the synthetic aperture sets the
  cell. The array adds 7–10 dB of SNR, resolves left from right, and gives
  each candidate's direction for tiling.

### Autofocus (`sar_autofocus`, figure `x6GNOMA_ISAC_Autofocus.png`)

Residual path error after motion compensation defocuses the image. The
tolerance is about a millimetre over 0.2 s at λ = 10.7 mm. Autofocus
estimates the error from the image itself, from 64 sub-aperture images of
3.1 ms each (`cfg.sar_af_subap`). Results are for 0.2 s, the 8-element beam
and γ = −15 dB, 40 intervals per case. "Phase error" is what is left after
removing the constant and linear parts, which sharpness cannot see:

| Target, pass | Path error (RMS per axis) | Phase error: none → after autofocus | P_d: no autofocus → autofocus | Median position with autofocus |
|---|---|---|---|---|
| Survivor, forward | 1 mm | 0.50 → 0.41 rad | 0.93 → 0.90 | 28 cm |
| Survivor, forward | 3 mm | 1.50 → 0.60 rad | **0.45 → 0.82** | 84 cm |
| Survivor, forward | 10 mm | 4.38 → 1.24 rad | 0 → 0.12 | 87 cm |
| Survivor, side-looking | 3 mm | 1.58 → 0.16 rad | **0.75 → 1.00** | 50 cm |
| Survivor, side-looking | 10 mm | 5.58 → 1.70 rad | 0.05 → 0.78 | 187 cm |
| Vehicle, side-looking | 10 mm | 5.22 → 0.39 rad | **0.23 → 1.00** | 126 cm |
| Debris, side-looking | 3 mm | 1.47 → 1.66 rad | 0.20 → 0.38 | 59 cm |

- **Autofocus restores detection up to ~3 mm of path error for the Survivor
  and the Vehicle.** At 3 mm the residual phase falls to 0.06–0.60 rad, and
  the Survivor is detected in every interval side-looking (0.82 forward).
  It does not lock onto the 0.3 m² Debris (1.66 rad left, P_d 0.38).
- **It does not create false alarms.** The smooth order-6 correction does not
  sharpen speckle. At 1–3 mm, the thresholds calibrated on autofocused
  clutter-only tiles are within 1.9 dB of those for focused images. At 10 mm
  they rise by 3–4.3 dB for the Survivor and Vehicle tiles.
- **At 10 mm it helps strong targets.** The side-looking Vehicle goes from
  0.23 to 1.00 and the Survivor from 0.05 to 0.78 (0.95 at γ = −20 dB). On
  the forward pass it barely helps (Survivor 0.12).
- **The sub-aperture count is a trade-off.** Shorter sub-apertures follow a
  faster phase error, but each holds less of the target's energy, so its
  phase estimate is noisier. An earlier run with 32 sub-apertures (6.3 ms)
  instead of 64, compared on the same intervals with that run's 64, gave
  higher P_d for weak targets in strong clutter, for example:
  - Survivor forward, 3 mm: 0.95 instead of 0.83;
  - side-looking Debris, 3 mm: 0.78 instead of 0.40.

  It gave lower P_d at 10 mm (side-looking Vehicle 0.82 instead of 1.00). The
  project keeps 64 throughout (`sar_study`, `search_mission`,
  `strip_mission`, `rubble_study`), where cued autofocus on small windows
  (`strip_mission`) handles the weak targets. That comparison predates the
  final suite, which does not repeat the 32-sub-aperture run.
- **It cannot recover the position.** The linear part of the path error, a
  line-of-sight velocity error of a few cm/s, shifts the whole image in cross
  range, and sharpness is blind to it. With 3 mm of sway the median
  ground-position error is 0.4–0.9 m instead of 2–8 cm. Absolute position at
  the decimetre level needs velocity aiding better than ~1 cm/s, or known
  reference points in the scene.
- **It needs something to focus on.** At γ = −10 dB the Survivor no longer
  dominates its tile, and autofocus leaves 1.1–2.2 rad at 3 mm (P_d 0.03
  forward, 0.65 side-looking).

### Search mission (`search_mission`, figure `x6GNOMA_ISAC_SearchMission.png`)

A full search of a 400 m × 349 m debris field of rough ground:
- **Flight.** Four side-looking passes 87.2 m apart at 50 m altitude and
  15 m/s, 155 s of flight for 0.14 km².
- **Scene.** 8 survivors, 4 vehicles and 8 pieces of debris at random
  positions.
- **Navigation.** A 3D residual error of 3 mm RMS per axis.
- **Imaging.** Every target is imaged with full fidelity (0.2 s) at the
  moment the UAV passes abeam.

Six random missions (120 targets):

| | γ = −20 dB | γ = −15 dB | γ = −10 dB | Median position, γ = −15 dB |
|---|---|---|---|---|
| Survivors (48): ideal navigation | 1.00 | 1.00 | 0.98 | 4 cm |
| Survivors: 3 mm, no autofocus | 0.79 | 0.65 | 0.31 | 41 cm |
| Survivors: 3 mm, autofocus | **1.00** | **1.00** | **0.56** | 40 cm |
| Vehicles (24): ideal navigation | 1.00 | 1.00 | 1.00 | 3 cm |
| Vehicles: 3 mm, no autofocus → autofocus | 0.88 → 1.00 | 0.88 → 1.00 | 0.88 → 1.00 | 33 → 28 cm |
| Debris (48): ideal navigation | 1.00 | 0.94 | 0.06 | 8 cm |
| Debris: 3 mm, no autofocus → autofocus | 0.65 → 1.00 | 0.21 → 0.35 | 0.02 → 0.02 | 18 → 30 cm |

- **With autofocus, all 48 survivors in the six simulated missions were
  found** at γ = −15 dB despite 3 mm of sway, against 65 % without it. All 24
  vehicles were found at every clutter level. The targets lie on the surface;
  a buried survivor is a different case (*The Survivor buried deeper*).
  - These are observed outcomes on a finite set of targets, not detection
    guarantees.
  - For 48 of 48, the one-sided 95 % lower bound on the survivor detection
    probability is 94 % (exact binomial); for 24 of 24 vehicles it is 88 %.
  - Targets in one mission share its navigation error, so they are not
    fully independent trials, and the bounds are, if anything, optimistic.
- **Small debris is the limit**, 35 % at −15 dB: block autofocus does not
  lock onto a 0.3 m² target. Cued autofocus raises it to 85 %, and 96 % with
  overlapping passes (see *Whole-strip search*).
- **False alarms.** The missions' target-free imagery (0.031 km² per
  configuration and clutter level) holds one false alarm, with autofocus at
  γ = −15 dB, and none otherwise. A single event in so small an area is no
  rate estimate; searching the whole area with no cueing gives about 12 per
  km² (see *Whole-strip search*).
- **Localisation is set by navigation, not by the radar.** Survivors are
  placed to 4 cm with ideal navigation and to ~40 cm with 3 mm of sway, with
  or without autofocus (see *Autofocus*). Both are ample to guide a rescue
  team to a survivor.
- **Coverage is uniform.** The coverage map predicts 20.5–21.0 dB SCR over
  the whole area. Across each strip, the cross-range cell grows with range
  while the grazing angle, and with it the clutter reflectivity, falls. The
  two effects nearly cancel. The resolution-cell model runs 2.0 dB above the
  simulated tiles, and the map is corrected for that.
- **Search rate.** 0.054 km²/min at 15 m/s with one 87 m swath. A wider
  elevation beam, a faster or higher platform, or several UAVs scale it.

### Whole-strip search with overlapping passes (`strip_mission`, figure `x6GNOMA_ISAC_WholeStrip.png`)

The same six scenes and the same 3 mm sway as *Search mission*, with
nothing cued:
- **Imaging.** Every pass is imaged whole, as a mosaic of 20 m slices across
  the full 97 m swath.
- **Detection.** One CFAR runs over each pass. Every detection that is not
  within 1.5 m × 3 m of a target is a false alarm.
- **Area.** 0.83 km² of ground is searched in total, 0.138 km² per mission.
- **Coverage.** Single coverage is search_mission's four passes (155 s).
  Double coverage adds five passes in between, so every point is seen twice
  (nine passes, 325 s).
- **Autofocus, three ways.** On every 12 m block; gated (only blocks that
  already show a strong scatterer); and cued: every candidate of a
  9 dB prescreen is refocused in its own window and re-tested.
- **Fair comparison.** For double coverage, each look's threshold is set for
  half the false-alarm probability, so both coverages are compared at the
  same false-alarm rate per km² of ground.

P_d at γ = −20 / −15 / −10 dB, single → double coverage; median position
error at γ = −15 dB:

| Target, processing | Single coverage | Double coverage | Position, single → double |
|---|---|---|---|
| Survivors (48), ideal navigation | 1.00 / 1.00 / 0.98 | 1.00 / 1.00 / 1.00 | 5 → 4 cm |
| Survivors, 3 mm, no autofocus | 0.88 / 0.79 / 0.54 | 0.98 / 0.98 / 0.73 | 39 → 28 cm |
| Survivors, 3 mm, gated autofocus | 1.00 / 1.00 / 0.60 | 1.00 / 1.00 / 0.85 | 45 → 28 cm |
| Survivors, 3 mm, cued autofocus | **1.00 / 1.00 / 0.83** | **1.00 / 1.00 / 0.98** | 25 → 19 cm |
| Vehicles (24), 3 mm, gated autofocus | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 27 cm |
| Vehicles, 3 mm, cued autofocus | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 23 → 18 cm |
| Debris (48), ideal navigation | 1.00 / 0.96 / 0.15 | 1.00 / 1.00 / 0.23 | 8 → 7 cm |
| Debris, 3 mm, no autofocus | 0.88 / 0.54 / 0.04 | 0.98 / 0.65 / 0.04 | 40 → 33 cm |
| Debris, 3 mm, gated autofocus | 1.00 / 0.58 / 0.02 | 1.00 / 0.77 / 0.00 | 40 → 36 cm |
| Debris, 3 mm, cued autofocus | 1.00 / **0.85** / 0.04 | 1.00 / **0.96** / 0.04 | 31 → 20 cm |

False alarms over the 0.83 km² searched (single coverage at 10⁻⁶ per pixel /
double coverage at 2 × 5×10⁻⁷; the cued detector is set for the same rate per
km²), at γ = −20 / −15 / −10 dB:

| Processing | Single coverage | Double coverage |
|---|---|---|
| Ideal navigation | 6 / 6 / 5 | 11 / 11 / 11 |
| 3 mm, no autofocus | 11 / 11 / 10 | 10 / 9 / 8 |
| 3 mm, autofocus on every block | 35 / 13 / 6 | 63 / 20 / 10 |
| 3 mm, gated autofocus | 11 / 11 / 11 (13 per km²) | 11 / 10 / 10 (12 per km²) |
| **3 mm, cued autofocus** | **8 / 10 / 9** (12 per km²) | **7 / 6 / 7** (7 per km²) |

- **Cued autofocus brings small debris close to ideal navigation.** Debris
  is found 85 % of the time at γ = −15 dB, against 96 % with ideal
  navigation and 58 % with gated autofocus. With double coverage it reaches
  96 %. Survivors on γ = −10 dB ground rise from 60 % to 83 % (98 % with
  double coverage).
  - The 9 dB prescreen catches 96 % of the debris.
  - Refocusing lifts their median CFAR statistic from 13.0 to 15.8 dB
    (survivors 16.6 → 20.7 dB, vehicles 21.6 → 27.7 dB).
  - False alarms stay at the design rate: 10 in 0.83 km² at γ = −15 dB, two
    of them within 10 m of a target.
  - The price is a higher threshold: 14.0 dB against 12.7–13.4 dB for the
    single-stage detectors, because clutter candidates are refocused too.
    The prescreen passes 5,200 target-free candidates per km². Of all of
    them, over every pass, refocusing lifts 15 above 14 dB and one above
    15 dB.
- **Refocusing also nearly halves the position error.** Survivors are placed
  to 25 cm instead of 45 cm, and to 19 cm with double coverage. Removing the
  blur removes its share of the error; what is left is the linear phase,
  which no sharpness autofocus can see.
- **Nothing is lost by dropping the cue, and more is found.** Target by
  target on the same scenes (single coverage, γ = −15 dB, 3 mm), the whole
  strip with cued autofocus finds 113 of the 120 targets. The cued tiles of
  *Search mission* found 89.
  - With block autofocus the whole strip found 103 and with gated
    autofocus 100; with ideal navigation 118 against 117.
  - Without autofocus the strip finds more than the tiles (88 against 62).
    That is chance, not method: each target is imaged at a different moment
    of the same sway, and those moments happened to be milder (median phase
    error 1.27 rad for the survivors, against 1.64 rad).
- **Autofocus must be cued or gated, never run on every block.** Run on
  every block, it more than quadruples the false alarms at γ = −20 dB (35
  against 8 with cued autofocus).
  - The false alarms are not clutter alone: 19 of the 35 lie within 10 m of
    a target, against 2 of 8 with cued autofocus.
  - A target just outside a slice still appears in that slice's 64
    sub-aperture images, as a blob about 16 m wide that cancels only in the
    correctly phased sum. Autofocus on a block with nothing to focus on
    returns arbitrary phases (the phase error rises from 1.33 to 2.36 rad),
    so the blobs stop cancelling.
  - The leak grows with the target's strength over the clutter, hence the
    trend with γ.
  - Gating fixes it: a block keeps its autofocused image only if its
    navigation-only image already holds a pixel 13 dB above its row median.
    Gated autofocus is applied to 99 % of blocks holding a survivor and
    1.3 % of the target-free blocks.
  - Cued autofocus searches only smooth phases. Its false alarms show no
    trend with γ (8 / 10 / 9).
- **Block autofocus works on survivors and vehicles, not on debris.** In the
  blocks that hold them, the phase error falls from 1.27 to 0.16 rad
  (survivors, 92 % below π/4) and from 1.22 to 0.07 rad (vehicles). For
  debris it stays at 1.4 rad, because a 0.3 m² target does not dominate a
  24 m × 24 m autofocus window. Cued autofocus addresses that.
- **Overlapping passes add a second look.** With cued autofocus it lifts
  debris from 85 % to 96 % and survivors on γ = −10 dB ground from 83 % to
  98 %, at the same false-alarm rate per km².
  - At γ = −15 dB, all 48 survivors are found by both looks. Of the 46
    debris found, 32 are found by both and 14 by one.
  - The cost is flight time: 325 s instead of 155 s (0.026 instead of
    0.054 km²/min), with 21.8 m radius turns (a 46° bank at 15 m/s).
- **Coverage across the swath is uniform, as predicted.** The simulated SCR
  of a 1 m² target is 20.6 dB in the near half of the swath and 20.7 dB in
  the far half (240 looks). That confirms the calibrated coverage model of
  *Search mission* (20.5–21.0 dB). Per look with cued autofocus, P_d is
  1.00 / 1.00 for survivors (near / far half) and 0.85 / 0.83 for debris.
- **These numbers are for smooth clutter.** Over a spiky, K-distributed
  ground, survivors and vehicles are still found at γ = −15 dB, but debris
  falls to 42 % (next section).

### Spiky clutter: the same search over a K-distributed ground (`strip_mission(..., 'K')`, figure `x6GNOMA_ISAC_WholeStrip_K.png`)

The whole-strip results above assume smooth Rayleigh clutter. A debris field
is patchy and spiky, so the same six missions were flown again over a
K-distributed ground:
- **Texture.** A texture of shape ν = 2 (variance 0.5, typical of spiky land
  clutter at fine resolution), in patches about 3 m across.
- **Same mean clutter.** The mean reflectivity is unchanged: a 1 m² target
  still has 20.5–20.7 dB SCR.
- **Paired comparison.** Speckle, noise and sway are those of the Rayleigh
  run, so the two compare target by target.
- **False alarms held by calibration.** Thresholds are calibrated on the
  textured target-free imagery, as before. The texture therefore shows up as
  lost detections, not as extra false alarms.

P_d at γ = −20 / −15 / −10 dB, single coverage (double coverage in
brackets), 3 mm sway unless stated:

| Target, processing | Rayleigh clutter | K-distributed clutter (ν = 2) |
|---|---|---|
| Survivors (48), ideal navigation | 1.00 / 1.00 / 0.98 | 1.00 / 1.00 / 0.69 (1.00 / 1.00 / 0.73) |
| Survivors, cued autofocus | 1.00 / 1.00 / 0.83 | **1.00 / 0.98 / 0.42** (1.00 / 1.00 / 0.44) |
| Vehicles (24), cued autofocus | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 (1.00 / 1.00 / 1.00) |
| Debris (48), ideal navigation | 1.00 / 0.96 / 0.15 | 1.00 / 0.69 / 0.06 (1.00 / 0.75 / 0.08) |
| Debris, cued autofocus | 1.00 / 0.85 / 0.04 | **1.00 / 0.42 / 0.00** (1.00 / 0.50 / 0.02) |
| Debris, gated autofocus | 1.00 / 0.58 / 0.02 | 0.98 / 0.44 / 0.00 (1.00 / 0.48 / 0.00) |

| At γ = −15 dB | Rayleigh clutter | K-distributed clutter |
|---|---|---|
| Threshold, per pixel 10⁻⁶ (ideal / no autofocus / gated) | 12.7 / 12.8 / 12.8 dB | 15.1 / 15.2 / 15.3 dB |
| Threshold, cued autofocus | 14.0 dB | 16.3 dB |
| False alarms in 0.83 km², cued autofocus, single / double | 10 / 6 | 7 / 6 |
| False alarms, gated autofocus, γ = −20 dB, single | 11 | 22 |
| Prescreen candidates per km² (target-free) | 5,200 | 11,300 |
| Gated autofocus applied to target-free blocks | 1.3 % | 61 % |

- **Spiky clutter costs about 2.4 dB of threshold.** Holding the
  false-alarm rate needs thresholds 2.3–2.5 dB higher in every
  configuration. The CA-CFAR's training window (10.3 m × 2.7 m) spans
  several 3 m patches in range, so its noise estimate cannot follow the
  patch a pixel sits in.
- **Survivors and vehicles barely notice at γ = −15 dB.** Survivors are
  found 98 % of the time and vehicles 100 %: cued autofocus finds 47 of the
  48 survivors.
- **Small debris is where it hurts.** Detection falls from 85 % to 42 % (41
  to 20 of 48), and even ideal navigation only reaches 69 %.
  - The refocused debris' median statistic, 16.2 dB, sits just under the
    16.3 dB threshold.
  - A second look helps less than over smooth clutter: 50 % with double
    coverage. Both passes see the same rubble, so the texture is not
    averaged away.
- **At γ = −10 dB survivors fall to 42 % (44 % with double coverage)**, and
  to 69 % even with ideal navigation.
- **Cued autofocus stays clean; gated autofocus does not.** The 13 dB gate
  is reached by bright texture patches in 61 % of target-free blocks. Ghosts
  return: 22 false alarms at γ = −20 dB against 11 over smooth clutter. Cued
  autofocus keeps its false alarms at 7 / 7 / 6.
- **What would help.** 0.3 m² debris in rubble is limited by the clutter's
  statistics, not by navigation or processing. The ways out:
  - longer integration (0.4 s gives about 3 dB more SCR, *Stationary-target
    mode*);
  - a CFAR that models the texture, for example one that estimates ν
    locally;
  - features beyond amplitude that tell debris from rubble.

### Hardware impairments (`impairment_study`, figure `x6GNOMA_ISAC_ImpairmentStudy.png`)

Phase-noise levels below are the effective ones: `phase_noise.m` acts 3 dB
below the configured level (*Known issues*). Every case restarts from the same
seed, but only the PA cases draw the same random numbers as the ideal one;
the phase-noise, multipath and self-interference cases are independent
repetitions, so small differences between them and the ideal case are within
sampling noise.

Coded block error rate at Eb/No = 28 dB, 100 frames (25,600 codewords per
link). 0 means no errors in 25,600 codewords; the 95 % upper bound is then
1.2×10⁻⁴ if codewords fail independently and 3.0×10⁻² for whole frames
(*Statistics*):

| Case | NOMA Rescue | NOMA Survivor | OMA Rescue | OMA Survivor |
|---|---|---|---|---|
| Ideal | 0 | 6.45×10⁻³ | 0 | 1.15×10⁻² |
| PA, 8 dB back-off | 0 | 6.64×10⁻³ | 0 | 1.23×10⁻² |
| PA, 5 dB back-off | 0 | 7.46×10⁻³ | 0 | 1.45×10⁻² |
| Phase noise −103 / −93 dBc/Hz (UAV / UE, at 1 MHz; configured −100 / −90) | 1.56×10⁻³ | 5.47×10⁻³ | 1.56×10⁻⁴ | 1.30×10⁻² |
| Phase noise −98 / −88 dBc/Hz (configured −95 / −85) | 9.04×10⁻² | 1.50×10⁻² | 3.16×10⁻² | 6.14×10⁻² |
| Multipath, 10 ns | 0 | 6.25×10⁻⁴ | 0 | 2.27×10⁻³ |
| Multipath, 30 ns | 0 | 0 | 0 | 3.91×10⁻⁵ |
| Combined (PA 6 dB, −103/−93 dBc/Hz, 30 ns) | 3.59×10⁻³ | 7.81×10⁻⁵ | 5.08×10⁻⁴ | 4.26×10⁻³ |

- **Phase noise is the impairment that matters, and it hits NOMA's strong
  user hardest.** At −103/−93 dBc/Hz the Rescue Team's block error rate rises
  from 0 to 1.6×10⁻³ under NOMA, against 1.6×10⁻⁴ under OMA. Phase-noise
  leakage between subcarriers scales with the total received power, while
  after SIC the strong user decodes a layer holding only 20 % of it. A
  28 GHz UE oscillator of about −93 dBc/Hz (effective) or better is needed;
  −88 dBc/Hz breaks both schemes.
- **PA back-off down to 5 dB costs little** with QPSK layers and 16-QAM:
  the Survivor's block error rates rise by up to 26 % at 28 dB.
- **Multipath helps the coded links**: a codeword spans several fades
  across frequency. NOMA gains more than OMA because each NOMA user spans the
  whole band, while each OMA user has half of it.

Sensing at 27 dBm, 100 frames, 8 elements, Taylor window, buried Survivor
(range RMSE / CRB for Survivor, Vehicle, Debris; P_d = 1 unless stated):

| Case | Range RMSE / CRB | False targets / frame |
|---|---|---|
| Ideal | 1.5 / 1.9 / 1.7 | 0.20 |
| PA, 5 dB back-off | 1.7 / 2.0 / 1.9 | 0.21 |
| UAV phase noise −93 dBc/Hz (configured −90) | 1.6 / 2.0 / 1.5 | 0.23 |
| Self-interference, 60 dB isolation, cancelled | 1.6 / 1.7 / 1.8 | 0.28 |
| SI 60 dB + PA 6 dB, canceller on the digital waveform | P_d 0 / 0.99 / 0.04 | 0.12 |
| SI 60 dB + PA 6 dB, canceller on the PA output | 1.8 / 1.8 / 1.9 | 0.29 |
| SI 60 dB, no canceller | P_d 0 / 0.02 / 0 | 3.4 |
| SI 80 dB + PA 6 dB, canceller on the digital waveform | 4.6 / 5.3 / 5.6 (Survivor P_d 0.69, Debris 0.99) | 0.19 |
| Combined (PA 6 dB, −98 dBc/Hz, SI 60 dB, PA-output canceller) | 2.7 / 3.0 / 3.0 | 0.08 |

- **Self-interference is the sensing impairment that matters.** At 60 dB
  isolation it sits ~40 dB above the noise per sample, and uncancelled it
  blinds the radar.
- **In these tests the canceller works only if it references what was
  actually transmitted.** The PA distortion is invisible to a canceller that uses the
  digital waveform. With a 6 dB back-off the residual loses the Survivor at
  60 dB isolation, and at 80 dB it still costs about 3× in RMSE and drops
  the buried Survivor's P_d to 0.69. An observation receiver on the PA
  output restores clutter-free performance.
- **Phase noise barely matters to the radar**, because transmitter and
  receiver share one oscillator over a sub-2 µs round trip.

### Code, interleaving and waveform (`link_study`, figure `x6GNOMA_ISAC_LinkStudy.png`)

Eb/No for a Survivor block error rate of 10⁻¹ and 10⁻², NOMA / OMA (80 frames,
20,480 codewords per point, Eb/No 10–31 dB in 3 dB steps, log-linear
interpolation; "≤" where the next point has no errors):

| Configuration | Flat, 10⁻¹ | Flat, 10⁻² | 30 ns, 10⁻¹ | 30 ns, 10⁻² |
|---|---|---|---|---|
| Convolutional, OFDM, one codeword per symbol (main results) | 18.9 / 21.0 | 25.4 / 28.2 | 16.8 / 19.6 | 19.9 / 22.8 |
| Convolutional, OFDM, frame interleaving | 16.4 / 18.8 | 19.1 / 20.6 | 16.0 / 18.1 | 17.6 / 19.9 |
| Convolutional, OTFS (LMMSE) | 16.9 / 19.7 | 19.2 / ≤ 25 | 16.4 / 19.2 | 18.5 / 20.7 |
| Convolutional, AFDM (LMMSE) | 18.4 / 21.0 | 25.0 / 27.2 | 17.3 / 20.4 | 20.5 / 24.0 |
| LDPC, OFDM, one codeword per symbol | 18.5 / 20.9 | 25.0 / 27.9 | — | — |
| LDPC, OFDM, frame interleaving | **16.1** / 18.3 | 18.1 / ≤ 22 | **15.1** / 17.5 | ≤ 19 / ≤ 22 |
| LDPC, OTFS (LMMSE) | 16.4 / 19.4 | 17.9 / 21.6 | — | — |
| Convolutional, OTFS, iterative (6 VAMP iterations) | 16.5 / 19.3 | 20.0 / ≤ 25 | 16.2 / 18.6 | 18.0 / 20.2 |
| Convolutional, AFDM, iterative | — | — | 17.1 / 20.2 | 20.5 / 23.5 |
| LDPC, OTFS, iterative | **16.1** / 18.8 | 19.2 / ≤ 25 | — | — |

**How far 80 frames resolve.** A codeword spread over the frame fails when
the whole frame fades, and then most of the frame's 256 codewords fail with
it. One such frame alone is a block error rate of 1.25×10⁻². The 10⁻¹
columns are therefore well resolved for every configuration. The 10⁻²
columns of the frame-spread configurations rest on a few frames, so they are
indicative to about ±1 dB. The one-codeword-per-symbol rows fail symbol by
symbol, and the main run resolves them with 600 frames (*Coded links*).

- **Diversity, not the code, sets reliability.** A codeword confined to one
  OFDM symbol sees one fade and follows the outage curve whatever the code:
  LDPC gains 0.1–0.4 dB there.
- **Spreading a codeword over the frame gains about 2.5 dB at 10⁻¹ and 6–8 dB
  at 10⁻²** (convolutional code, flat fading).
  - Across the 1.6 ms frame (about five coherence times of the Jakes
    fading) the codeword averages over the fades, but not over all of them.
  - The line-of-sight component turns at its own Doppler, 1.14 kHz for the
    Survivor. Scattered paths at nearly the same Doppler, inside the
    ±1.40 kHz Jakes spectrum, can stay in destructive phase with it for most
    of a frame. Such frames fade as a whole.
  - So the gain is real but bounded. With the convolutional code,
    frame-interleaved OFDM still loses 1.5×10⁻⁴ of its codewords at 22 dB,
    and none of 20,480 from 25 dB up; with LDPC it has none from 22 dB up.
  - The cost is latency: a codeword spans the 1.6 ms frame instead of one
    6.4 µs symbol.
- **OTFS gets about the same diversity as interleaved OFDM.**
  - *With linear detection* OTFS is 0.5–0.9 dB behind interleaved OFDM at
    10⁻¹ (flat fading). Every symbol sees the frame's average MMSE-SINR,
    which is worse than the average capacity that bit-interleaved coded OFDM
    exploits at rate 1/2.
  - *Six VAMP iterations* gain NOMA 0.2–0.4 dB and OMA 0.4–0.6 dB at 10⁻¹.
    The detector removes part of the linear loss, not the frame-level fades.
    At 10⁻² the differences (−1.3 to +0.5 dB) are inside the resolution
    above.
  - At 10⁻², where frame fades dominate, OTFS and interleaved OFDM are
    within about 1 dB of each other, inside the resolution above.
  - OTFS's Doppler robustness buys nothing here, because the 1.4 kHz Doppler
    is 0.7 % of the subcarrier spacing.
- **AFDM matches OFDM in flat fading, as theory says it must.** The channel
  is a scalar within a symbol, so the chirp spreading cancels; the crossings
  at 10⁻¹ agree to 0.5 dB (NOMA) and 0.0 dB (OMA). With 30 ns delay spread
  it is 0.5–0.8 dB behind coded OFDM at 10⁻¹, for the same linear-detection
  reason. The iterative detector gains 0.2 dB (NOMA and OMA).
- **NOMA's Survivor advantage holds in every configuration**: 2.1–3.1 dB over
  OMA at 10⁻¹, at the same payload.

Sensing with each waveform's transmitted signal (60 frames, 27 dBm, same
processor, Taylor window, buried Survivor):
- **Range RMSE / CRB:** 1.4 / 2.0 / 1.6 (OFDM), 1.7 / 2.0 / 1.6 (OTFS) and
  1.6 / 1.8 / 1.3 (AFDM).
- **P_d and false targets:** P_d = 1 for all three, with 0.12–0.22 false
  targets per frame.
- **Dynamic range:** OTFS and AFDM symbols are not constant-modulus on the
  subcarriers. That raises the matched filter's data-dependent floor from
  −51.4 to −49.0 dB, which is invisible at these SNRs but would limit the
  dynamic range between strong and weak targets.

### Several UAV antennas and imperfect CSIT (`rsma_miso_study`, figure `x6GNOMA_ISAC_RSMA_MISO.png`)

With one transmit antenna and perfect channel knowledge the optimised RSMA
and NOMA rates nearly coincide (rate study above). Rate splitting was designed for two other cases:
several antennas, where the users can also be separated in space, and
imperfect channel knowledge at the transmitter (CSIT), where that separation
leaks. `rsma_miso_study` adds both. The setup:
- **UAV:** a half-wavelength array of 1, 2 or 4 elements at the UAV.
- **Users:** the two users 10° or 45° apart, Rician channels (K = 10 / 5 dB).
- **CSIT:** precoders designed on a channel estimate with error variance
  ε² = 0 or 0.1 (−10 dB). Rates are computed on the true channel.
- **Power:** 7, 17 and 27 dBm.
- **Schemes:** OMA (bandwidth and power optimised, a matched beam per user),
  SDMA (two private streams on regularised zero-forcing beams, the best of a
  family from ZF to matched filtering), NOMA (the Survivor's message on a
  common max-min beam, decoded by both) and RSMA (a common stream plus two
  private ones). SDMA and NOMA are special cases of this RSMA.

Max-min (equal) rate in bit/s/Hz, 4 antennas, perfect CSIT
(OMA / SDMA / NOMA / RSMA):

| Users apart | 7 dBm | 17 dBm | 27 dBm |
|---|---|---|---|
| 10° | 1.84 / 1.91 / **2.20 / 2.20** | 3.52 / **4.51** / 3.68 / **4.51** | 5.23 / **7.69** / 5.13 / **7.69** |
| 45° | 1.84 / **2.40** / 2.04 / **2.40** | 3.52 / **5.38** / 3.48 / **5.38** | 5.23 / **8.67** / 5.00 / **8.67** |

- **One antenna reproduces the rate study.** OMA 4.08, NOMA = RSMA 4.07
  bit/s/Hz at 27 dBm, the −0.2 % of `noma_rate_study`.
- **With several antennas, separating the users in space wins.** At 27 dBm
  SDMA gives 50 % (10° apart) to 73 % (45° apart) more max-min rate than
  NOMA. NOMA keeps the lead only when the users are close and the SNR is low:
  +15 % over SDMA at 7 dBm, 10° apart.
- **RSMA is the upper envelope, not more.** It matches whichever of NOMA and
  SDMA is better in every case. Its largest gain over the best other scheme is
  +5.3 % max-min (4 antennas, 10° apart, ε² = 0.1, 17 dBm: 3.79 against SDMA
  3.51 and NOMA 3.60), and it never gains sum rate.
- **Imperfect CSIT removes most of the spatial gain at high SNR.** With
  ε² = 0.1 every scheme is interference-limited at 27 dBm: 5.1–5.6 bit/s/Hz
  with 4 antennas, against 7.7–8.7 with perfect CSIT.

So "RSMA beats NOMA" holds for a multi-antenna UAV, but mostly because RSMA
contains SDMA. Against the best of the simpler schemes it adds at most 5 %
here.

### 3GPP RMa/UMa channels and datasheet hardware (`a2g_channel_study`, figure `x6GNOMA_ISAC_ChannelHardware.png`)

The simulation's links are free-space line of sight with generic radio
values. `a2g_channel_study` replaces both.

- **Channels (3GPP TR 38.901 V16.1.0, 28 GHz).** The UAV is treated as a 50 m
  transmitter and the terminals sit at 1.5 m.
  - *RMa* (rural macro) is the one 38.901 scenario valid for a 50 m
    transmitter at 28 GHz. It uses the LoS probability exp(−(d−10)/1000),
    the LoS/NLoS path loss of Table 7.4.1-1 (5 m buildings, 20 m streets),
    shadowing of 4 / 8 dB, and a LoS K-factor of N(7, 4) dB.
  - *UMa* (urban macro) uses its LoS probability, path loss, 4 / 6 dB
    shadowing and a K-factor of N(9, 3.5) dB. Its LoS probability belongs to
    a 25 m mast, so for a 50 m UAV it is a pessimistic urban case.
- **Hardware (EIRP; radar receive gain; noise figure).**
  - *Generic*, the simulation: 42.2 dBm; 21.2 dBi; 7 dB.
  - *Sivers EVK02001*, a 28 GHz evaluation kit with 16 + 16 elements: 32 dBm;
    14 dBi; 6 dB, with a 20° beam steerable ±45° (arXiv:2409.11480).
  - *A 64-element 28 GHz array* (Kibaroglu et al., IEEE TMTT 2018): 52 dBm
    saturated EIRP, from the paper. Its 23 dBi receive gain and 6 dB noise
    figure are assumed (64 patches of about 5 dBi), not from the source.
- **Method.**
  - *Comms:* outage at 27 dBm by Monte Carlo (200,000 draws) over the LoS
    state, shadowing, K-factor and fading. The Survivor keeps its 8.15 dB
    penetration loss.
  - *Radar:* P_d against range, from the main sweep's P_d against echo SNR.
    That curve is pooled over all ranges, powers and RCS values and fitted
    by a logistic in dB (rms misfit 0.020). Each case then shifts the SNR,
    averaged over two-way shadowing.

| Survivor outage at 27 dBm, NOMA / OMA | generic | Sivers EVK02001 | 64-element |
|---|---|---|---|
| Free-space LoS (the simulation) | 0.0023 / 0.0042 | 0.034 / 0.075 | 0.0002 / 0.0004 |
| 3GPP RMa (P_LoS 0.90) | 0.018 / 0.027 | 0.11 / 0.19 | 0.0028 / 0.0047 |
| 3GPP UMa, pessimistic urban case (P_LoS 0.30) | 0.48 / 0.56 | 0.69 / 0.72 | 0.16 / 0.23 |

| Range with P_d ≥ 0.9 at 27 dBm, given LoS (0.3 / 1 m²) | generic | Sivers | 64-element |
|---|---|---|---|
| Free space | 360 / 500 m | 140 / 180 m | ≥ 560 / ≥ 560 m |
| 3GPP RMa | 200 / 280 m | 80 / 100 m | 420 / 540 m |
| 3GPP UMa | 220 / 280 m | 80 / 120 m | 440 / ≥ 560 m |

- **Blockage and shadowing, not path loss, are what change.** In line of
  sight the 3GPP path loss is within 1.5 dB of free space at these
  distances. The shadowing (two-way, 8 dB rms for the radar) costs 39–44 %
  of the detection range.
- **The rural channel costs the Survivor link an order of magnitude** in
  outage: 0.0023 to 0.018 (NOMA). The pessimistic UMa case breaks it: 48 % outage,
  because 70 % of the Survivor's positions are out of line of sight. NOMA
  stays ahead of OMA in every case.
- **A blocked target is lost at 28 GHz.** In the search swath, 89 % of
  targets are visible under RMa and 27 % under UMa. A second
  look from the overlapping pass raises these to 99 % and 47 %, if the two
  looks are blocked independently.
- **The hardware swings the radar by 29 dB.** The Sivers kit is 16.4 dB
  below the simulated radio, and the 64-element array 12.6 dB above it. With
  the Sivers kit the 1 m² moving-target range falls from 500 m to 180 m, and
  its Survivor outage rises 15-fold. The stationary-target mode is
  clutter-limited, with receiver noise 35–45 dB below the clutter, so even
  the Sivers kit leaves the noise ≥ 19 dB below it.

### Small debris in rubble, terrain and absolute position (`rubble_study`, figure `x6GNOMA_ISAC_Rubble.png`)

The setup reproduces the spiky-clutter search. There are 120 whole-swath
slices of K-distributed clutter (ν = 2, 3 m patches) at γ = −15 dB, with
3 mm of sway, and each holds two pieces of debris (0.3 m²) and two survivors
(1 m²). That gives 240 of each per configuration. Thresholds are set for
10 false alarms per km² on target-free images (two-fold).

Debris P_d (240 pieces), no discrete scatterers:

| CFAR | 0.2 s, ideal navigation | 0.2 s, 3 mm, cued AF | 0.4 s, ideal navigation | 0.4 s, 3 mm, cued AF |
|---|---|---|---|---|
| CA, mission window | 0.67 | 0.40 | 0.97 | 0.58 |
| CA, texture-scale window | 0.74 | **0.50** | 1.00 | 0.58 |
| CA + variability index | 0.71 | 0.37 | 0.97 | 0.58 |
| Oracle texture (bound) | 0.77 | 0.61 | 0.95 | 0.72 |

Survivors: 0.93–1.00 in every configuration.

- **The baseline reproduces the mission:** 67 % with ideal navigation and
  40 % with cued autofocus, against 69 % and 42 % in the K-clutter
  whole-strip search.
- **0.4 s integration is the biggest lever.** With ideal navigation, debris
  detection goes from 67 to 97 %: twice the integration halves the
  cross-range cell and the clutter in it, about 3 dB (the side-looking
  Debris tile of *Stationary-target mode* gains 3.1 dB of SCR). With 3 mm of
  sway and cued autofocus it goes from 40 to 58 %.
- **With sway, autofocus is the limit.** Cued autofocus also sharpens
  target-free candidates, so it raises the threshold above that of ideal
  navigation: by 1.6 dB at 0.2 s (16.6 against 15.0 dB) and 0.8 dB at 0.4 s
  (16.3 against 15.5 dB). The refocused debris' median statistic is 15.7 dB
  at 0.2 s, below its threshold, and 16.9 dB at 0.4 s, just above it.

  An earlier test, before the final suite, raised the polynomial order from
  6 to 12 on four debris. It gained 0.6 dB on the debris but 0.7 dB on the
  target-free tail, so it gives nothing net.
- **A texture-scale CFAR window helps at 0.2 s; a texture-adaptive threshold
  does not.**
  - *Small window:* shrinking the window until its reference cells lie
    within one texture correlation length lifts debris from 40 to 50 %
    (cued AF) and from 67 to 74 % (ideal navigation).
  - *VI-adaptive threshold:* conditioning the threshold on the training
    cells' variability index changes little (−3 to +4 points).
  - *Oracle:* knowing the texture exactly would give 61 % at 0.2 s and 72 %
    at 0.4 s. That is what a better texture estimate could still add.
- **Discrete strong scatterers dominate.** The study uses 934 per km² with
  log-normal RCS (median −10 dBsm, σ 6 dB), so 21 % are stronger than the
  debris.
  - *At the clutter threshold* 190–240 of them per km² are detected (CA,
    cued AF), 19–24 times the false-alarm budget, while debris P_d is
    unchanged.
  - *Holding 10 false alarms per km²* needs a threshold above nearly every
    scatterer (28–35 dB for the CA and oracle detectors). That loses all the
    debris (P_d ≤ 0.01) and almost every survivor (P_d ≤ 0.03).
  - *Amplitude alone cannot tell* a 0.3 m² piece of debris from a 0.3 m²
    piece of metal. The confuser count scales with the assumed density and
    with the share of scatterers stronger than the target.

Targets on rubble heaps, imaged on flat ground (UAV at 50 m):

| Height | 1 m | 2 m | 3 m | 5 m |
|---|---|---|---|---|
| Ground-range shift at 92 / 125 / 159 m | −0.54 / −0.40 / −0.31 m | −1.08 / −0.78 / −0.62 m | −1.60 / −1.17 / −0.92 m | −2.63 / −1.91 / −1.50 m |

- **Elevated targets shift toward the track (layover); they do not
  defocus.** The shift matches y_img = √(y² − 2Hh + h²) to 1 cm at every
  point. The peak is up to 0.35 dB higher, because the target is closer. For a
  straight track the range history depends only on the closest-approach
  range, so the target stays focused.
- **The gate breaks first.** The shift exceeds the 1.5 m association gate
  from 3 m at near range and 5 m at mid range; at far range 5 m just
  reaches it. The target is then still
  detected but reported in the wrong place. Imaging on the true height (a
  terrain model) removes the shift exactly. Shadowing behind heaps is the
  blockage of the 3GPP section above.

Median position error, survivors / debris:

| | 0.2 s | 0.4 s |
|---|---|---|
| Ideal navigation | 9 / 12 cm | 9 / 11 cm |
| 3 mm sway, cued autofocus | 25 / 27 cm | 19 / 21 cm |
| + exact velocity aiding | 7 / 9 cm | 13 / 15 cm |
| + velocity aiding, σ_v 0.5 / 1 / 2 / 5 cm/s per axis | 8 / 10 / 14 / 28 cm (survivors) | 12 / 14 / 17 / 28 cm (survivors) |
| Reference reflector at mid-swath, instead of aiding | 7 / 10 cm | 12 / 16 cm |

- **Velocity aiding to 1 cm/s gives decimetre positions:** survivors at
  10 cm, against 25 cm with autofocus alone. At 5 cm/s aiding is no better
  than autofocus alone.
- **A reference reflector does as well as exact aiding,** but it is needed
  in every 20 m slice, i.e. every 1.3 s of flight.
- **At 0.4 s even exact aiding leaves 13–15 cm,** because the autofocus's
  higher-order residual remains.

### The Survivor buried deeper (`buried_survivor_study`, figure `x6GNOMA_ISAC_BuriedSurvivor.png`)

MATLAB R2026b, final suite of 15–16 Oct 2026, 117 min (sharing the machine with
other studies). Log in `results/buried_survivor_study_log.txt`, data in
`results/buried_survivor_study.mat`.

**Why this study.** At the cited 27 dBm operating point NOMA's sum-rate is 20 %
below OMA's and its optimised gain is about zero, because the Survivor's link is
still fairly strong (20.9 dB). NOMA's advantage grows as the two users' channels
draw apart, so this study weakens the Survivor's link and leaves everything else
where it is. The operating point is **not** moved to favour NOMA: the 27 dBm
P_max, the positions, the sector beam, the Rescue Team's link, the power split
(α = 0.2 / 0.8) and the SIC residual (ξ = 0.01) are all unchanged.

**Why rubble and not distance.** The 15° sector beam from 50 m altitude only
covers slant ranges of 96–176 m. A Survivor moved much farther leaves the beam,
and the result would then measure the beam roll-off model rather than distance.
An extra rubble loss Δ needs no change of geometry. Δ is an additional
attenuation in dB, not a rubble thickness: the model does not map dB to
material or depth.

**Model.**
- *Comm:* the Survivor's penalty becomes 10 + Δ dB. The baseline 10 dB is 1.85 dB
  of distance plus 8.15 dB of rubble, so Δ is rubble on top of that. Δ = 0 is the
  baseline exactly. Every comm path reads the penalty through
  `link_noise_power`, so the simulation, the exact BER, the exact outage and the
  rate regions all move together.
- *Radar:* the wave crosses the rubble twice. The Survivor's echo carries the
  baseline rubble twice (2 × 8.15 = 16.3 dB, `echo_loss_dB`) plus 2Δ: an
  effective RCS of 1 m² × 10^(−(16.3 + 2Δ)/10).
- Exact BER, outage, optimised rates and sensing (200 single 1.64 ms frames per
  Δ, full scene and Survivor alone, no clutter, calibrated CFAR) on a 1 dB grid
  of Δ. Simulated coded BLER, raw BER and sum-rate at Δ = 0, 5, 10, 15 and
  20 dB, each restarted from the same seeds.

**Check against the baseline (Δ = 0).**
- Raw BER is 2.34e-3 / 3.42e-3 (NOMA / OMA), against 2.5e-3 / 3.7e-3 in the
  main run.
- Sum-rate is 6.80 / 8.53, against 6.80 / 8.52.
- Outage is 2.19e-3 / 4.10e-3, identical.
- The Survivor's range RMSE is 4.96 cm, against 4.89 cm, and the calibrated
  CFAR alpha (12.60 dB) is identical.
- Coded BLER is 3.35e-3 / 6.53e-3 here, against 3.8e-3 / 7.1e-3. The main
  run's figure is interpolated between its 28 and 30 dB points, while this
  study measures at 29.6 dB directly with different random draws. The
  NOMA/OMA ratio, about 0.5, is the same in both.

**Results at 27 dBm.**

| Δ | Survivor SNR | Coded BLER, NOMA / OMA | Sum-rate, NOMA / OMA | Radar P_d, full scene (Survivor alone) |
|---|---|---|---|---|
| 0 dB | 20.9 dB | 3.35e-3 / 6.53e-3 | 6.80 / 8.53 | 1.00 (1.00), range 4.96 cm |
| 5 dB | 15.9 dB | 1.33e-2 / 2.69e-2 | 6.68 / 7.72 | **0.00 (0.68)** |
| 10 dB | 10.9 dB | 6.00e-2 / 1.41e-1 | 6.40 / 6.95 | 0.00 (0.00) |
| 15 dB | 5.9 dB | 3.14e-1 / 6.12e-1 | 5.93 / 6.26 | 0.00 (0.00) |
| 20 dB | 0.9 dB | 8.85e-1 / 9.93e-1 | 5.38 / 5.73 | 0.00 (0.00) |

Radar P_d on the 1 dB grid, full scene / Survivor alone: 1.00 / 1.00 at Δ = 0,
0.36 / 1.00 at 1 dB, 0 / 1.00 at 2–3 dB, 0 / 0.945 at 4 dB, 0 / 0.68 at 5 dB,
0 / 0.29 at 6 dB, 0 / 0.09 at 7 dB, 0 / 0.03 at 8 dB and 0 / 0 from 9 dB.

Optimised NOMA against optimised OMA, Rescue Team rate gain at a guaranteed
Survivor rate R₂ (exact, no Monte Carlo noise):

| Δ | Survivor SNR | R₂ = 0.5, ξ = 0.01 | R₂ = 1, ξ = 0.01 | R₂ = 2, ξ = 0.01 | R₂ = 1, perfect SIC |
|---|---|---|---|---|---|
| 0 dB | 20.9 dB | −0.1 % | −0.2 % | −0.4 % | +5.5 % |
| 9 dB | 11.9 dB | −0.4 % | −0.5 % | +0.6 % | +17.1 % |
| 10 dB | 10.9 dB | −0.3 % | −0.3 % | +2.3 % | +19.4 % |
| 12 dB | 8.9 dB | −0.3 % | +0.3 % | +8.9 % | +25.4 % |
| 14 dB | 6.9 dB | −0.3 % | +1.2 % | +33.6 % | +34.4 % |
| 15 dB | 5.9 dB | −0.4 % | +1.9 % | +79.5 % | +40.8 % |
| 17 dB | 3.9 dB | −0.7 % | +5.3 % | infeasible | +62.2 % |
| 18 dB | 2.9 dB | −0.9 % | +9.8 % | infeasible | +82.4 % |
| 20 dB | 0.9 dB | −1.5 % | +57.2 % | infeasible | +228.8 % |

(Every 1 dB step from 0 to 20 dB is in the log; the rows above include the
first positive gain and the first gain of at least 5 % for each R₂.)

**What it shows.**
- **NOMA roughly halves the Survivor's block errors at every Δ until both
  fail.** The NOMA/OMA BLER ratio is 0.51, 0.49, 0.43 and 0.51 for Δ = 0–15 dB.
  At Δ = 10 dB, OMA loses 14 % of the Survivor's blocks and NOMA 6.0 %. By
  Δ = 20 dB both lose almost every block (0.89 / 0.99). This is the most robust
  finding: it holds at the cited operating point and grows in absolute terms as
  the Survivor is buried.
- **On sum-rate, OMA still wins at every Δ, but the gap closes**, from 20 % at
  Δ = 0 to 6 % at Δ = 20 dB. With the fixed split, NOMA never overtakes.
- **With both schemes optimised and realistic SIC (ξ = 0.01), NOMA's rate gain
  depends on the rate guaranteed to the Survivor.** Counting a gain of at least
  5 % as meaningful:
  - *R₂ = 0.5 bit/s/Hz:* never; the gain is −0.1 to −1.5 % at every Δ. OMA
    can give a low-rate Survivor a small slice of band at almost no cost to
    the Rescue Team.
  - *R₂ = 1 bit/s/Hz:* positive from Δ = 12 dB (+0.3 %), at least 5 % from
    Δ = 17 dB, and +57 % at 20 dB.
  - *R₂ = 2 bit/s/Hz:* positive from Δ = 9 dB (+0.6 %), at least 5 % from
    Δ = 12 dB, and +80 % at 15 dB. Beyond 15 dB that rate is unreachable.
  - *Perfect SIC:* positive at every Δ (+5.5 % at Δ = 0 for R₂ = 1), so the
    SIC residual decides most of the gain.
- **In single 1.64 ms frames without clutter, the radar loses the Survivor
  before the rate gain appears, at every R₂.**
  - The echo starts 16.3 dB down, the baseline rubble crossed twice: at Δ = 0
    its integrated SNR is 26.3 dB and it lies 27.0 dB below the Vehicle's.
  - In the full scene the Survivor is lost from Δ ≈ 1.0 dB (0.96 dB), rejected
    by the detector's sidelobe-artefact rule (below): P_d 0.36 at 1 dB and 0
    from 2 dB.
  - Alone, its detection fades from Δ = 4 dB and passes P_d = 0.5 near
    Δ = 5.5 dB, an integrated SNR of about 15 dB against the 12.6 dB CFAR
    threshold factor; it is 0 from 9 dB.
  - Both rate-gain onsets, Δ = 12 dB at R₂ = 2 and 17 dB at R₂ = 1, lie
    beyond both limits, while the link still delivers 94 % of its blocks at
    10 dB.
  - The tension is the same as with transmit power: the conditions that
    favour NOMA's rates are those that weaken the sensing.
  - Scope: single frames without clutter and this detector. The 0.2 s focused
    mode integrates over a hundred times longer and was not evaluated on the
    buried Survivor (its tile simulator models surface targets only, *Known
    issues*), so the ordering is not established for focused integration.

**Rejection next to the Vehicle (a detector limitation, not noise).** At
Δ = 2 dB the Survivor's integrated SNR is 22.3 dB, about 10 dB above the CFAR
threshold, and alone it is detected in every frame. In the full scene it is
never detected. Phase IV discards any peak on a stronger peak's range row or
Doppler column that is more than `sidelobe_reject_dB` (28.9 dB) below it, as a
possible window-sidelobe artefact, and it does so in **every beam**. The
Survivor and the Vehicle are both static ground points seen from the same
moving UAV, so their radial velocities nearly coincide (12.25 and 12.12 m/s).
The buried Survivor starts 27.0 dB below the Vehicle (26.3 against 53.3 dB
integrated), so it is discarded once 2Δ uses up the 1.9 dB margin, from
Δ ≈ 0.96 dB (26.3 − 2Δ < 53.3 − 28.9). The two are in different beams
(u = +0.37 and −0.35), where the array's 30 dB taper would push a real Vehicle
artefact a further ~30 dB down. A beam-aware rule might therefore recover part
of the full-scene loss, provided it keeps the false-alarm budget; it cannot go
beyond the noise limit near Δ = 5.5 dB. That change would affect every sensing
result in the project, so it has not been made.

### Summary of results

| Metric | Result |
|---|---|
| Buried Survivor range RMSE at 27 dBm | 4.89 cm (CRB 3.15) |
| Buried Survivor ground position | 108.8 cm (CRB 63.4) |
| 1 m² detection range at 27 dBm | 520 m with the sector re-aimed, under ideal sensing (free space, no clutter, point target): the observed noise-limited extent, not an expected range over rubble; 100–200 m with the fixed sector |
| Processed range | 576 m, same CP overhead |
| False targets per frame | 0.28 (10 beams, no clutter) |
| Ghosts at +40 dB echo power | 0.12 per frame (Taylor 40 dB window) |
| Simulated vs analytic BER | 48 of 55 points above 10⁻⁴ within their 95 % interval, median +0.7 % (CSI estimation); below 10⁻⁴ the exact curve is the reference |
| NOMA vs optimised OMA at 27 dBm | −0.2 % (RSMA coincides) |
| Survivor coded BLER at 27 dBm | 3.77×10⁻³ vs 7.23×10⁻³ (NOMA vs OMA), 10 independent seeds: ratio 0.521, paired 95 % CI [0.508, 0.533], i.e. 48 % fewer block errors; with frame interleaving 1.5×10⁻⁴ at 22 dB and none from 25 dB (convolutional), none from 22 dB (LDPC) |
| Buried Survivor, extra rubble loss Δ (single frames, no clutter) | radar loses it from Δ ≈ 1 dB in the full scene (sidelobe-artefact rule) and passes P_d 0.5 near 5.5 dB alone; NOMA coded BLER 6.0 % at 10 dB; a ≥ 5 % rate gain needs Δ ≥ 12 dB (R₂ = 2) or 17 dB (R₂ = 1) |
| Clutter, impairments, other waveforms | modelled (study sections) |
| Survivor-sized surface target on rough ground (γ = −15 dB) | SCR 2 dB in one frame; 17–20 dB, P_d 0.97–1.00, 4–5 cm median with 0.2 s focused integration |
| The same target, 3 mm navigation error, 0.2 s | P_d 0.45–0.75 without autofocus, 0.82–1.00 with (40 intervals each) |
| Full search mission, 6 × 20 random surface targets, γ = −15 dB, 3 mm error | 48 of 48 survivors (95 % lower bound 94 %), 24 of 24 vehicles, debris 35 %, 1 false alarm in 0.031 km² of target-free imagery; 0.14 km² in 155 s |
| Whole-strip search, no cueing, 0.83 km², γ = −15 dB, 3 mm error, cued autofocus | 48 of 48 survivors, 24 of 24 vehicles, debris 85 % (ideal navigation 96 %), 12 false alarms per km²; with overlapping passes debris 96 % at the same rate, in 325 s instead of 155 s |
| The same over spiky K-distributed clutter (ν = 2, 3 m patches) | survivors 98 %, vehicles 100 %, debris 42 % (ideal navigation 69 %), 8 false alarms per km²; thresholds 2.4 dB higher |
| Debris over spiky clutter, 0.4 s instead of 0.2 s (slice study) | 40 → 58 % with cued autofocus, 67 → 97 % with ideal navigation; 50 % at 0.2 s with a texture-scale CFAR |
| Discrete strong scatterers, 934 per km² (median −10 dBsm) | 190–240 confusers per km² at the clutter threshold; almost none of the debris survives a threshold that holds 10 per km² |
| Survivor absolute position, 3 mm sway | 25 cm with cued autofocus; 10 cm with velocity aiding to 1 cm/s |
| Target on a 3 m heap, flat-ground processing | imaged 0.9–1.6 m toward the track, focus unchanged |
| Frame interleaving, Jakes fading (Survivor, NOMA) | gains about 2.5 dB at 10⁻¹ and 6 dB at 10⁻² BLER over one codeword per symbol |
| OTFS, iterative detector (Survivor, NOMA) | 10⁻¹ BLER at 16.5 dB (LMMSE 16.9), 0.1 dB behind interleaved OFDM; 0.9 dB behind at 10⁻² (20.0 vs 19.1 dB), inside the ±1 dB resolution |
| Survivor outage at 27 dBm, 3GPP channel | 0.018 RMa, 0.48 UMa, a pessimistic urban case (free space 0.0023) |
| RSMA over the best other scheme, 1–4 antennas, imperfect CSIT | at most +5.3 % max-min, no sum-rate gain |

### Provenance of these numbers

Everything in this section was produced by MATLAB R2026b, base MATLAB only (no
toolboxes; see *Requirements*), in one run of `run_final_suite.ps1` on 15–16
October 2026: 67 jobs from one source snapshot, all passed, with the source
SHA-256 hashes in `results/final_suite_manifest.json` and the per-job logs in
`results/final_suite_logs/`. `results/paper_metrics_log.txt` was regenerated
from the same datasets afterwards.

Three statements are older and say so where they appear: the 32-sub-aperture
comparison (*Autofocus*), the polynomial-order test (*Small debris in
rubble*) and the Python re-implementation (*Verification*).

Six source files changed after the run. None changes a computed result:
- comments only: `phase_noise.m` (the known issue below), `impairment_study.m`
  and `clutter_study.m` (what is paired);
- output only: `paper_tables.m` and `paper_figures.m` (the manuscript's
  numbers, tables and figures), `plot_studies.m` (labels only: effective
  phase-noise levels, "extra rubble loss" for the burial axis, UMa named by
  its 25 m-mast LoS model; the K-clutter figure without the Rayleigh tile
  baseline).

### Known issues

Found after the final suite. None changes a result reported above; each is
stated where it matters.
- **Phase-noise levels act 3 dB low.** `phase_noise.m` sets the Wiener
  linewidth as π·f²·L instead of 2π·f²·L, so a configured level L acts as
  L − 3 dB. The impairment results are reported at the effective levels
  (−103/−93, −98/−88 and −93 dBc/Hz). The code is left as run so that the
  results reproduce; new studies should use 2π.
- **Not every case of a study is paired.** Cases restart from the same seed,
  but phase noise, multipath, self-interference, and receivers with more
  elements or symbols draw extra random numbers. Those cases are independent
  repetitions, not paired ones (*Running*). The headline NOMA/OMA comparison,
  the range sweep's two sector variants, and the K-clutter missions against
  the Rayleigh ones are paired.
- **The focused mode models surface targets only.** `sar_tile` and
  `sar_swath_tile` ignore the targets' `echo_loss_dB`, so the stationary-target, search-mission,
  whole-strip and rubble results are for targets on the surface, although
  their logs print the configuration's `Survivor: buried 1`. Buried focused
  sensing would need the echo loss in both and new runs.

---

## Verification

Every result was checked independently rather than by inspection:

- **Exact theory.** The simulated BER lies within its 95 % interval of the
  exact analytic BER at 48 of 55 points above 10⁻⁴ (median deviation +0.7 %).
  At 59 of the 60 points with errors, the measured coded block error rate is
  at or above the exact outage probability (1.6–2.2× for the Survivor over
  14–30 dB); the exception is the Rescue Team's OMA link at 18 dB, with 3
  failed codewords (0.40× its outage). Outage is the infinite-blocklength limit, not a strict lower
  bound, so this is a consistency check rather than a guarantee.
  The exact outage curves match 2×10⁶-sample Monte Carlo.
- **Cramér–Rao bounds** for range, velocity, angle and ground position.
- **False alarms counted, not assumed.** The CFAR calibration was checked by
  counting: 16 crossings in 17.5 million noise-only cells (9.2×10⁻⁷ against
  10⁻⁶). Every imaging study counts its false alarms in target-free imagery.
- **Independent re-implementation.** The waveform, channel, echo and radar
  chain were mirrored in Python; MATLAB agreed within Monte Carlo error, to
  three decimal places on the first comparison.
- **Regression tests** (`run_tests`, 13 tests, about 40 s) keep the
  properties below from drifting: Jakes correlation at eight lags, simulated vs analytic
  BER on all four links, the requested SAR sub-aperture count, the
  zero-error bounds, the cache fingerprints (which ignore comments), code and
  QAM round trips, the configuration invariants, the buried Survivor's
  two-way echo loss, the fixed-sector loss, and the random streams (a study
  seed repeats its draws; building the configuration leaves the global
  stream alone).
- **The focused-mode shortcut against the raw waveform** (`sar_model_check`,
  part of the final suite). The reduced model writes range-compressed
  profiles directly; passing the raw NOMA frames through the matched filter
  instead gives the same peak to about 0.02 dB (largest difference 0.021 dB), the same mainlobe widths and
  sidelobe floors, and the same output SNR within 0.3 dB, for a
  survivor-sized target on both passes.
- **Component tests.** QAM round trips; the windows against SciPy's reference
  implementations (1.3×10⁻¹⁵); the Viterbi and LDPC decoders against textbook
  performance; LLR signs against hard decisions; targets straddling a range-gate
  boundary; the self-interference canceller with and without PA distortion;
  sub-aperture images summing to the full image (3×10⁻⁸); the swath simulator
  against the tile simulator (0.3 dB); the K-clutter texture statistics; the
  3GPP TR 38.901 formulas.
- **Paired comparisons.** NOMA and OMA, and smooth and spiky clutter, share
  the same random draws (*Known issues* for the cases that do not);
  detection thresholds are calibrated leave-one-mission-out for the missions
  and cross-fitted between odd and even intervals for the focused tiles.
- **Dry runs.** Every long study ran end to end on a small case before its full run.
- **Static checks.** Block and bracket balance, every `cfg` field read is
  defined, and every call matches its callee's signature.

---

## Model assumptions

The simulation is idealised in ways worth stating before quoting its numbers.

**Receiver timing and frequency**
- **Perfect frame and symbol timing.** The receiver reshapes the stream directly
  into symbols; there is no preamble, correlation or synchronisation stage.
- **No carrier or sample-clock frequency offset.** Oscillator phase noise is
  modelled, but only in `impairment_study` (off in the main results).

**Transmitter**
- **Ideal transmitter in the main results.** No PA nonlinearity, PAPR limiting
  or quantisation, and no transmit/receive leakage. `impairment_study`
  quantifies the PA (Rapp model) and self-interference with digital
  cancellation. There is no analog-cancellation model: isolation is a single
  number.

**Channel and coding**
- **Frequency-flat fading in the main results.** There is one gain per symbol
  per user. Its scattered part has Clarke/Jakes correlation at every lag
  (`jakes_process.m`: exact Gaussian process with covariance
  J₀(2πf_D·kT)), so a frame spans about five coherence times of ≈47 symbols.
  One-codeword-per-symbol coding sees one fade per codeword, the
  conservative case. `impairment_study` and `link_study` add an
  exponential delay profile (10 and 30 ns) with delay-domain channel
  estimation.
- **Channel coding.** The main results use a K = 7 convolutional code with
  one codeword per user per symbol. `link_study` compares LDPC, frame
  interleaving, OTFS and AFDM. OTFS and AFDM use linear (LMMSE) detection,
  and the iterative runs use VAMP: six iterations, no damping,
  Gaussian extrinsic messages and perfect channel knowledge inside the
  detector.

**Radar and targets**
- **Stationary-target mode (`sar_study`).** It assumes:
  - a straight, known flight path, with residual motion error only as tested (1, 3 and 10 mm RMS, smooth sway at 0.3–5 Hz);
  - flat ground and no terrain shadowing (`rubble_study('terrain')` measures the layover of elevated targets);
  - clutter patches at 0.15 m spacing, which resolves cells down to ~0.25 m (side-looking 0.4 s is finer and is not reported);
  - array steering held at its mid-interval value;
  - images of a tile around each candidate (`strip_mission` images whole passes).
- **Autofocus.** The phase error is taken as constant within each ~3 ms
  sub-aperture and smooth over the interval (order-6 polynomial). Autofocus
  needs a scatterer that dominates the tile. The linear phase error is not
  corrected, so it remains as a position shift.
- **Search mission.** Each target is imaged once, when the UAV is abeam, with
  a tile centred on it. That assumes the range-Doppler mode has cued the
  candidate. False alarms are counted only in the target-free parts of those
  tiles (0.031 km² per configuration), not over the whole area. Targets are
  at least 25 m apart; there is no terrain, and nothing is imaged during the
  turns. The coverage map comes from the calibrated resolution-cell model,
  not from simulated tiles. `strip_mission` removes the cueing and the
  partial false-alarm count.
- **Whole-strip search.** It assumes:
  - Each 20 m slice has its own clutter realisation. That is justified
    because neighbouring slices are focused from disjoint apertures 20 m
    apart, whose speckle is uncorrelated.
  - Clutter is simulated 15 m beyond each slice.
  - The mirror side of the track is left out: it lies in the back lobe of
    the side-looking sector, 40 dB down two-way.
  - The range envelope is sampled at the believed range. The sway moves it
    by under 1 cm, against 1.7 m of range resolution; the carrier phase uses
    the exact range.
  - Each point is imaged in exactly two passes, and nothing is imaged
    during the turns.
  - The turns (21.8 m radius at 15 m/s) need a 46° bank; a multirotor
    would slow down instead.
- **Cued autofocus.** It assumes:
  - Candidates must first cross the 9 dB prescreen in the navigation-only
    image, which 4 % of the debris miss.
  - The correction is smooth over 0.2 s (Legendre orders 2–6). The linear
    phase is still not corrected, so about 20–25 cm of position error
    remains; velocity aiding removes it.
  - The threshold is fitted in the upper tail of target-free candidates
    from the other five missions (about 14 exceedances expected at the
    design rate). It is the same at every γ, because target-free images
    differ between clutter levels only by the receiver noise, 35–45 dB
    down.
- **Rubble study.** It assumes:
  - Single slices, with targets 22 m apart in range, so that no other target
    falls inside a CFAR window.
  - An assumed scatterer population: density and RCS distribution are not
    from measurement, and every scatterer has the same RCS from every
    aspect.
  - The VI-adaptive factor is the 10⁻³ quantile per variability-index bin,
    taken from the pooled target-free pixels of the same configuration.
  - Velocity aiding removes the linear phase exactly and adds the linear
    phase of a residual velocity error, with a random direction per slice.
  - The reference reflector is a perfect measurement of the linear phase at
    its line of sight; its own detection and position error are not
    modelled.
  - Elevated targets are points, with no shadowing or multipath from the
    heap.
- **No ground clutter in the main results.** `clutter_study` shows that for
  stationary ground targets clutter, not noise, sets detection whenever
  γ ≥ −25 dB. The clutter model:
  - constant-γ, Rayleigh, independent patches;
  - no K-distributed spikes (the whole-strip search is also run over a
    K-distributed ground) and no discrete strong scatterers (the rubble
    study adds them);
  - no clutter correlation between frames;
  - constant-γ reflectivity near the nadir, with no specular term.
- **Point targets** with constant RCS and zero velocity; no target extent,
  fluctuation or micro-Doppler (e.g. breathing).
- **Receive array.** Ideal elements with no mutual coupling or calibration
  error. The ULA only measures the angle along its axis; ground positions
  assume flat ground at a known height below the UAV and a known UAV position
  and attitude.

**Link budget and geometry**
- **Free-space line of sight** for radar and comm, and no atmospheric
  absorption (≈0.1 dB/km at 28 GHz). `a2g_channel_study` replaces it by
  3GPP RMa and UMa. It uses their terrestrial LoS probabilities (UMa's is
  for a 25 m mast, a pessimistic case for a 50 m UAV), the same blockage
  state for both radar ways, and independent blockage between overlapping
  looks.
- **One fixed transmit sector** of constant gain over the search area. Beyond
  ≈176 m a ground target is below its 15° elevation beam, so the main range
  sweep assumes the beam is steered to keep the target inside. A second
  variant on the same draws keeps the fixed sector: P_d ≥ 0.9 for 1 m² only
  from 100 to 200 m.
- **Burial is an attenuation.** The buried Survivor's link loses 8.15 dB of
  rubble (plus Δ in the burial study) and its echo twice that. There is no
  model of material, thickness or moisture, and Δ is not a depth. The
  focused mode and the missions model targets on the surface (*Known
  issues*).
- **Parameters.** Transmit power, gains, noise figures and losses are typical
  published values, not a specific radio's datasheet; change them in section
  6b of `parameters_config.m`. `a2g_channel_study` compares two real radios
  (the Sivers EVK02001 kit and a published 64-element array) by their SNR
  change alone: the beam patterns stay the simulation's.
- **Multi-antenna RSMA.** A half-wavelength ULA at the UAV with ideal
  elements, Rician channels with a LoS steering vector and i.i.d.
  scattering, CSIT error i.i.d. per antenna, and one-layer RSMA with
  max-min common beams and a family of regularised zero-forcing private
  beams (not a globally optimal precoder).
