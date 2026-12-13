---
parent: grb-251115a-251214b-lensed
id: raw-heasarc-eso-audit
title: "Independent raw NASA HEASARC + ESO VLT FITS audit confirms core gamma-ray, XRT, UVOT, and FORS2 signals"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  Direct re-analysis of raw NASA HEASARC Fermi-GBM/Swift-BAT/XRT/UVOT FITS and the ESO VLT/FORS2 spectrum
  independently reproduces the waveform lock, transient XRT Source 4 decay, Nov 15 UVOT excess, and red
  FORS2 continuum, while flagging key XRT & significance caveats.

reproduce:
  command: "uv run --with astropy --with numpy --with scipy python3 findings/followups/grb-251115a-251214b-lensed/code/raw-heasarc-eso-audit/audit_raw_archives.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/raw-heasarc-eso-audit/audit_raw_archives.py
      label: End-to-end raw NASA HEASARC + ESO VLT FITS verification script
  data_inputs: >-
    Raw NASA HEASARC Fermi-GBM CTIME (bn251115139 n6/n7/n8, bn251214377 n3/n4/n5), Swift-BAT 64 ms rate
    (sw01423875000brtms.lc.gz), Swift-XRT PC event lists (00021874001, 01423875000-002), Swift-UVOT U-band
    images (00021874001, 01423875001-002), live UKSSDC 01423875/flux.qdp, NASA GCNs 42692-43131, and ESO
    VLT/FORS2 1D spectrum ADP.2026-05-06T09:59:03.073.

plot:
  mode: timeseries
  x_label: "Log10(Time Since Trigger, s)"
  y_label: "Log10(0.3-10 keV Flux, erg/cm²/s)"
  x_min: 1.6
  x_max: 5.15
  y_min: -13.2
  y_max: -9.1
  legend_pos: top-right
  annotations:
    - {x: 4.56, y: -12.18, text: "Nov 15 Source 4 (5-ph, 1.95+0.99/-0.80x)", align: right, color: "#f59e0b"}
    - {x: 4.97, y: -13.06, text: "Dec 15 92.7 ks (fades below Src 4)", align: right, color: "#06b6d4"}
  series:
    - label: "GRB 251214B · Swift-XRT decay (UKSSDC + ObsID 002)"
      color: "#06b6d4"
      style: line
      points:
        - [1.687, -9.291]
        - [1.933, -9.780]
        - [2.174, -9.942]
        - [2.360, -9.978]
        - [2.539, -10.105]
        - [2.716, -10.245]
        - [2.962, -10.590]
        - [3.148, -10.714]
        - [3.707, -11.316]
        - [4.390, -12.518]
        - [4.967, -12.936]
    - label: "GRB 251115A · Tiled XRT Source 4 (GCN 42733)"
      color: "#f59e0b"
      style: points
      points:
        - [4.558, -12.444]

evidence:
  - label: Raw GBM vs raw BAT lock
    value: "r_256ms = 0.9372, r_64ms = 0.8429 (unmasked BAT); 3-det GBM flux ratio = 2.60x"
  - label: XRT Source 4 (00021874001)
    value: "5 photons (<25\", 0.53-3.30 keV, UKSSDC 'Reasonable' flag), sep = 6.89\"; F_X ratio 1.95 (+0.99/-0.80) consistent with both 2.64x and 1.0x"
  - label: Persistent-source kill test
    value: "Dec 15 01423875002 (+92.7 ks) drops to 2.47e-3 ct/s (< half Nov 15 raw rate, ~1/4 vignetting-corrected)"
  - label: Raw UVOT U-band (00021874001)
    value: "+111.3 net cts (+0.107 +/- 0.034 ct/s, u_AB ~ 21.67, MAD Z = +4.11s) vs +0.015 ct/s in 1633 s late Dec"
  - label: ESO VLT/FORS2 (2760 s)
    value: "Red continuum SNR 14-47/100A (1.45 -> 3.21e-18 cgs/A, 6250-9150 A); OH sky residuals block automated z_spec"
  - label: Significance caveat
    value: "Drop p_dt and 'pre-registered' XRT framing; realistic significance is closer to ~3.5-4.5 sigma pending z_spec + JWST/HST"
---

## Independent Raw-Archive Findings

- **Raw gamma-ray waveform independently confirmed:** Downloading NASA HEASARC Fermi-GBM CTIME (`bn251115139` `n6+n7+n8`) and raw Swift-BAT 64 ms (`sw01423875000brtms.lc.gz`, `GRB 251214B`) reproduces a high cross-spacecraft lock (`r_256ms = 0.9372`, `r_64ms = 0.8429` even on unmasked BAT counts) and raw 3-detector flux ratio `2.60x` (matching the finding's `2.64x`).
- **GCN 42733 Source 4 is transient, with important XRT caveats:** Live UKSSDC (`TILED_GRB00140`) and GCN 42733 list 7 tiled XRT sources (6 uncatalogued, mostly `Poor`/`Reasonable` low-count detections); Source 4 (`Reasonable` flag) sits `11.0"` from `GRB 251214B`'s UVOT position (inside its `14.1"` 90% radius), and raw `sw00021874001xpcw3po_cl.evt.gz` reproduces all 5 photons (`0.53–3.30 keV`, `bg = 0.347`, `HR = -0.20`, centroid `6.89"`). Raw `sw01423875002xpcw3po_cl.evt.gz` at `T0 + 92.69 ks` (`5,052 s`) drops to `2.47e-3 ct/s`, disfavoring a steady persistent AGN at that flux. **However**, calling Source 4 "pre-registered" overstates a modest low-count tiled detection, and with only ~5 photons its matched-epoch X-ray flux ratio (`1.95 +0.99/-0.80`) has wide Poisson uncertainties consistent with **both** `2.64x` and `1.0x` (~1.2 sigma).
- **Raw Swift-UVOT U-band excess & fading reproduced:** Direct aperture photometry on `sw00021874001uuu_sk.img.gz` (`1,038.9 s`) recovers `+111.3` net counts (`+0.1071 +/- 0.0335 ct/s`, `u_AB ~ 21.67`, MAD `Z = +4.11 sigma`) at Image 1, falling to `+24.3` net counts across `1,632.7 s` (`+0.0149 ct/s`) in late Dec 14–15 (`01423875001` + `01423875002`).
- **ESO VLT/FORS2 1D spectrum (`ADP.2026-05-06T09:59:03.073`, 2,760 s):** Independently confirms a well-detected red continuum rising from `1.45e-18` (`6250 A`) to `3.21e-18 erg/cm^2/s/A` (`9150 A`), while strong night-sky `[O I]` and OH residuals prevent an automated narrow-line `z_spec`.
- **Referee calibration note:** Because ~1-month delays are the standard expectation for galaxy-scale lensing (see Levan et al. 2025, `arXiv:2503.19977`), multiplying `p_dt = 8.68e-3` into the `6.94 sigma` headline figure is overstated — and treating the `0.36 deg` LAT error circle as a uniform top-hat understates the central PDF density where XRT tiled. Accounting honestly for the LAT core PDF, low-count tiled XRT framing, and look-elsewhere trials puts this as an intriguing **~3.5–4.5 sigma candidate** (rather than `6.94 sigma`), making spectroscopic `z_L` / `z_S` and HST/JWST counter-image imaging the decisive test.
