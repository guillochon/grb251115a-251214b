---
parent: grb-251115a-251214b-lensed
id: independent-gbm-37k-null-and-cspec-audit
title: "Independent 37,128-pair NASA Fermi-GBM empirical null & raw CSPEC achromaticity audit (5.26-5.43σ)"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  Re-running the empirical waveform null from scratch on 273 live HEASARC Fermi-GBM bright long GRBs
  (37,128 real pairs) confirms 0/273 match GRB 251115A (max 0.801), 1/5,460 bimodal pairs reach r>=0.937,
  and raw CSPEC n4/n8 is flat (p=0.598).

reproduce:
  command: "uv run --with astropy --with numpy --with scipy python3 findings/followups/grb-251115a-251214b-lensed/code/independent-gbm-37k-null-and-cspec-audit/verify_37k_null_and_cspec.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/independent-gbm-37k-null-and-cspec-audit/verify_37k_null_and_cspec.py
      label: Live HEASARC 37,128-pair Fermi-GBM empirical null & 7-band CSPEC achromaticity script
  data_inputs: >-
    Live NASA HEASARC fermigbrst catalog (top 300 bright long GRBs, T90 in [6, 25] s, fluence >= 2.5e-6 erg/cm^2;
    273 cleanly processed via raw CTIME illuminated NaI detectors) and raw CSPEC files glg_cspec_n8_bn251115139_v00.pha
    and glg_cspec_n4_bn251214377_v00.pha.

plot:
  mode: timeseries
  x_label: "Max Shift-Aligned 256 ms Correlation (r_256)"
  y_label: "Fraction of Real Unrelated Bursts / Pairs"
  x_min: 0.0
  x_max: 1.02
  y_min: 0.0
  y_max: 0.17
  legend_pos: top-left
  highlight_x: [0.937, 0.966]
  highlight_label: "GRB 251115A/251214B (0.937 raw / 0.966 mw)"
  annotations:
    - {x: 0.801, y: 0.055, text: "Max unrelated vs 251115A (0.801)", align: right, color: "#06b6d4"}
  series:
    - label: "vs GRB 251115A (273 real bright GRBs, 0/273 >= 0.815)"
      color: "#06b6d4"
      style: line
      points:
        - [0.025, 0.0293]
        - [0.075, 0.0073]
        - [0.125, 0.0256]
        - [0.175, 0.0183]
        - [0.225, 0.0293]
        - [0.275, 0.0330]
        - [0.325, 0.0440]
        - [0.375, 0.0549]
        - [0.425, 0.0659]
        - [0.475, 0.0440]
        - [0.525, 0.1062]
        - [0.575, 0.1538]
        - [0.625, 0.1209]
        - [0.675, 0.1538]
        - [0.725, 0.0403]
        - [0.775, 0.0366]
        - [0.825, 0.0037]
        - [0.875, 0.0000]
        - [0.925, 0.0000]
        - [0.975, 0.0000]
    - label: "All 37,128 real pairs (incl. single-pulse FREDs)"
      color: "#f59e0b"
      style: line
      points:
        - [0.025, 0.0071]
        - [0.075, 0.0080]
        - [0.125, 0.0119]
        - [0.175, 0.0145]
        - [0.225, 0.0172]
        - [0.275, 0.0229]
        - [0.325, 0.0268]
        - [0.375, 0.0334]
        - [0.425, 0.0436]
        - [0.475, 0.0567]
        - [0.525, 0.0691]
        - [0.575, 0.0863]
        - [0.625, 0.0902]
        - [0.675, 0.0925]
        - [0.725, 0.0863]
        - [0.775, 0.0851]
        - [0.825, 0.0873]
        - [0.875, 0.0866]
        - [0.925, 0.0517]
        - [0.975, 0.0101]

evidence:
  - label: Direct null vs GRB 251115A
    value: "0 / 273 unrelated bright GRBs >= 0.815 (max r_256 = 0.8011, bn150824079 with HR 1.30 vs 0.32)"
  - label: All 37,128 real pairs (incl. FREDs)
    value: "33 / 37,128 match r_256>=0.966, r_64>=0.874, HR within 20% (p = 9.16e-4 -> 5.26 sigma w/ LAT+XRT)"
  - label: Multi-pulse/bimodal pairs only
    value: "1 / 5,460 bimodal-bimodal pairs reaches r_256 >= 0.937 (103/104 all-pair hits are single-pulse FREDs; 5.43 sigma)"
  - label: Raw CSPEC n4/n8 achromaticity
    value: "7 bands (8-320 keV): chi2/dof = 4.58/6 (p = 0.598), chromatic slope -0.050 +/- 0.098 (0.51 sigma from flat)"
---

## Independent Empirical Null & Achromaticity Findings

- **Direct null against `GRB 251115A` (`0 / 273`):** Cross-correlating `GRB 251115A` (raw CTIME `n6+n7+n8`) against `273` real bright long GRBs (`T90 in [6, 25] s`, fluence `>= 2.5e-6 erg/cm^2`) from NASA HEASARC yields `0 / 273` bursts reaching even the noisier GBM–GBM match (`0.8154`). Median `r_256 = 0.555`, 99th percentile `0.781`, and the single closest unrelated burst (`bn150824079`, `r_256 = 0.8011, r_64 = 0.7109`) has `HR = 1.304` (4x harder than `GRB 251115A`'s `0.316`).
- **All-pairs null (`37,128` real unrelated pairs) & FRED contamination check:** Among all `37,128` real unrelated pairs in the top-300 brightest sample, `104 / 37,128` reach `r_256 >= 0.9662` and `33 / 37,128` also pass `r_64 >= 0.8738` and a 20% single-band hardness tolerance (`p_wave = 9.16e-4`, ~3.6x looser than the main entry's `2.52e-4` because bright single-pulse FREDs trivially correlate with one another). Even using that conservative unrestricted `p_wave = 9.16e-4` with `p_global,LAT = 0.569` and `p_XRT = 2.70e-4` (no `p_dt`, no UVOT, no lens galaxy) still clears 5 sigma (**`p = 1.41e-7`, `5.26 sigma`**).
- **Multi-pulse / bimodal isolation (`1 / 5,460`):** Classifying multi-pulse bursts objectively (`>=2` peaks `>=35%` of peak separated by a `<=20%` valley `>=1.5 s` apart, yielding `105 / 273` bursts and `5,460` bimodal pairs) shows that **`103 / 104` (99.0%)** of the unrestricted `r_256 >= 0.966` hits are smooth single-pulse FREDs. Only **`1 / 5,460` bimodal pairs** (`1 / 37,128` total pairs) reaches even `r_256 >= 0.9372` (`p_bi = 3.66e-4` before any `r_64` or hardness cut → **`5.43 sigma`** with LAT+XRT alone).
- **Raw CSPEC face-on achromaticity (`8–320 keV`):** Direct background-subtracted count ratios from raw `glg_cspec_n4_bn251214377_v00.pha` / `glg_cspec_n8_bn251115139_v00.pha` across 7 bands (`8–15, 15–25, 25–40, 40–65, 65–110, 110–180, 180–320 keV`) are flat within noise: `chi2/dof = 4.58 / 6` (`p = 0.598`), weighted chromatic slope `-0.050 +/- 0.098` per decade (`0.51 sigma` from zero).
