---
parent: grb-251115a-251214b-lensed
id: vlt-uvot-astrometry-sie-audit
title: "Independent VLT/X-shooter & FORS2 2D imaging, raw UVOT pixel/sky-null, LS DR10 color-gradient, SIE lens, and SSB timing audit"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  Gaia-DR4-locked audit of raw VLT/X-shooter, VLT/FORS2, Swift-UVOT, DESI LS DR10, KSB94 SIE lens, and SSB delay
  confirms the 2-component VLT split, UVOT 4x4 cluster & fading, 5.0σ LS g-band north shift, and 0.6 ms SSB lock,
  while flagging PSF, blind-null, and SIE dof caveats.

reproduce:
  command: "uv run --with astropy --with numpy --with scipy --with requests --with matplotlib --with pillow python3 findings/followups/grb-251115a-251214b-lensed/code/vlt-uvot-astrometry-sie-audit/audit_vlt_uvot_sie.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/vlt-uvot-astrometry-sie-audit/audit_vlt_uvot_sie.py
      label: End-to-end Gaia-DR4 VLT/X-shooter & FORS2 imaging, raw UVOT pixel/null, LS DR10, KSB94 SIE, and SSB audit script
  data_inputs: >-
    Public ESO raw VLT/X-shooter (2025-12-15, 10 frames g'/r'/z', Prog 114.27PZ.015) and VLT/FORS2 I_BESS
    (2026-04-23, 2x60s CHIP1, Prog 114.27PZ.016); NASA HEASARC Swift-UVOT sky/raw/expmap FITS
    (00021874001, 01423875000-002); DESI Legacy Survey DR10 griz cutout; ESA Gaia DR4 TAP (gaiadr4.gaia_source).

images:
  figure: findings/followups/grb-251115a-251214b-lensed/assets/vlt-uvot-astrometry-sie-audit/fig_vlt_uvot_sie_audit.webp
  figure_caption: >-
    (A) Gaia-DR4-locked VLT/X-shooter z' stack (Dec 2025, 0.81" PSF) resolving SW GRB 251214B afterglow + NE galaxy
    (Δχ²=+30.4 over 1-PSF). (B) Apr 2026 VLT/FORS2 I_BESS stack showing the vanished SW afterglow and extended galaxy
    plus DESI LS DR10 i-band core vs 5.0σ northern g-band centroid. (C) Nov 15 Swift-UVOT 2,000-aperture sky nulls
    (clipped p=0.0130, blind p=0.0250) with raw 4x4 detector cluster inset. (D) Unified Gaia-DR4 astrometry & exact
    KSB94 SIE critical curve (N=2, θ_E=0.71", σ_v=218 km/s).

evidence:
  - label: VLT/X-shooter (Dec 2025)
    value: "Gaia DR4 RMS 4.5-34 mas; empirical PSF FWHM 0.81\" (z'), 0.88\" (r'), 0.95\" (g') (vs 0.56\" DIMM header); 2-PSF beats 1-PSF by Δχ²=+30.4 (z'), +23.8 (r'), +19.4 (g')"
  - label: VLT/FORS2 (Apr 2026)
    value: "N=44 Gaia DR4 quad RMS 27.0 mas (0.92\" PSF); SW afterglow gone; extended galaxy (FWHM 1.52\") at ξ=+0.395\", η=+0.118\" (0.26\" SW of parent's +0.503,+0.355)"
  - label: Nov 15 UVOT Image 1
    value: "Raw 4x4 cluster (σ_free=1.39 px, Mod-8 RMS 1.16 cts, ΔCash=+23.96 over hot pixel); Gaia-DR4 sep 0.96\"±0.40\" (PA=19.3°); fading Z=2.36σ; 2,000-ap null p=0.0130 (clipped) / 0.0250 (blind)"
  - label: DESI LS DR10 griz
    value: "Pre-burst g-band (+0.661\", +0.630\") sits +0.438\"±0.087\" (5.01σ) N of red i-band core (+0.523\", +0.193\"); 2-comp beats 1-comp by Δχ²=+22.75 (7 dof, p=1.88e-3)"
  - label: KSB94 SIE + shear
    value: "Reproduces N=2 double, μ₁/|μ₂|=2.64, Δt=29.23 d with σ_v=189-224 km/s (z_S=2.0) across all lens anchors; caveat: 6 constraints vs 7 parameters (dof=-1 consistency check)"
  - label: Astropy SSB delay
    value: "Earth orbital ΔLTT = -248.2102 s (0.07 ms from parent); total Δt_SSB = 2,525,886.4676 s (29.2347971 d, +0.57 ms from parent)"
---

## Findings

Independent end-to-end audit of the previously unverified imaging, astrometric, strong-lens, and barycentric-timing pillars (Pillars 4–6 + SSB clock) directly from public raw ESO, NASA HEASARC, NOIRLab LS DR10, and ESA Gaia DR4 archives. All offsets `(ξ, η)` are tangent East/North in arcseconds from `(330.21053°, −9.16290°)` using proper-motion-propagated `gaiadr4.gaia_source` (`J2017.5` → observation epoch).

- **1. 8.2m VLT/X-shooter (2025-12-15) & VLT/FORS2 (2026-04-23) 2D imaging — confirmed with PSF and centroid refinements:**
  - *VLT/X-shooter (`z', r', g'`, 10 raw frames):* Gaia DR4 similarity plate solutions achieve `4.5–34 mas` RMS (`0.1757″/px`). Joint native-pixel fits confirm a two-component system in **every band**: 2-PSF beats 1-PSF by **`Δχ² = +30.4` (`z'`)**, **`+23.8` (`r'`)**, and **`+19.4` (`g'`)** (and beats a single elliptical Gaussian by `+5.4`, `+6.5`, and `+13.5`). The SW afterglow centroid (`+0.217″, −0.097″` in `z'`, `+0.251″, −0.155″` in `r'`) locks onto our Gaia-DR4 Dec 14 UVOT White Image 2 (`+0.134″, −0.110″`) within `0.08″`, while the NE component sits `0.71″–0.76″` NE (`PA = 18°–28°`) in `r'/z'` and shifts further north (`η ≈ +0.80″`) in `g'`.
  - *Seeing caveat:* The actual stellar image PSF FWHM on the X-shooter acquisition CCD is **`0.81″` (`z'`)**, **`0.88″` (`r'`)**, and **`0.95″` (`g'`)** — broader than the `0.56″` Paranal DIMM header seeing (`TEL AMBI FWHM START`) quoted in the parent entry.
  - *VLT/FORS2 (`I_BESS`, 2×60s CHIP1, 4 months post-burst):* `N = 44` Gaia DR4 stars give a quadratic RMS of `27.0 mas` (`0.92″` stellar PSF vs `0.74″–0.77″` DIMM header). The SW afterglow has completely vanished, leaving an extended galaxy (`FWHM = 1.52″`). Our PM-propagated FORS2 centroid sits at **`ξ = +0.395″, η = +0.118″`** — `0.26″` SW of the parent entry's `(+0.503″, +0.355″)` and `0.15″` SW of LS DR10 `i`-band, reflecting extended light across `0.252″` pixels and Gaia proper-motion propagation.
- **2. Nov 15 Swift-UVOT Image 1 (`00021874001`) — raw cluster & fading confirmed; blind sky null is 2× looser:**
  - *Raw detector & PSF:* In `sw00021874001uuu_rw.img.gz`, the excess is a genuine smooth `4×4`-pixel photon cluster (`σ_free = 1.386 px`, raw `ΔCash = 22.23`, Mod-8 pattern RMS `1.16 cts`); on the sky image, a PSF beats a 1-pixel hot pixel by `ΔCash = +23.96` (`u_AB = 21.62`).
  - *Gaia-DR4 straddling & fading:* Locking Nov 15 U (`N = 39` stars, mean tie `37.2 mas`) and Dec 14 White (`N = 14` stars) to Gaia DR4 places Image 1 at `ξ = +0.451 ± 0.331″, η = +0.794 ± 0.407″`, separated by **`0.957″ ± 0.399″` (`PA = 19.3°`, `2.40σ`)** N/NE of Image 2 and straddling the lens. Across `1,633 s` of Gaia-locked late Dec 14–15 UVOT U frames (`01423875001–002`), the rate drops from `+0.1091 ± 0.0266` to `+0.0216 ± 0.0258 ct/s` (`Z_fade = 2.36σ` empirical).
  - *2,000-aperture sky null refinement:* Clipped empty-sky apertures (`<300 cts`, excluding field stars) reproduce the parent entry's null (`p = 0.0060` at Image 2; **`p = 0.0130`** with `1.5″` search vs parent's `0.0120`). However, an **unclipped blind all-sky null** (including faint background field sources) doubles the false-positive rate to `p = 0.0165` at Image 2 and **`p = 0.0250`** with `1.5″` search — though late-Dec fading (`2.36σ`) independently disfavors a steady field source.
- **3. Pre-burst DESI LS DR10 (`g, r, i, z`) reveals a `5.01σ` northern blue offset:**
  - Empirical-noise per-band centroids place the red elliptical core at `i: (+0.523 ± 0.038″, +0.193 ± 0.038″)` and `z: (+0.500 ± 0.038″, +0.245 ± 0.038″)`, whereas pre-burst **`g`-band (`23.91 AB`) peaks at `(+0.661 ± 0.079″, +0.630 ± 0.079″)` — `+0.438 ± 0.087″` (`5.01σ`) north** (joint 4-band 2-component `Δχ² = +22.75`, `7 dof`, `p = 1.88 × 10⁻³`).
  - *Dual implication:* This pre-burst blue northern flux lies directly inside Image 1's `1σ` error ellipse and near the SIE counter-image prediction (consistent with a lensed blue GRB host galaxy), while also underscoring that HST/JWST imaging is required to separate any steady blue foreground/arc light from transient UVOT flux (`g = 23.9` is `~2.3 mag` fainter than Nov 15's `u_AB = 21.62`).
- **4. Exact KSB94 SIE + external shear lens check — physically consistent (`N = 2`), but underconstrained (`dof = −1`):**
  - Solving the analytical Kormann, Schneider & Bartelmann (1994) SIE + external shear equations from scratch at `z_L = 0.702, z_S = 2.0` reproduces clean **2-image doubles (`N = 2`)** matching `μ₁/|μ₂| = 2.64` and `Δt = 29.23 d` across all three lens anchors: `θ_E = 0.744″, σ_v = 223.8 km/s, χ² = 0.29` (parent FORS2), `θ_E = 0.708″, σ_v = 218.2 km/s, χ² = 0.42` (LS `i/z` lens), and `θ_E = 0.530″, σ_v = 188.8 km/s, χ² = 1.49` (audited FORS2 lens), all consistent with Faber–Jackson (`194 ± 40 km/s`) and group shear (`γ_ext = 0.014–0.023`).
  - *Statistical caveat:* Because the model has **7 free parameters** (`θ_E, q, PA, γ₁, γ₂, β_x, β_y`) against **6 observables** (`x₁, y₁, x₂, y₂, μ₁/|μ₂|, Δt`), `dof = −1`; `χ² ≈ 0.3–0.4` confirms physical consistency rather than providing an overconstrained statistical proof.
- **5. Solar System Barycentric (SSB, TDB) clock independently verified to `0.57 ms`:**
  - Independent `astropy` barycentric ephemerides give Earth orbital `ΔLTT = −248.2102 s` (`−0.07 ms` from parent's `−248.2101 s`) and relativistic `Δ(TDB − TT) = +0.644 ms`, confirming `Δt_SSB = 2,525,886.4676 s` (`29.2347971 d`, `+0.57 ms` from parent).
