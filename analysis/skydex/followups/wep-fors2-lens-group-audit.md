---
parent: grb-251115a-251214b-lensed
id: wep-fors2-lens-group-audit
title: "Single-galaxy WEP bound (Δγ < 7.9×10⁻⁸), VLT/FORS2 z_spec audit, and DESI LS DR10 lens-group shear model"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  Energy-resolved 64 ms GBM-vs-BAT lags are flat across 15–350 keV (p=0.70, Δγ < 7.9e-8), VLT/FORS2 shows a red
  continuum without significant Ca H&K lines (max SNR 2.86), ObsID 00021880001 missed the field, and LS DR10 maps
  a 33-member z≈0.70 group (κ_ext≈0.08–0.18).

reproduce:
  command: "uv run --with astropy --with numpy --with scipy --with pillow --with matplotlib python3 findings/followups/grb-251115a-251214b-lensed/code/wep-fors2-lens-group-audit/run_physics_and_lens_audit.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/wep-fors2-lens-group-audit/run_physics_and_lens_audit.py
      label: Reproducible 64 ms GBM TTE vs BAT WEP test, OH-cleaned VLT/FORS2 redshift scan, and LS DR10 group shear script
  data_inputs: >-
    Raw NASA HEASARC Fermi-GBM TTE (bn251115139 n6/n7/n8), Swift-BAT 64 ms 4-band counts (01423875000),
    Swift-XRT/UVOT ObsID 00021880001, ESO VLT/FORS2 spectrum ADP.2026-05-06T09:59:03.073 (2760 s, GRIS_300I),
    and NOIRLab Data Lab DESI Legacy Survey DR10 tractor + photo_z catalog (138 galaxies within 2 arcmin).

images:
  figures:
    - src: findings/assets/followups/grb-251115a-251214b-lensed/wep-fors2-lens-group-audit/fig_wep_fors2_group.webp
      caption: "A: Energy-resolved 64 ms GBM-vs-BAT inter-band lags (χ²/dof = 1.43/3, Δγ < 7.92×10⁻⁸). B: OH-cleaned April 2026 VLT/FORS2 spectrum showing red continuum without significant narrow absorption lines. C: DESI LS DR10 z≈0.70 galaxy group around the lens."
---

Four targeted archival tests designed both to **stress-test the strong-lensing hypothesis** and to derive **immediate physical bounds and falsifiable predictions** for VLT/Keck/JWST follow-up:

### 1. Energy-resolved 64 ms delay & single-galaxy Weak Equivalence Principle bound
Using raw 2-microsecond **Fermi-GBM TTE** (`bn251115139`, `n6+n7+n8`) cross-correlated against raw 64 ms 4-channel **Swift-BAT** photon counts (`01423875000`) with 1,000-trial Poisson Monte Carlo uncertainties:

| Energy Band | Cross-Corr `r_64ms` | Relative Lag (ms) | SNR (GBM₁ / BAT₂) |
| --- | --- | --- | --- |
| **15–25 keV** | `0.8332` | `-174.2 ± 73.4` | `25.1 / 23.9` |
| **25–50 keV** | `0.8740` | `-284.4 ± 58.8` | `26.6 / 26.6` |
| **50–100 keV** | `0.8098` | `-242.1 ± 74.4` | `14.9 / 17.8` |
| **100–350 keV** | `0.4970` | `-281.1 ± 156.8` | `12.1 / 5.6` |
| **Soft (15–50 keV)** | `0.9134` | `-221.1 ± 55.5` | `36.6 / 35.8` |
| **Hard (50–350 keV)** | `0.8209` | `-258.7 ± 58.7` | `19.1 / 17.2` |

- **Achromatic timing lock:** All four energy bands agree with a single constant delay (`χ²/dof = 1.43 / 3`, **`p = 0.70`**). Hard (`50–350 keV`) minus Soft (`15–50 keV`) gives **`δt = −37.6 ± 82.9 ms` (`0.45σ`)**, with a 95% CL upper limit `|δt|_95 < 200.1 ms`.
- **Direct single-galaxy WEP bound (if lensed):** Across the `Δt_SSB = 2,525,886.47 s` (`29.2348 d`) gravitational delay (where an isothermal potential has `|Δt_Shapiro| ≈ 2 Δt_obs`), `|Δγ| ≤ |δt|_95 / Δt_obs` yields **`Δγ < 7.92 × 10⁻⁸` (95% CL)** between `15–50 keV` and `50–350 keV` without assuming an external Milky Way / Laniakea potential.
- **Intrinsic spectral lag & pulse stretch check:** The within-burst intrinsic lag (Soft lagging Hard) agrees between Burst 1 (`+74.2 ± 32.8 ms`) and Burst 2 (`+12.1 ± 38.0 ms`; diff `−62.1 ± 50.2 ms`, `1.24σ`). Independently correlating Pulse 1 (`r = 0.9675`) vs Pulse 2 (`r = 0.9339`) in 64 ms counts yields `Δ(P2 − P1) = +108.3 ± 59.6 ms` (`s = 1.025 ± 0.014`, `1.82σ` from unity — worth checking at higher SNR with BAT event-mode `tte`/mask-weighted rates).

### 2. ESO VLT/FORS2 (2026-04-23) spectroscopic redshift audit
- Inspecting `ADP.2026-05-06T09:59:03.073` (`2,760 s`, `GRIS_300I`, `6152–9996 Å`, centered on the NE lens galaxy at `330.21075, −9.16255`) confirms a strong, featureless red passive continuum (`SNR = 20–40` per 200 Å bin, zero strong `[O II] / [O III] / Hα` emission lines).
- **Important caveat:** The automated ESO 1D pipeline leaves deep negative OH night-sky subtraction residuals redward of `7200 Å` with underestimated formal errors (empirical MAD `0.0070` vs pipeline median error `0.0046`). After cleaning OH residuals and masking telluric bands, an empirical-noise template scan for `Ca II H&K + G-band + Hβ + Mg b` across `z = 0.55–0.90` peaks at **`SNR = +2.86` (`z = 0.734`)**, which is **not statistically significant** after trials.
- **Follow-up takeaway:** The public `GRIS_300I` spectrum cuts off at `6150 Å` and cannot secure `z_spec` on its own. Dedicated **VLT/FORS2 `300V` or Keck/LRIS–DEIMOS** spectroscopy covering **`5000–7800 Å`** with sky nodding is cleanly required to nail `Ca II H&K` and the `4000 Å` break.

### 3. Second Nov 15 Swift pointing (`ObsID 00021880001`) coverage check
- Checked HEASARC `00021880001` (`2025-11-15T14:57 UTC`, +2 h after `00021874001`): the pointing center is **`12.92′` off-axis**, placing `(330.21067, −9.16280)` outside the active Swift-XRT CCD (`11.8′` radius) and at zero exposure in UVOT (`bg = 0`). Thus `00021880001` provides **no coverage** (neither confirming nor contradicting Nov 15 fading).

### 4. DESI Legacy Survey DR10 `z ≈ 0.70` galaxy group & falsifiable JWST/VLT predictions
Querying NOIRLab Data Lab (`ls_dr10.tractor` + `ls_dr10.photo_z`) within `2′` (`~860 kpc` at `z = 0.70`) recovers **138 galaxies (`z < 23.0`)**:
- **Confirmed group overdensity:** **33 galaxies** with `|z_phot − 0.702| ≤ 0.12` (vs 19 in a control slice at `z = 0.45`), anchored directly by the two bright NW companions visible in the `24″` cutouts: `10995408402646701` (`r = 10.1″`, `PA = 298°`, `z_mag = 20.89`, **`z_phot = 0.712 ± 0.049`**) and `10995408402646678` (`r = 17.6″`, `PA = 312°`, `z_mag = 21.04`, **`z_phot = 0.681 ± 0.049`**).
- **External mass-sheet & shear (`κ_ext`, `γ_ext`):** Faber–Jackson SIS scaling of the nearby group members yields **`κ_ext ≈ 0.075`** from the 4 closest neighbors within `25″` (`~0.18` summed across all 33 members within `2′`) and galaxy-only shear **`γ_ext ≈ 0.025–0.056`**. Any future $H_0$ measurement must explicitly model this `z ≈ 0.70` group halo (`H_0 ∝ 1 − κ_ext`).
- **Falsifiable VLT/JWST predictions (for `Δt = 29.235 d`, `z_L = 0.702`, `z_S = 1.2–3.5`):**
  - Enclosed lens mass: **`M_E = 1.02 × 10¹¹ M_☉`** (invariant with `z_S`)
  - Einstein radius: **`θ_E = 0.49″–0.59″`** (`Δθ = 0.98″–1.19″`, matching the observed `~0.55″` VLT offset)
  - Lens stellar velocity dispersion: **`σ_v = 183–213 km/s`** (directly testable via VLT/Keck spectroscopy)
- **Magnification sign & follow-up context:** In prompt gamma-rays, the leading Image 1 (Nov 15, Fermat minimum) is `μ₁/μ₂ = 2.64 ± 0.23` brighter than the trailing Image 2 (Dec 14, saddle point) — the **normal expected sign** for a 2-image SIS/SIE gravitational lens (`μ_min > |μ_saddle|`; Image 2 appears brighter in optical only because Swift caught it at `T₀ + 63 s` vs `T₀ + 10 h`). As emphasized in the recent review of lensed GRBs by Levan et al. (2025, `arXiv:2503.19977`), secure confirmation requires optical/IR lens spectroscopy (`z_L < z_S`) and space-based imaging of the lensed host counter-image rather than gamma-ray/X-ray statistics alone.
