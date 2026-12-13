---
parent: grb-251115a-251214b-lensed
id: bloom-dimmed-gbm-false-match-rate
title: "Dimmed-control Fermi-GBM false-match rate across 279 bursts (38,781 pairs × 3 seeds)"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  Completes Bloom's dimmed-control GBM false-match test (279 bursts, 38,781 pairs × 3 seeds).
  Deviance alone passes 1.8–8.2%, but 2-band achromatic deviance + r ≥ 0.819 passes 24 ± 5 / 38,781
  (0.062%, LR ≈ 808×), 0.004% for ≥2-pulse pairs, and 0 / 2,790 vs real 251115A.

reproduce:
  command: "uv run --with astropy --with numpy --with scipy --with pillow --with matplotlib python3 findings/followups/grb-251115a-251214b-lensed/code/bloom-dimmed-gbm-false-match-rate/run_bloom_false_match_rate.py"
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/bloom-dimmed-gbm-false-match-rate/run_bloom_false_match_rate.py
      label: Standalone dimmed-control 2-Poisson profile-likelihood same-shape audit and figure generator
  data_inputs: >-
    Raw NASA HEASARC Fermi-GBM CTIME data for GRB 251115A (bn251115727, n6+n7+n8), GRB 251214B (bn251214262,
    n3+n4), and 279 bright Fermi-GBM control bursts matching Josh Bloom's exact catalog cut (T90 in [8, 25] s,
    fluence >= 7e-6 erg/cm^2) from the HEASARC fermigbrst catalog.

images:
  figures:
    - src: findings/assets/followups/grb-251115a-251214b-lensed/bloom-dimmed-gbm-false-match-rate/fig_bloom_dimmed_null.webp
      caption: "A: 2-band achromatic deviance vs 8–300 keV Pearson r across 38,781 dimmed unrelated GBM pairs vs 1,000 true-lens twins and observed 251115A/251214B. B: False-match rates and likelihood ratios across metric tiers. C: Real pair vs closest dimmed control burst."
---

This follow-up completes the exact **False-match rate** test outlined (and left unfinished) in Part 2 of Josh Bloom's [Fermi-GBM reanalysis](https://skydex.org/grb-251115a-251214b-lensed): taking the **282 Fermi-GBM bursts** with `T90 ∈ [8, 25] s` and `fluence ≥ 7×10⁻⁶ erg/cm²` (**279** clean CTIME light curves = **38,781** unordered real pairs), dimming every control burst down to the exact count and background levels of **GRB 251115A** (`9,501` net counts across `n6+n7+n8`) and **GRB 251214B** (`2,107` net counts across `n3+n4`) with real Poisson noise, and running the exact 2-Poisson profile-likelihood **same-shape deviance test** (`256 ms`, `62` bins / `61 dof` per band, `stretch = 1` fixed, optimal lag over `±3.07 s`).

![Fermi-GBM dimmed-control false-match landscape, metric-tier false-match rates with likelihood ratios, and real pair vs closest dimmed control burst.](findings/assets/followups/grb-251115a-251214b-lensed/bloom-dimmed-gbm-false-match-rate/fig_bloom_dimmed_null.webp)

### 1. Real-pair calibration & true-lens efficiency
On the exact `256 ms` CTIME light curves (`[-3.0, +12.87] s`, `shift = −0.60 s`, `stretch = 1`), the observed **GRB 251115A vs GRB 251214B** benchmarks closely reproduce Bloom's TTE values:
- **8–50 keV (`ch 0–2`):** `D = 71.9 / 61 dof` (`p = 0.161`), `r = 0.752`, `R = 4.39` (Bloom TTE: `80.0 / 61`, `r = 0.75`).
- **50–300 keV (`ch 3–4`):** `D = 65.5 / 61 dof` (`p = 0.322`), `r = 0.744`, `R = 4.73` (Bloom TTE: `58.3 / 61`, `r = 0.75`).
- **8–300 keV (`ch 0–4`):** `D = 72.8 / 61 dof` (`p = 0.143`), `r = 0.819`, `R = 4.50` (Bloom TTE: `75.2 / 61`, `r = 0.83`).
- **Joint 2-band achromatic (`8–50` + `50–300 keV` with one shared count ratio `R`):** **`D_ach = 137.7 / 123 dof` (`p = 0.172`)**, `R = 4.49`.
- **True-lens self-simulation (`1,000` dimmed Poisson twins of real `GRB 251115A`):** expected `D_ach = 138.2` (`16–84%`: `120.7–154.6`) and `r = 0.845` (`0.813–0.871`). The real pair sits dead-center inside the true-lens distribution, and **`50.0%`** of genuine dimmed twins pass the combined `D_ach ≤ 137.7 & D_all ≤ 72.8 & r ≥ 0.819` benchmark.

### 2. Dimmed-control false-match rates (`38,781` pairs × `3` Poisson seeds = `116,343` trials)
We evaluate both **trigger-aligned** (`[-3, +12.87] s` relative to `T0`, identical to the real pair) and **active-window-aligned** (re-centered on each burst's `3%` flux rise so late-rising bursts are fully contained) frames, optimizing time lag directly by minimum deviance across `±3.07 s`:

| Matching Criterion | Trigger-aligned (`38,781` pairs × 3 seeds) | Active-window (`38,781` pairs × 3 seeds) | True-Lens TPR | Bayes Factor (`TPR / FPR`) |
| :--- | :--- | :--- | :--- | :--- |
| **1. Broadband deviance only** (`D_all ≤ 72.8`) | `3,177 ± 37` (**`8.19%`**) | `3,405 ± 151` (**`8.78%`**) | `82.5%` | `~10×` |
| **2. 2-band achromatic deviance only** (`D_ach ≤ 137.7 & D_all ≤ 72.8`) | `701 ± 49` (**`1.81%`**) | `728 ± 37` (**`1.88%`**) | `53.8%` | `~29–30×` |
| **3. Broadband deviance + correlation** (`D_all ≤ 72.8 & r ≥ 0.819`) | `113 ± 20` (**`0.291%`**) | `152 ± 16` (**`0.391%`**) | `74.1%` | `~190–254×` |
| **4. 2-band achromatic + correlation (all 279 bursts)** | **`24.0 ± 4.5`** (**`0.062%`**) | **`32.7 ± 6.2`** (**`0.084%`**) | **`50.0%`** | **`~594–808×`** |
| **5. Criterion #4 among `≥2`-pulse pairs only** (`7,503–8,128` pairs) | **`0.3 ± 0.5`** (**`0.0044%`**) | **`0.3 ± 0.5`** (**`0.0041%`**) | `50.0%` | **`~11,400–12,200×`** |
| **6. Target-anchored: dimmed controls vs real `GRB 251115A`** (`279 × 10 = 2,790` trials) | **`0 / 2,790`** (`< 0.11%` 95% CL) | **`0 / 2,790`** (`< 0.11%` 95% CL) | `50.0%` | **`> 460×` (95% CL)** |

### 3. Three concrete scientific takeaways
- **Why deviance *alone* is too permissive at `GRB 251214B`'s count level:** Dimming a burst to `2,107` net counts over `62` bins on top of `~430` background counts/bin leaves low per-bin SNR for broad, low-contrast bursts. Pure same-shape deviance therefore accepts **`8.2%–8.8%`** of unrelated dimmed pairs in `8–300 keV` (and **`1.8%–1.9%`** in 2-band achromatic mode) — including completely uncorrelated flat bursts (`r < 0.2`) where noise absorbs the mismatch. Requiring strong temporal correlation (`r ≥ 0.819`, which `50%` of genuine dimmed `251115A` twins still satisfy) cuts the false-match rate by **`~30×`** to **`0.062%–0.084%`**.
- **Blind all-sky search vs pre-localized pair (resolving the "9 of 39,621" question):** In an *unlocalized blind search* over `~39,000` GBM pairs at `GRB 251214B`'s dimmed SNR, **`24–33`** unrelated pairs (more than the parent post's undimmed `9 / 39,621`) match as well as `251115A / 251214B` on Criterion #4 — confirming Bloom's caution that **gamma-ray shape alone cannot prove lensing in an all-sky catalog scan**. Almost all of those `24–33` dimmed impostors, however, are **single-pulse FRED bursts** (`pulses = 1, 1`); among genuine multi-pulse (`≥2` peaks) pairs, the false-match rate collapses to **`0.004%`** (`1` pair across `3` realizations of `~7,500–8,100` pairs).
- **Strong independent evidence once localized:** Because Swift-XRT/UVOT independently localize `GRB 251115A` and `GRB 251214B` to within `0.85″` of each other, the relevant question is the **per-pair conditional false-match probability** given a sky-coincident second burst — not the blind `38,781`-pair trial factor. Conditioned on sky alignment, the 2-band GBM-to-GBM light-curve match delivers a **`~600–800×` independent likelihood ratio** across all `T90 = 8–25 s` bursts (`0.062%–0.084%` per-pair FPR), and **`0 / 2,790`** (`< 0.11%` 95% CL) dimmed real control bursts match `GRB 251115A` directly (the closest positively-correlated dimmed rival, `bn220915218`, achieves only `D_ach = 149.0`, `r = 0.586`). Combined with Bloom's achromatic Band spectral match (`p = 0.56`) and the `0.85″` localization, the gamma-ray case is statistically strong — while optical/NIR spectroscopy (Keck/VLT) and high-resolution imaging (HST/JWST) remain essential for definitive confirmation.
