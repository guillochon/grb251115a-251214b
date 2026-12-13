---
parent: grb-251115a-251214b-lensed
id: josh-bloom-gbm-reanalysis
title: "GRB 251115A / 251214B lensing claim: comments and a GBM-vs-GBM reanalysis"
kind: follow-up
author: "Josh Bloom"
date: "2026-12-11"
summary: >-
  Independent Fermi GBM-vs-GBM reanalysis and review comments: within GBM, GRB 251214B is consistent with a
  fainter copy of GRB 251115A (one shared spectral shape fits both, flux ratio 2.75 [2.56–2.98], stretch
  1.01 ± 0.03), with caveats and Keck/HST/JWST follow-up plan.

images:
  figures:
    - src: findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig1_gbm_light_curves_by_band.webp
      caption: "GBM light curves overlaid (NaI n6+n7+n8 vs n3+n4, 256 ms bins): 8–50 keV (p = 0.05), 50–300 keV (p = 0.57), and 300–1000 keV (no burst signal in either event)."
    - src: findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig2_flux_ratio_by_energy_band.webp
      caption: "Flux ratio by energy band, whole burst (ratio of GBM counts, corrected for each burst's detector response) vs joint spectral fit (2.74) and SkyDex post (2.64 ± 0.23)."
    - src: findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig3_joint_spectral_fit_band_model.webp
      caption: "One spectral shape fits both bursts: shared Band model (Epeak 41 keV, α −0.82, β −2.17, p = 0.56), only the normalization differs."

evidence:
  - label: Shared Band spectral fit
    value: "α = −0.82, Epeak = 41 keV (34–47), β = −2.17; ΔPG-stat = 2.06 for 3 params (p = 0.56, sim 0.62)"
  - label: Response-corrected flux ratio
    value: "2.75 (2.56–2.98) overall; 2.77 (8–50 keV) & 2.99 (50–300 keV); 4-band constant fit χ² = 5.8/3 (p = 0.12)"
  - label: GBM-vs-GBM stretch (n8 vs n4)
    value: "1.014 ± 0.026 (p = 0.56 for s = 1); all NaI: 0.959 ± 0.023 (p = 0.08); shift −0.61 ± 0.07 s"
  - label: Recommended confirmation
    value: "Short HST/WFC3 or JWST/NIRCam DDT exposure for lensed host counter-image + Keck spectrum before Sun gap (~1 mo)"
---

*Submitted verbatim with permission from Josh Bloom (UC Berkeley) (`grb-251115A-251214B-comments-and-gbm-reanalysis.pdf`, 11 December 2026).*

This is a big result if it holds up. Part 1 gives my comments so far on the [SkyDex post](https://skydex.org/grb-251115a-251214b-lensed); I am still reading. Part 2 is an independent test using Fermi GBM data for both bursts. Within GBM, GRB 251214B is consistent with a fainter copy of GRB 251115A: one spectral shape fits both bursts, and the flux ratio is 2.75 (2.56–2.98) with no significant trend in energy.

## Part 1. Comments for the authors

### An independent check: GBM against GBM

- **Fermi GBM also triggered on GRB 251214B.** The post compares Swift-BAT with GBM, but both bursts can be compared within GBM alone.
- **BAT against GBM is apples to pears, even in the same energy range.** The spectral responses differ, and raw counts are deceiving. GBM against GBM is much stronger, since many of the systematics go away.
- **Results so far support the claim.** The stretch is 1.01 ± 0.03, the flux ratio is about 2.8 in both energy bands, and neither burst is detected above 300 keV. One spectral shape fits both bursts. Details are in Part 2.
- **This is strong independent evidence.** The chance-match rate from unrelated GBM pairs is still to be measured.

### Claims I would soften

- **The X-ray "pre-registration" is overstated.** Most of the sources are not well detected in the [Swift-XRT tiled products](https://www.swift.ac.uk/xrt_products/TILED_GRB00140/). For the sources quoted, the flux ratio is consistent with 1.
- **"1.6 parts-per-billion time-delay cosmography (H₀)" is technically correct but misleading.** It does not mean H₀ will be measured to that precision. H₀ needs a model of the lens galaxy and the flux ratios, which will always add a floor at the 1% level.
- **One event is not a cosmology program.** You would want many lensed events, and there is basically this one, or none, in 50 years of GRB science. Lensed FRBs and gravitational-wave events will be found more often, and a lensed FRB will be far more sensitive.
- **"Fundamental Physics & Lorentz Invariance" will not hold up as new.** Lensed quasars already give some constraints, and the energies here are not too different. A single Fermi event with GeV or TeV emission and X-ray emission arriving together already probes the vacuum birefringence regimes.
- **What is the new science?** The detection itself is very cool. I am still trying to work out what it adds beyond that.

### Context on earlier lensing claims

- **A good reference on prior claims is [arXiv:2503.19977](https://arxiv.org/abs/2503.19977).** Most earlier claims have short delays, which point to dark matter substructure, or delays near one year, which is strange.
- **A one-month delay is what you would expect.** That is pretty standard for a galaxy-scale lens.

### Follow-up I would do now

- **Space imaging is the right confirmation.** The post's plan for a short HST/WFC3 or JWST/NIRCam Director's Discretionary exposure, to image the lensed host counter-image at Image 1, is exactly what I would do.
- **Get a Keck spectrum before the field goes behind the Sun.** Only about one month of visibility is left. Put a slit over the elliptical at a few position angles and hope for emission lines from the lensed background host.

### Review offer

If you put this into journal-style format, we can run it through our AI reviewer. It is a large harness of agents that are each good at different things.

---

## Part 2. GBM-vs-GBM test of the lensing claim

Within Fermi GBM, GRB 251214B is consistent with a fainter copy of GRB 251115A. One spectral shape fits both bursts as well as separate shapes do, and the flux ratio is 2.75 (2.56–2.98) with no significant trend in energy. The false-match rate from unrelated GBM pairs has not been measured, so these results show consistency with lensing, not how unlikely a chance match is.

All data are public GBM trigger files from HEASARC (triggers bn251115139 and bn251214377). GBM team values quoted for comparison are from [GCN 42792](https://gcn.nasa.gov/circulars/42792) and [GCN 43120](https://gcn.nasa.gov/circulars/43120).

### For and against lensing

**For lensing**

- **Spectra match.** A shared spectral shape fits as well as free shapes in every interval and model (p = 0.15–0.94). The preliminary Epeak split of 36 vs 1280 keV comes from fitting different models to different intervals. Refit the same way, both bursts give a Band Epeak near 35 keV.
- **Flux ratio is flat in energy.** It is 2.77 (2.55–3.03) at 8–50 keV and 2.99 (2.57–3.55) at 50–300 keV. Both agree with the post's 2.64 ± 0.23.
- **No stretch needed.** The best single-detector pair gives a stretch of 1.01 ± 0.03, and a shift of −0.61 ± 0.07 s between trigger times.
- **Light-curve residuals look like noise.** The same-shape test passes in each band (p = 0.05–0.80), and the correlation is as high as noise allows for identical shapes.
- **Same spectral evolution.** Epeak falls from about 140 keV in pulse 1 to about 39 keV in pulse 2 in the shared fits, and each burst alone agrees.
- **Lags agree.** Soft photons lag by 131 ms (99–163) in 251115A and 235 ms (136–328) in 251214B.

**Against lensing, or not yet settled**

- **Nothing here contradicts lensing, but the test is weak for the faint image.** GRB 251214B has about 2,100 net counts. Its own power-law index is known to ±0.07 and its Epeak only to 13–50 keV.
- **Mild tensions, none significant.** Summing all detectors gives a stretch of 0.96 ± 0.02 (p = 0.08). The 8–50 keV shape test has p = 0.05 at 256 ms. Pulse 2 at 100–300 keV has a flux ratio of 1.2 (0.8–2.0), 1.7σ below the mean.
- **No test above 300 keV.** Neither burst is detected at 300–1000 keV or in the BGO detectors.
- **Chance-match probability is unmeasured.** Two-pulse bursts with soft spectra are common, and the false-match rate has not yet been run.

### Detectors and backgrounds

GRB 251115A is seen by three well-placed NaI detectors and GRB 251214B by two. Angles are computed for the Swift-XRT position (RA 330.211°, Dec −9.163°), which lies inside the LAT error circle of 251115A.

| | GRB 251115A | GRB 251214B |
| :--- | :--- | :--- |
| NaI detectors used (angle to source) | n8 (16.5°), n7 (30.5°), n6 (54.1°) | n4 (12.4°), n3 (55.6°) |
| BGO detector used (angle) | b1 (61.2°) | b0 (67.3°) |
| Source direction in spacecraft frame (zenith, azimuth) | 73.8°, 239.9° | 97.1°, 292.8° |
| Net counts, 8–300 keV, whole burst | 8,863 ± 194 | 2,101 ± 154 |
| Background | Linear in time, T0 − 120 to −15 s and +40 to +200 s | Same |

For 251214B, n8 sits at 56.5° but shows no burst signal, so it is left out. Every light-curve result is repeated with the best-placed pair alone, n8 for 251115A and n4 for 251214B.

The raw count ratio with all detectors is 4.2, because 251115A has more detector area pointed at it. Folding one spectrum through each burst's responses gives a correction of 0.67, which turns counts into the flux ratios quoted here. For n8 versus n4 the correction is 1.05.

### Light curves by band

GRB 251214B scaled up by the fitted ratio overlays GRB 251115A in both bands that carry signal, and the residuals scatter like noise.

![GBM light curves overlaid (NaI n6+n7+n8 vs n3+n4, 256 ms bins): 8–50 keV (p = 0.05), 50–300 keV (p = 0.57), and 300–1000 keV (no burst signal in either event).](findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig1_gbm_light_curves_by_band.webp)

| Band | Flux ratio, all detectors | Flux ratio, n8 vs n4 | Same-shape test, 256 ms bins | Correlation r | r expected for identical shapes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 8–50 keV | 2.77 (2.55–3.03) | 2.86 (2.59–3.16) | deviance 80.0 for 61 dof, p = 0.05 | 0.75 | 0.79 (0.75–0.83) |
| 50–300 keV | 2.99 (2.57–3.55) | 2.65 (2.24–3.21) | 58.3 for 61, p = 0.57 | 0.75 | 0.76 (0.70–0.80) |
| 300–1000 keV | No signal: 37 ± 54 and 1 ± 34 net counts | No signal | 52.1 for 61, p = 0.78 | −0.15 | 0.04 |
| 8–300 keV | 2.83 (2.63–3.06) | 2.80 (2.58–3.06) | 75.2 for 61, p = 0.10 | 0.83 | 0.86 (0.83–0.89) |

Ranges are 68% intervals. The flux ratio is the ratio of background-subtracted counts over the whole burst, corrected for detector response. The same-shape test gives both bursts one free amplitude per time bin and one overall ratio. At 64 ms bins it gives p = 0.30, 0.10 and 0.35 for 8–50, 50–300 and 8–300 keV. The post's r = 0.966 compares BAT with GBM, where noise is lower, so it is not comparable with r here.

### Stretch and shift, 8–300 keV

| Detector set | Stretch | p for stretch = 1 | Shift with stretch fixed at 1 |
| :--- | :--- | :--- | :--- |
| n8 vs n4 | 1.014 ± 0.026 | 0.56 | −0.61 ± 0.07 s |
| All NaI used | 0.959 ± 0.023 | 0.08 | −0.64 ± 0.05 s |

Lensing predicts a stretch of exactly 1. The errors come from 400 simulations of two identical light curves at these count levels. GBM alone cannot reach the post's quoted precision of ±0.0015. All band results above use stretch 1 and a shift of −0.60 s.

**Finer energy split.** In four bands from 8 to 300 keV the flux ratio scatters between 2.3 and 3.9. A constant ratio fits with χ² = 5.8 for 3 dof (p = 0.12). Split further by pulse, eight cells give χ² = 5.7 for 7 dof (p = 0.58). The 8–300 keV ratio is 3.06 (2.82–3.36) in pulse 1 and 2.78 (2.45–3.20) in pulse 2.

![Flux ratio by energy band, whole burst (ratio of GBM counts, corrected for each burst's detector response) vs joint spectral fit (2.74) and SkyDex post (2.64 ± 0.23).](findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig2_flux_ratio_by_energy_band.webp)

### Joint spectral fits

One shared spectral shape, with only the normalization free, fits both bursts as well as separate shapes do. This is the deciding step, and it does not reject lensing.

![One spectral shape fits both bursts: shared Band model (Epeak 41 keV, α −0.82, β −2.17, p = 0.56), only the normalization differs.](findings/assets/followups/grb-251115a-251214b-lensed/josh-bloom-gbm-reanalysis/fig3_joint_spectral_fit_band_model.webp)

**Whole burst** (251115A: T0 − 0.5 to +12.0 s; 251214B: T0 − 1.1 to +11.4 s, the same interval after the −0.60 s shift)

| Model | GRB 251115A alone | GRB 251214B alone | Shared shape | Fit penalty for sharing | p, χ² (simulated) | Flux ratio |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Power law | index −1.87 (−1.89 to −1.86) | index −1.93 (−2.01 to −1.87) | index −1.88 | 0.66 for 1 parameter | 0.42 (0.38) | 2.74 (2.54–2.96) |
| Cutoff power law | index −1.45, Epeak 77 keV (70–86) | index −1.84, Epeak 147 keV (60 to unbounded) | index −1.49, Epeak 80 keV (72–89) | 3.19 for 2 | 0.20 (0.21) | 2.76 (2.56–2.98) |
| Band | α −0.83, Epeak 43 keV (36–50), β −2.19 (−2.29 to −2.12) | α −0.87, Epeak 28 keV (13–50), β −2.04 (−4.9 to −1.92) | α −0.82, Epeak 41 keV (34–47), β −2.17 | 2.06 for 3 | 0.56 (0.62) | 2.74 (2.55–2.97) |

The fit penalty is the rise in the fit statistic (PG-stat) when the two bursts must share a shape. Simulated p-values come from 300 fake data sets drawn from the shared fit. The shared Band fit has a statistic of 798 for 796 degrees of freedom, against 851 for the power law.

**By interval, Band model**

| Interval (251115A time) | Shared Epeak | Fit penalty, 3 parameters | p | Flux ratio |
| :--- | :--- | :--- | :--- | :--- |
| Whole burst, −0.5 to +12.0 s | 41 keV (34–47) | 2.06 | 0.56 | 2.74 (2.55–2.97) |
| Pulse 1, −0.5 to +3.5 s | 128 keV (105–147) | 2.91 | 0.41 | 3.17 (2.90–3.50) |
| Pulse 2, +4.0 to +8.0 s | 35 keV (31–38) | 2.86 | 0.41 | 2.71 (2.40–3.10) |
| GBM team's own intervals, not time-matched | 34 keV (24–42) | 0.41 | 0.94 | Not comparable |

Power-law and cutoff power-law models give p = 0.15–0.73 in the same intervals. Using only n8 and n4 with their BGOs, or only NaI detectors, changes no conclusion (whole-burst p = 0.20–0.99, flux ratio 2.66–2.76).

**Why the preliminary fits disagreed.** The GBM team fit a Band function to 251115A and a cutoff power law to 251214B, over different intervals. I reproduce both: Band Epeak 35 keV (22–44) and β −2.11 for 251115A, and a cutoff power-law index of −1.81 for 251214B. For 251214B the cutoff energy is unconstrained (82 keV to several MeV), so its 1280 keV Epeak carries no weight. A Band fit to 251214B gives Epeak 35 keV (18–89) and β −2.04, the same as 251115A.

### Spectral lags

Both bursts show soft photons arriving later, and the two lags agree within errors. The 300–1000 keV band has no signal, so 50–300 keV is the highest usable band.

| Bands compared | Interval | GRB 251115A lag | GRB 251214B lag | Difference, 95% range |
| :--- | :--- | :--- | :--- | :--- |
| 8–50 vs 50–300 keV | Whole burst | +131 ms (+99 to +163) | +235 ms (+136 to +328) | −328 to +121 ms |
| 8–50 vs 50–300 keV | Pulse 1 | +144 ms (+108 to +180) | +345 ms (+184 to +546) | −755 to +145 ms |
| 8–50 vs 50–300 keV | Pulse 2 | +41 ms (+6 to +84) | +171 ms (+49 to +274) | −351 to +274 ms |
| 25–50 vs 100–300 keV | Whole burst | +146 ms (+95 to +195) | +312 ms (+159 to +492) | −2.0 to +2.2 s |

Lags are the peak of the cross-correlation at 64 ms binning, with 68% ranges from 2,000 Poisson resamplings. The post's values (+82 ± 66 ms and −7 ± 272 ms) are consistent with these. For 251214B the errors are too wide for the lag to add much weight either way.

### False-match rate

This step has not yet produced a number. The post's "9 of 39,621 pairs" figure is neither confirmed nor replaced.

- **Done:** a control list of 282 GBM bursts with T90 of 8–25 s and fluence above 7×10⁻⁶ erg/cm², and CTIME light curves for nearly all of them.
- **Not done:** dimming each control to this pair's count levels, running the same-shape test on every pair, and counting pairs that match as well as this one.
- **Why it matters:** if 9 of 39,621 unrelated pairs match this well, a search over that many pairs expects about 9 chance matches. The shape match then adds little, and the case rests on the position coincidence.

### Caveats

- **Detector geometry differs.** 251214B arrived 97° from the LAT boresight, below the spacecraft's detector plane. Flux ratios depend on the archive response files being right at that angle.
- **Intervals drive the fluence ratio.** The GBM catalog files give fluences of 3.62×10⁻⁶ and 8.1×10⁻⁷ erg/cm² over different intervals, a ratio of 4.5. Only time-matched intervals give the 2.75 quoted here.
- **Backgrounds are simple.** A linear fit in time is used for both bursts. Moving the background of 251214B by ±1σ changes the flux ratios by less than 2%.
- **Many comparisons.** About 30 band, pulse and model comparisons were made, so one or two results near p = 0.05 are expected by chance.
