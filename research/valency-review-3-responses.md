# Responses to Valency Review of version 0.3.0

Review: Valency Review of version 0.3.0, on Valency Hub work 700f5122-dadc-4391-b97b-c44279aecad7
(https://hub.valency.io/publish/review/700f5122-dadc-4391-b97b-c44279aecad7). The review has
12 weaknesses and 12 requested changes, 24 responses in all. The paper changes are on the branch
`valency-review-3` and appear in the next uploaded version.

Each item gives the status chosen on Hub, then the response text as posted.

## Weaknesses

### Weakness 1 (major): Candidate-defined cuts do not yield a calibrated 4.7σ significance
**Status:** You've already changed the work (shown as "Addressed").

We agree. Section 5.2 now states that, because the pair set the three thresholds, 0.031% describes how often unrelated pairs pass these particular cuts and does not account for other combinations of the statistics, so 4.7σ is not a calibrated significance. The abstract now says that both chance estimates use thresholds set by this pair and are not calibrated significances. See Change 1.

### Weakness 2 (major): Joint-score calibration assumes homogeneous light-curve-bin frequencies
**Status:** You've already changed the work (shown as "Addressed").

We agree. Appendix C now states that the joint-score weighting assumes the bin frequencies do not depend on the localization precision or delay of a pair, and that we did not test this. See Change 2.

### Weakness 3 (major): Lens-model example lacks a reproducible solution
**Status:** You've already changed the work (shown as "Addressed").

Section 4.2 now gives a representative solution at z_s = 2 (lens centered on the galaxy, θ_E = 0.699″, mass axis ratio 0.78 at PA 44.5°, γ_ext = 0.023) with its predictions: magnifications +5.07 and −1.92 (ratio 2.64), a separation of 1.29″ and a delay of 29.234 d. The ranges come from fits at z_s = 1.2, 1.5, 2, 2.5, 3 and 4; correcting a transcription error, the shear range is 0.015–0.026. The source position and shear angle of the original fit were not archived, and the paper now says so; it already presents the model as one illustrative geometry. See Change 3.

### Weakness 4 (major): The nine-model sky-cap calculation is not fully specified
**Status:** You've already changed the work (shown as "Addressed").

Appendix C now lists the nine models (source redshifts 1.2, 2 and 4 combined with magnification weights μ_faint^a for a = 0, 1 and 1.5), states that each density is normalized to unit integral over delay, names the code, and states that each model compares a pair with the candidate's score under the same model before the union. See Change 4.

### Weakness 5 (major): Catalog-wide chance estimate relies on an untested control population
**Status:** You explain or answer; nothing needs to change (shown as "Clarified").

The paper states this assumption in Section 5.2 and Appendix A.3, and with this version it also says that 4.7σ is not a calibrated significance. The 281 bright 8–25 s controls cannot be stratified by duration, brightness or detector configuration. See Change 5.

### Weakness 6 (major): Selected UV excess has uncalibrated positional uncertainty
**Status:** You've already changed the work (shown as "Addressed").

We agree. Section 4.1 now states that the 2.4σ offset and the image position used in the lens model are not calibrated. See Change 6.

### Weakness 7 (major): The identical-shape deviance p-values lack an end-to-end calibration
**Status:** You've already changed the work (shown as "Addressed").

We agree. Section 3.1 now states that the p-values use χ² reference distributions not calibrated for the fitted alignment and per-bin amplitudes, and that the 8–50 keV value of 0.05 is only marginally consistent. See Change 7.

### Weakness 8 (major): Dimmed-control tail rate lacks a background-model validation
**Status:** You've already changed the work (shown as "Addressed").

We agree. Appendix A.3 now states that the constant median background omits the time dependence of the real background and the errors from background estimation, and that it was not validated with real off-burst data. Section 5.2 no longer presents the resulting 4.7σ as calibrated. See Change 8.

### Weakness 9 (minor): Seven-band flux ratios lack detector-response corrections
**Status:** You've already changed the work (shown as "Addressed").

We took the second option. Section 3.2 now calls the seven-band values uncorrected count ratios and makes the response-folded fit the principal achromaticity test. See Change 9.

### Weakness 10 (minor): Uncorrected count ratio is used as a physical magnification ratio
**Status:** You've already changed the work (shown as "Addressed").

Section 3.2 now labels 2.64 ± 0.23 as an uncorrected count ratio and states that its interval includes both response-corrected values: the response-folded 2.75 and the catalog peak-flux ratio of 2.66 ± 0.24 added in version 0.3.0. The lens and afterglow calculations therefore cover the response-folded value. See Change 10.

### Weakness 11 (minor): Specify the catalog ranking and scramble procedures
**Status:** You've already changed the work (shown as "Addressed").

Section 2.1 now gives the score, ln B = ln[2/(σ₁² + σ₂²)] − (1 − cos d)/(σ₁² + σ₂²), which is the overlap relative to an isotropic sky prior. It also gives the width of each localization (catalog radius in quadrature with 3.7°, or the radius itself, at least 0.05°, for Swift and LAT positions under 0.5°) and the null: each right ascension redrawn uniformly among the values outside the exclusions at its declination. See Change 11.

### Weakness 12 (minor): Delay uncertainty omits possible response-dependent timing bias
**Status:** You've already changed the work (shown as "Addressed").

We agree. Section 3.1 now states that ±0.02 s assumes identical profiles and does not model shifts from the different detector responses to the evolving spectrum. See Change 12.

## Requested changes

### Change 1: Calibrate the candidate-defined statistic
**Status:** You've already changed the work (shown as "Addressed").

We took the second option: 0.031% is described as the pass rate for thresholds set by this pair, and 4.7σ is no longer presented as a calibrated significance (abstract and Section 5.2). We did not simulate the full procedure end to end for this version.

### Change 2: Test conditional light-curve distributions
**Status:** You've already changed the work (shown as "Addressed").

We stated the assumption explicitly (Appendix C). The controls are too few to stratify by localization, duration and count level, so we did not recompute the joint score.

### Change 3: Report a complete representative lens solution
**Status:** You've already changed the work (shown as "Addressed").

We report the archived z_s = 2 solution and its predictions (Section 4.2) and explain the ranges. The source position and shear angle were not archived, so the paper states that the geometry cannot be reproduced in full and treats it as illustrative.

### Change 4: Specify and release the delay-model calculation
**Status:** You've already changed the work (shown as "Addressed").

Done: the nine combinations, the cosmology, the normalization, the model-matched threshold and the code (analysis/windowed_trials.py and analysis/catalog_bounds.py) are now given in Appendix C. The lens-population weighting (early-type velocity function, optical-depth weighting of lens redshift) was already described there.

### Change 5: Test the population dependence of the false-match rate
**Status:** You explain or answer; nothing needs to change (shown as "Clarified").

We cannot stratify the 281 controls, so the dependence stays a stated assumption. With this version, the 4.7σ estimate is no longer presented as calibrated, which limits how much rests on it.

### Change 6: Calibrate astrometry with injection and recovery
**Status:** You've already changed the work (shown as "Addressed").

We did not run injections for this version. The paper now states that the offset significance and the lens-model image position are uncalibrated.

### Change 7: Calibrate the shape tests under the identical-profile hypothesis
**Status:** You've already changed the work (shown as "Addressed").

We qualified the p-values as nominal and the 8–50 keV result as marginal (Section 3.1) rather than simulating the calibration for this version.

### Change 8: Validate the background treatment with real off-burst data
**Status:** You've already changed the work (shown as "Addressed").

We qualified the background model in Appendix A.3 rather than injecting into off-burst data for this version.

### Change 9: Correct the seven-band ratios or qualify their interpretation
**Status:** You've already changed the work (shown as "Addressed").

Done with the second option: the four-band response-folded test is the principal result, and the seven-band values are labeled uncorrected count ratios.

### Change 10: Use a response-calibrated ratio
**Status:** You've already changed the work (shown as "Addressed").

We label 2.64 as an uncorrected count ratio. We kept 2.64 ± 0.23 in the lens and afterglow calculations because its interval includes the response-folded 2.75 and the catalog ratio of 2.66, so the conclusions do not change.

### Change 11: Document the ranking and null simulation
**Status:** You've already changed the work (shown as "Addressed").

Done: the score equation, the isotropic sky prior, the width conversion and the right-ascension redraw with exclusions are now in Section 2.1, with the code in analysis/original_sky_selection.py.

### Change 12: Calibrate response-dependent timing shifts
**Status:** You've already changed the work (shown as "Addressed").

We took the second option and qualified ±0.02 s as conditional on the identical-profile approximation (Section 3.1).
