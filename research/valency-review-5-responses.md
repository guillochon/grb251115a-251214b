# Responses to Valency Review of version 0.6.0

Review: Valency Review of version 0.6.0, on Valency Hub work 700f5122-dadc-4391-b97b-c44279aecad7
(https://hub.valency.io/publish/review/700f5122-dadc-4391-b97b-c44279aecad7). The review has
12 weaknesses and 12 requested changes, 24 responses in all. In this round the paper is left as it
is: each response explains why the current text is adequate. Version 0.6.0 was published as is; the
SIS delay range of Weakness 9 was corrected to 32–79 d afterwards in the repository only.

Each item gives the status chosen on Hub, then the response text as posted.

## Weaknesses

### Weakness 1 (major): Dimmed-control source profiles are insufficiently specified
**Status:** Clarified

The construction is fixed in the cited code and is the same as in the original test. Each control background is a linear fit to the count rate from −120 to −15 s and from 40 to 200 s. Negative background-subtracted bins are set to zero before scaling, so every Poisson mean is the median background plus a nonnegative source term. Each profile is normalized to the target net counts over the same 62-bin window used in the test. Because the paper already presents the 0.031% rate as conditional on this simulation model and not as a calibrated significance, we do not think a second profile construction changes any conclusion.

### Weakness 2 (major): The illustrative lens solution cannot be independently verified
**Status:** Clarified

We agree that the solution cannot be verified, and the paper says so: it states that the source position and shear angle were not archived, that the geometry cannot be reproduced in full, and that the solution is an illustration, not an independently verified solution. The model has seven free parameters for six observables, so its only role is to show that a plausible galaxy-scale lens can match the observables. No result depends on it. The 1.29″ model separation lies within the 1.10″ ± 0.44″ measurement, which the paper describes as illustrative because Image 1 is tentative.

### Weakness 3 (major): False-match rate is not validated against real background variability
**Status:** Clarified

The paper states this limitation where the rate is defined, and states that the 0.031% rate and the chance estimates built on it are conditional on the constant background model. The abstract describes both chance estimates as retrospective and not calibrated significances, and the conclusions rest on the pair being a candidate, not on a significance. We think stating the condition is the appropriate treatment for a candidate paper; injections into real off-burst data are left for the end-to-end calibration proposed in Section 5.4.

### Weakness 4 (major): Finite-count noise in control templates is not characterized
**Status:** Clarified

The templates are the background-subtracted control light curves, scaled down to the counts of the two bursts. The controls were selected with fluences of at least 7 × 10⁻⁶ erg cm⁻², about twice that of GRB 251115A, so scaling reduces their own noise below the Poisson noise drawn at the target levels, most strongly for the fainter burst (2,107 counts). The same treatment underlies the original published test, and the paper presents the resulting rate as a conditional plug-in estimate, not a calibrated significance.

### Weakness 5 (major): UVOT false-positive rate is not calibrated for the galaxy environment
**Status:** Clarified

The paper treats the UVOT excess as a tentative identification of Image 1 throughout, and it also notes that the excess is brighter than lensing allows if the afterglow kept fading. The 1.2–2.5% rate is reported as an estimate from random positions in the same frame, and no conclusion depends on the excess being real. The lens model and the distance scale are described as illustrative for the same reason.

### Weakness 6 (minor): Response-dependent timing bias is not bounded
**Status:** Clarified

The paper labels the ±0.02 s uncertainty as statistical only and names the unmodeled response effect. As the review notes, any such bias is negligible on the scale of the 29.2 d delay. Section 5.3 also shows that the 20 ms timing uncertainty is negligible next to the flux-ratio and lens-model terms in any time-delay distance, so a bias of comparable size would not change any result.

### Weakness 7 (minor): Shared-spectrum p-value lacks null calibration
**Status:** Clarified

The p-value is calibrated. In the joint GBM analysis, 300 data sets simulated from the shared Band fit through both bursts' responses and refitted with tied and untied shapes give p = 0.62, close to the asymptotic 0.56. The paper quotes the asymptotic value, and both lead to the same conclusion that tying the shapes does not significantly worsen the fit.

### Weakness 8 (minor): November spectral fits assume the December source position
**Status:** Clarified

The December afterglow lies 2.1′ from the center of the 0.36° LAT error circle of GRB 251115A, so any position allowed by the LAT localization is within about 0.4° of the assumed one. The GBM responses vary on scales of degrees (the GBM localization systematic alone is 3.7°), so the change is far below the statistical uncertainties. Restricting the fits to the two face-on detectors (n8 and n4) with their BGO detectors, or to the NaI detectors only, also leaves the conclusions unchanged (p = 0.20–0.99, flux ratio 2.66–2.76).

### Weakness 9 (minor): SIS delay comparison omits its assumptions
**Status:** Clarified

The SIS comparison uses the paper's adopted cosmology (flat ΛCDM, H₀ = 70 km s⁻¹ Mpc⁻¹, Ωm = 0.3), z_l = 0.70, a 1.1″ separation and the flux ratio of 2.64, which fixes the source offset at 0.45 Einstein radii. With these inputs we recomputed 32 d for z_s = 3 and 79 d for z_s = 1. The quoted upper end of 95 d is therefore too high. The sentence only claims that the delay is comparable in scale to the observed 29.2 d, which holds for either endpoint.

### Weakness 10 (minor): Catalog interval differences do not by themselves explain the fluence ratio
**Status:** Clarified

The catalog fluences are given for context. They integrate each burst over its own catalog interval and model, and the sentence points to the matched-interval measurement that the paper uses. The ratio of 2.75 over matched intervals, together with the catalog peak-flux ratio of 2.66 ± 0.24 in the same table, is the comparison relevant to lensing.

### Weakness 11 (minor): SPHEREx predictions lack a quantified galaxy-subtraction uncertainty
**Status:** Clarified

The paper gives the prediction as a range because the color of the galaxy is uncertain, and its conclusion is correspondingly weak: SPHEREx neither detects nor rules out Image 1, and only the brighter predictions are disfavored. The faint end of the range fits as well as no transient. A conclusion that already makes no claim of detection or exclusion does not depend on the exact subtraction.

### Weakness 12 (minor): Separate lens kinematics from line-of-sight convergence constraints
**Status:** Clarified

The sentence lists two required constraints, the mass normalization of the lens and the line-of-sight convergence, and gives stellar kinematics as an example of a constraint; it does not claim that kinematics measure the external convergence. We agree that the latter needs separate information, such as galaxy counts or weak lensing, and the point is noted for any future time-delay analysis of this system.

## Requested changes

### Change 1: Document and test the source-profile construction
**Status:** Clarified

The background estimate (linear fit to −120 to −15 s and 40 to 200 s), the normalization window (the 62 test bins) and the clipping of negative bins are fixed in analysis/ctime_trials.py and the archived script it calls. We did not recompute the rate with an alternative construction; the paper presents the rate as conditional on this simulation model.

### Change 2: Recompute and document the lens fit
**Status:** Clarified

The fit cannot be reconstructed because the source position and shear angle were not archived. The paper already takes the alternative requested here: it presents the solution as an illustration, not an independently verified solution, and states that it cannot be reproduced in full.

### Change 3: Validate the control rate with real backgrounds
**Status:** Clarified

We did not inject the controls into off-burst data. The paper states that the rate and the chance estimates are conditional on the constant background model, and it does not present them as calibrated significances.

### Change 4: Document and test template-noise treatment
**Status:** Clarified

The templates are background-subtracted control light curves with negative bins clipped, scaled down from controls with at least twice the fluence of GRB 251115A. We did not rerun the rates with noise-aware templates; the paper presents the resulting rate as a conditional estimate.

### Change 5: Calibrate the targeted UVOT search
**Status:** Clarified

We did not repeat the search at galaxy-matched positions. The paper treats the UVOT excess as a tentative identification, and no conclusion depends on it.

### Change 6: Calibrate the response-dependent delay bias
**Status:** Clarified

The paper labels the delay uncertainty as statistical only. A bias of tens of milliseconds is negligible for the 29.2 d delay and for the distance estimate, where the flux-ratio and lens-model terms dominate.

### Change 7: Calibrate the spectral likelihood-ratio test
**Status:** Clarified

This calibration exists: 300 simulations from the shared Band fit, refitted with tied and untied shapes, give p = 0.62, consistent with the asymptotic 0.56 quoted in the paper.

### Change 8: Check response sensitivity to November position
**Status:** Clarified

The LAT localization allows offsets of at most about 0.4° from the assumed position, well below the angular scale on which the GBM responses change. Fits restricted to the face-on detectors, or to NaI only, give the same conclusions (p = 0.20–0.99, flux ratio 2.66–2.76).

### Change 9: Specify the SIS calculation inputs
**Status:** Clarified

The inputs are the adopted cosmology (H₀ = 70 km s⁻¹ Mpc⁻¹, Ωm = 0.3), z_l = 0.70, a 1.1″ separation and the flux ratio 2.64. They give 32 d at z_s = 3 and 79 d at z_s = 1, so the upper endpoint should read 79 d rather than 95 d. The comparison with the observed 29.2 d is unchanged.

### Change 10: Quantify or qualify the interval explanation
**Status:** Clarified

The catalog fluences are context only. The paper's ratio comes from matched intervals and agrees with the catalog peak-flux ratio of 2.66 ± 0.24 given in the same table.

### Change 11: Propagate the galaxy spectral uncertainty
**Status:** Clarified

The paper already presents the SPHEREx predictions as a range reflecting the uncertain galaxy color, and draws only the conditional conclusion that the brighter predictions are disfavored.

### Change 12: Identify separate sources of constraints
**Status:** Clarified

The sentence gives stellar kinematics as one example of the independent constraints required, and we agree that the line-of-sight convergence needs separate information, such as calibrated galaxy counts or weak lensing.
