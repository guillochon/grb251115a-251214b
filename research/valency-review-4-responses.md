# Responses to Valency Review of version 0.5.0

Review: Valency Review of version 0.5.0, on Valency Hub work 700f5122-dadc-4391-b97b-c44279aecad7
(https://hub.valency.io/publish/review/700f5122-dadc-4391-b97b-c44279aecad7). The review has
12 weaknesses and 12 requested changes, 24 responses in all. The paper changes are on the branch
`valency-review-4`.

Each item gives the status chosen on Hub, then the response text as posted.

## Weaknesses

### Weakness 1 (major): Catalog radii are used as Gaussian widths without containment conversion
**Status:** Addressed

We agree. Section 2.1 now states that the Swift and LAT radii are 90% containment radii (2.15 standard deviations per coordinate for a circular Gaussian) that enter the score without conversion, so the score is the historical ranking statistic for broadened localizations rather than the Bayes factor of the stated containment regions. It also says that we did not recompute the ranking with converted radii. See Change 1.

### Weakness 2 (major): Dimmed-control tail rate lacks a realistic background validation
**Status:** Addressed

Appendix A.3 now states explicitly that the 0.031% rate and the chance estimates built on it are conditional on the constant background model, which was not validated with real off-burst data. See Change 2.

### Weakness 3 (major): Uncorrected count ratio is propagated as a magnification ratio
**Status:** Addressed

Section 3.2 now states that the uncertainty of 2.64 ± 0.23 is statistical, includes no detector-response correction, and that the lens quantities derived from it share this limitation. See Change 3.

### Weakness 4 (major): Delay uncertainty omits possible detector-response bias
**Status:** Addressed

We took the second option offered in Change 4: Section 3.1 now labels the ±0.02 s uncertainty as statistical only.

### Weakness 5 (major): The illustrative lens solution cannot be reproduced
**Status:** Addressed

We cannot recover the unarchived source position and shear angle. Section 4.2 now says that the original fits reproduced the images (rather than that the model reproduces them), names the LS DR10 catalog center used for the lens, and presents the solution as an illustration that such a lens exists, not as an independently verified solution. See Change 5.

### Weakness 6 (minor): Maximum-score probability is mislabeled as a trials factor
**Status:** Addressed

Done: the table caption now calls 0.57 the null probability that the maximum positional score reaches the observed value, and states that it is not a trials correction and that multiplying it by the other factors does not correct for the search.

### Weakness 7 (minor): Reconcile the two afterglow–galaxy offsets
**Status:** Addressed

The two ranges measure different things. The X-shooter values (0.55″–0.76″) separate two point-source components, the northeastern of which follows the light-weighted galaxy emission in each band. The smaller values (0.36″ in FORS2 and 0.50″ in LS DR10) run from the UVOT afterglow position to the centers of exponential-disk fits. Section 4.2 now says so, and the lens model uses the LS DR10 catalog center. See Change 7.

### Weakness 8 (minor): Afterglow offset in effective radii is inconsistent with the stated radius
**Status:** Addressed

Each offset was normalized by the effective radius fitted in its own image (about 0.8″ in FORS2 and 0.75″ in LS DR10), not by the catalog value of 0.70″ used in the figure. Section 4.2 now pairs each offset with its radius: 0.36″ is 0.45 r_e and 0.50″ is 0.67 r_e.

### Weakness 9 (minor): Chandra detection would not uniquely identify the November X-ray source
**Status:** Addressed

We agree. Section 5.4 now says that a detection would show that a persistent source contributes to Source 4, although a November transient could still be present, and that a nondetection would strengthen, but not establish, the transient interpretation.

### Weakness 10 (minor): Shared spectral-shape test does not establish goodness of fit
**Status:** Addressed

Section 3.2 now states that the p = 0.56 test compares models, reports the absolute statistic of the shared fit (PG-stat 798 for 796 degrees of freedom) with the caveat that its distribution is not calibrated, and rephrases the pulse-resolved result as tying the shapes within each pulse not being disfavored (p = 0.41). See Change 10.

### Weakness 11 (minor): Uncertainty in the primary control rate is not propagated
**Status:** Addressed

Done. The burst-level bootstrap already existed for the matched-lag rate. Appendix A.3 now reports its 95% interval, 0.014–0.057%, and Section 5.2 gives the corresponding range of 4.6–4.9σ alongside the 4.7σ point estimate.

### Weakness 12 (minor): Matched-lag control test lacks key procedural definitions
**Status:** Addressed

Appendix A.3 now gives the two-band deviance formula, with per-bin source amplitudes profiled analytically, the median background and the ratio R fixed for lag selection and fitted for the cuts. It also explains that the brighter burst keeps one 62-bin window while each lag takes a different 62-bin window from a longer series of the fainter burst, so no bins are padded. See Change 12.

## Requested changes

### Change 1: Distinguish the historical score from a containment-calibrated comparison
**Status:** Addressed

We labeled the score as the historical ranking statistic and stated the missing containment conversion (Section 2.1). We did not recompute the ranking with converted radii for this version.

### Change 2: Validate the control rate with realistic backgrounds
**Status:** Addressed

We did not repeat the simulations with real off-burst backgrounds. Appendix A.3 now states that the rate and the chance estimates are conditional on the constant background model.

### Change 3: Propagate a response-corrected flux ratio
**Status:** Addressed

We kept 2.64 ± 0.23 and stated that its uncertainty is statistical and excludes a response correction (Section 3.2). The all-NaI response-folded ratio, 2.75 (2.56–2.98), differs by 4%, within that uncertainty, so we did not rerun the lens and distance calculations.

### Change 4: Calibrate response-induced timing shifts
**Status:** Addressed

Done with the second option: the ±0.02 s interval is now labeled as statistical only.

### Change 5: Provide a complete reproducible lens solution
**Status:** Addressed

We did not rerun the fit. The paper now presents the archived solution as an illustration, not an independently verified solution, and states that the source position and shear angle were not archived.

### Change 6: Correct the table caption
**Status:** Addressed

Done as suggested.

### Change 7: Document the positional solutions
**Status:** Addressed

Section 4.2 now explains the difference between the X-shooter point-source separations and the offsets from the exponential-disk centers, gives the FORS2 and LS DR10 offsets separately, and names the LS DR10 catalog center as the lens center.

### Change 8: Specify the radii used for the normalized offsets
**Status:** Addressed

Done: each offset is now paired with the radius fitted in its image.

### Change 9: Qualify the Chandra interpretation
**Status:** Addressed

Done: the paper now says a detection may reveal contamination and a nondetection strengthens, but does not establish, the transient interpretation.

### Change 10: Assess absolute fit of the shared spectral model
**Status:** Addressed

We report the absolute statistic of the shared fit (PG-stat 798 for 796 degrees of freedom) and state that its distribution is not calibrated. We did not simulate its distribution for this version.

### Change 11: Bootstrap the same-lag-grid estimate
**Status:** Addressed

Done: the burst-level bootstrap gives 0.014–0.057% and 4.6–4.9σ, now reported in Appendix A.3 and Section 5.2.

### Change 12: Specify the matched-lag calculation
**Status:** Addressed

Done: the deviance, the fixed and fitted parameters, the window and edge handling and the background are now in Appendix A.3, with the code in analysis/ctime_trials.py.
