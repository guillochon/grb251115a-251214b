# Responses to Valency Review of version 0.2.0

Review: Valency Review of version 0.2.0, on Valency Hub work 700f5122-dadc-4391-b97b-c44279aecad7
(https://hub.valency.io/publish/review/700f5122-dadc-4391-b97b-c44279aecad7). The review has
12 weaknesses and 12 requested changes, 24 responses in all. The paper changes are on the branch
`expert-comments` (PR #9), together with the changes made for a second expert's comments, and
appear in the next uploaded version.

Each item gives the status chosen on Hub, then the response text as posted.

## Weaknesses

### Weakness 1 (major): Direct detector count ratios are treated as flux ratios
**Status:** You'll change it in the next version.

We agree that the direct n8/n4 ratios are not response-corrected, and Section 3.2 now says so. Two response-corrected estimates agree with the adopted 2.64 ± 0.23: the response-folded fits across all NaI detectors (2.75, 68% interval 2.56–2.98) and, new in this version, the ratio of the 1.024 s peak fluxes in the Fermi-GBM catalog, 2.66 ± 0.24 (Table 1), whose peak intervals differ by the 0.6 s alignment lag. See Change 1.

### Weakness 2 (major): UV tension depends on an unverified later decay assumption
**Status:** You'll change it in the next version.

We agree, and we removed the claim that the tension does not depend on the decay index. Section 4.1 now states that the tension assumes the afterglow kept fading after 2.9 hr, that no ultraviolet observation covers 2.9–10 hr, and that a flat afterglow would give a limit of about 8.1 μJy, consistent with the excess without differential extinction. The summary table and the conclusions carry the same condition. See Change 2.

### Weakness 3 (major): The Mg II candidate lacks a calibrated global significance
**Status:** You'll change it in the next version.

We calibrated the search on the real spectrum. Repeating it for 14 fake doublets whose spacing is 1.5–8 times that of Mg II, which keeps the real noise, its correlations and the telluric residuals, gives a strongest candidate at least as strong as the one at z = 2.186 in 11 of 14 cases. Appendix B now reports this and the 3σ rest-frame limits of the accompanying lines (Fe II 2344 < 1.7 Å, Al II 1670 < 3.4 Å, C IV < 2.1–3.2 Å), and it says that the spectrum does not establish an absorber at z = 2.186. See Change 3.

### Weakness 4 (major): The source position used for the GBM responses is unspecified
**Status:** You'll change it in the next version.

The RSP2 files of both bursts are tabulated at the afterglow position of GRB 251214B (R.A. 330.2°, Decl. −9.2°), which lies inside the LAT error circle of GRB 251115A. Section 2.2 and Appendix A now state this. The new catalog values in Table 1 also use a GBM catalog position for GRB 251115A only 2.3′ from the afterglow. See Change 4.

### Weakness 5 (major): Sparse held-out bins leave the joint-score chance estimate uncertain
**Status:** You'll change it in the next version.

We agree. Section 5.2 and Appendix C now state that the 3.2–3.9σ range reflects five partitions of the same controls and is not a confidence interval, and that an empty test bin contributes zero even if its true frequency is positive. See Change 5.

### Weakness 6 (major): Catalog-wide chance estimates depend on an untested control-sample extrapolation
**Status:** You explain or answer; nothing needs to change.

We agree that this is an assumption, and the paper states it in Section 5.2 and Appendix A.3. The 281 controls are bright 8–25 s bursts, so they cannot support stratified rates for faint, short or long bursts. See Change 6.

### Weakness 7 (minor): Foregrounded false-match rate uses unequal lag procedures
**Status:** You'll change it in the next version.

We agree. Section 3.3 now labels 0.041–0.042% as the rate with the reported candidate lag and optimized control lags, and gives the matched-lag rate of 0.031% that enters Section 5.2. The abstract now quotes 0.031%. See Change 7.

### Weakness 8 (minor): XRT aperture-loss cancellation depends on source position
**Status:** You'll change it in the next version.

We agree. Appendix B now restricts the cancellation to the comparison centered on the afterglow in both epochs, which is the case for a source at that position, and states that we do not apply it to the GCN-centered count. See Change 8.

### Weakness 9 (minor): Spectral p-value is presented as an absolute fit test
**Status:** You'll change it in the next version.

We agree. The abstract and the conclusions now say that tying the two bursts to one Band shape does not significantly worsen the fit (p = 0.56). See Change 9.

### Weakness 10 (minor): Stellar kinematics are not the only possible constraint on the mass sheet
**Status:** You'll change it in the next version.

We agree. Section 5.3 and Appendix D now require independent constraints on the lens mass normalization and line-of-sight convergence, with stellar kinematics as one example. See Change 10.

### Weakness 11 (minor): The lag-grid false-match calculation is underspecified
**Status:** You'll change it in the next version.

Appendix A.3 now specifies the grid, the lag-selection rule, the order of the cuts, the candidate thresholds at its selected lag and the scaling and noise of the control profiles, and names the script that reproduces the rates. See Change 11.

### Weakness 12 (minor): Calibrate the UV centroid after source selection
**Status:** You'll change it in the next version.

We agree that the quoted position uncertainty does not include selection effects. Section 4.1 now states that the uncertainties cover centroiding and registration but not the scatter or bias from selecting a marginal excess. The lens model already treats the 1″ scale as illustrative. See Change 12.

## Requested changes

### Change 1: Calibrate the face-on detector ratios
**Status:** You'll change it in the next version.

We did not fold a common spectrum through the n8 and n4 responses. Instead, Section 3.2 now states that the direct ratios are uncorrected and compares them with two response-corrected ratios, the all-detector response-folded fit (2.75, 2.56–2.98) and the catalog peak-flux ratio (2.66 ± 0.24). Both lie within the uncertainty of 2.64 ± 0.23 used in the lens calculations.

### Change 2: Make the later decay assumption explicit
**Status:** You'll change it in the next version.

Done: the tension is now stated as conditional on continued decay after 2.9 hr, and the paper gives the plateau case (Image 1 limit about 8.1 μJy, compatible with the excess). No ultraviolet observation covers 2.9–10 hr.

### Change 3: Calibrate the complete doublet search
**Status:** You'll change it in the next version.

Done with shifted doublets in the real spectrum (`analysis/mgii_calibration.py`): 11 of 14 fake-spacing searches reach the candidate's score. Gaussian realizations from the pipeline errors reach it in only 3% of 200, which shows that independent noise would understate the false-alarm rate. The local limits for the accompanying lines are now given, and the conclusion is stated as no established absorber.

### Change 4: Document and verify the response positions
**Status:** You'll change it in the next version.

Done: the RSP2 position (330.2°, −9.2°), the December afterglow position, is now stated for both bursts. Since the November responses already use that position, the fits did not need to be repeated.

### Change 5: Quantify uncertainty in the joint-score tail
**Status:** You'll change it in the next version.

We took the qualification route: the text now says the split range is not a confidence interval and explains the empty-bin bias. We did not rerun the training and testing under a burst-level bootstrap for this version.

### Change 6: Test the control-rate extrapolation
**Status:** You explain or answer; nothing needs to change.

The control sample cannot be stratified, so the paper keeps this as a stated assumption of the catalog-wide estimates. A sample of fainter and shorter controls is left for future work, together with the end-to-end catalog simulations of Section 5.4.

### Change 7: Foreground the matched-lag comparison
**Status:** You'll change it in the next version.

Done: Section 3.3 now gives the matched-lag rate (0.031%) and labels the 0.041–0.042% rate. The candidate thresholds at the selected lag, the objective (minimum two-band deviance at the candidate count ratio) and the tie rule are in Appendix A.3. Figure 2c, new in this version, shows the CTIME light curves of the test.

### Change 8: Account for source centering in the aperture correction
**Status:** You'll change it in the next version.

We took the second option and restricted the cancellation claim to the afterglow-centered comparison. Section 4.1 also adds a test, made for another expert's comments, of whether Source 4 is a steady unrelated source: the December XRT data give P = 0.09–0.16, and Section 5.4 now proposes a Chandra observation to settle it.

### Change 9: Distinguish model comparison from goodness of fit
**Status:** You'll change it in the next version.

Done as suggested.

### Change 10: State the required constraint rather than a unique method
**Status:** You'll change it in the next version.

Done as suggested.

### Change 11: Specify the simulation and lag-selection procedure
**Status:** You'll change it in the next version.

Done: the appendix lists the 25 lags (−3.072 to +3.072 s in 256 ms steps), the objective and tie rule, the cuts at the selected lag, the scaling to the net counts of the two bursts (9,501 and 2,107) with the median background and Poisson noise, and the script analysis/ctime_trials.py that reproduces the rates.

### Change 12: Test astrometric coverage with injections
**Status:** You'll change it in the next version.

We qualified the uncertainty rather than running injections for this version. The 1″ separation in the lens illustration is already described as illustrative because Image 1 remains tentative.
