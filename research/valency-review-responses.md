# Responses to Valency Review of version 0.1.0

Review: Valency Review 0.1.0, 14 Dec 2026, on Valency Hub work 700f5122-dadc-4391-b97b-c44279aecad7
(https://hub.valency.io/publish/review/700f5122-dadc-4391-b97b-c44279aecad7). The review has
12 weaknesses and 12 requested changes, 24 responses in all. The paper changes are on the branch
`review-responses` and will appear in the next uploaded version.

Each item gives the status chosen on Hub, then the response text as posted.

## Weaknesses

### Weakness 1 (major): Uncertainty in control frequencies is not propagated into the significance bounds
**Status:** You'll change it in the next version.

We agree that the quoted significances are plug-in estimates. Section 5.2 and Appendix C now say that the $4.7\sigma$ bound uses the measured control rate in place of the true rate, so it is a plug-in estimate rather than a confidence bound. The burst-level bootstrap of the control rate (95% intervals with outer endpoints 0.018%–0.078%, Appendix A.3) remains in the paper. See Change 1.

### Weakness 2 (major): Dimmed-control correlation threshold is not reconciled with the candidate value
**Status:** You'll change it in the next version.

The two values come from different extractions. The threshold $r_{256} \ge 0.819$ is the candidate's own correlation in the 256 ms CTIME light curves used for the dimmed-control test (8–300 keV, −3 to 12.87 s, lag −0.60 s), so the candidate passes by construction. The value 0.815 is the peak over lags in the separate comparison with undimmed controls. Section 3.3 now states this. See Change 2.

### Weakness 3 (major): The UVOT detection alone does not establish the stated redshift bound
**Status:** You'll change it in the next version.

We agree. We did not model the filter response or the intergalactic absorption, so Section 4.2 now says that the detection suggests $z_s \lesssim 3$ and that the bound is approximate. The summary table marks it as approximate. See Change 3.

### Weakness 4 (major): Catalog-wide chance estimates depend on an unvalidated control rate
**Status:** You'll change it in the next version.

We agree. Appendix A.3 now states that we did not test whether the false-match rate depends on duration, brightness or localization type, so the catalog-wide estimates are conditional on that assumption. See Change 4.

### Weakness 5 (major): The 4.7σ bound relies on an unvalidated isotropic sky null
**Status:** You'll change it in the next version.

We agree. Section 5.2 now quotes the $4.7\sigma$ bound "for isotropic sky positions", and Appendix C states that we did not test its sensitivity to the nonuniform exposure of the catalogs. See Change 5.

### Weakness 6 (major): The sky-scramble probability lacks a calibrated null model
**Status:** You'll change it in the next version.

We agree that 0.570 is conditional on the scrambling model. Section 2.1 now states what the scramble keeps (declinations, sky exclusions, trigger times and localization radii), that it treats right ascension as exchangeable and does not model instrument exposure, and gives the Monte Carlo uncertainty ($\pm 0.016$ from 1,000 scrambles). See Change 6.

### Weakness 7 (major): Unvalidated localization radii affect the chance-coincidence bounds
**Status:** You'll change it in the next version.

The zero entries are rounded Swift, LAT or IPN positions in the GBM catalog, so they are precise positions, not missing values. Our code already tests the replacement radius: changing $2''$ to $60''$ raises the summed cap area by 2%, which changes the significance by less than $0.01\sigma$. Appendix C now states both points. See Change 7.

### Weakness 8 (major): SPHEREx model comparison lacks an uncertainty and covariance validation
**Status:** You'll change it in the next version.

Appendix B now documents the error model: variance-weighted PSF-fit errors of the post-burst and pre-burst fluxes in quadrature, scaled by the pre-burst scatter where it exceeds the errors (it did not). It also states that the errors exclude the 10% calibration uncertainty and the covariance between the two later epochs of D1 and of D4, which share a pre-burst reference, so the $\chi^2$ comparisons are approximate. See Change 8.

### Weakness 9 (major): The imaging comparison between host and lens hypotheses is not established
**Status:** You'll change it in the next version.

We agree. Section 5.1 now says only that the optical imaging data are compatible with an ordinary host galaxy. See Change 9.

### Weakness 10 (minor): Exclude exact alignment from the SIS two-image formulas
**Status:** You'll change it in the next version.

Fixed. The appendix now states the domain $0 < \beta < \theta_{\rm E}$ and notes the Einstein ring at $\beta = 0$. See Change 10.

### Weakness 11 (minor): Specify the candidate thresholds used in the control tests
**Status:** You'll change it in the next version.

Section 3.3 now gives the candidate values that set the three cuts: broadband deviance 72.8 for 61 degrees of freedom, joint two-band deviance 137.7 for 123 degrees of freedom, and $r_{256} = 0.819$, all in the CTIME extraction of the test. It also explains the relation to 0.815. See Change 11.

### Weakness 12 (minor): The BAT–GBM correlation lacks a matched control distribution
**Status:** You'll change it in the next version.

We agree. The caption of the figure that shows the control distribution now states that the GBM-only controls calibrate only the GBM–GBM value, not the two GBM–BAT correlations, and that the BAT counts are mask-weighted at 99% partial coding. See Change 12.

## Requested changes

### Change 1: Propagate control-sample uncertainty
**Status:** You'll change it in the next version.

We took the second option and labeled the results as plug-in estimates (Section 5.2 and Appendix C). The paper already reports a burst-level bootstrap of the matched-lag control rate, resampling whole bursts with their noise realizations (Appendix A.3). We did not rerun the joint-score calculation under that bootstrap for this version.

### Change 2: Calibrate the threshold using the same processing
**Status:** You'll change it in the next version.

The threshold already uses the same processing: 0.819 is the candidate's correlation in the CTIME extraction, alignment and binning used for the controls. Section 3.3 now states this and explains that 0.815 is the peak over lags in the separate undimmed comparison. The pass rate does not need to be recomputed.

### Change 3: Quantify or qualify the redshift constraint
**Status:** You'll change it in the next version.

We qualified the bound as approximate in both the text (Section 4.2) and the summary table. We did not fit the early photometry with the UVOT filter responses for this version.

### Change 4: Test population dependence of the false-match rate
**Status:** You'll change it in the next version.

We stated the untested assumption explicitly (Appendix A.3). The control sample has 8–25 s bright bursts only, so it cannot support stratified rates across the catalog. Estimating them would need a new control sample, which we leave for future work.

### Change 5: Calibrate the retrospective sky statistic under catalog selection
**Status:** You'll change it in the next version.

We qualified the isotropic estimate in the main text (Section 5.2) and in Appendix C. We did not compute an exposure-conditioned null for this version.

### Change 6: Specify and validate the scramble null
**Status:** You'll change it in the next version.

Section 2.1 now describes how the right ascensions are randomized and what is held fixed, qualifies 0.570 as conditional on that model, and gives its Monte Carlo uncertainty of 0.016. We did not run exposure-aware simulations.

### Change 7: Validate the zero-radius localizations
**Status:** You'll change it in the next version.

The zero entries are rounded external (Swift, LAT or IPN) positions. Our sensitivity test replaces $2''$ with $60''$, which raises the summed cap area by 2% and leaves the significance unchanged to within $0.01\sigma$. Appendix C now reports this.

### Change 8: Validate the forced-photometry model comparison
**Status:** You'll change it in the next version.

Appendix B now documents the uncertainty model and the known covariance between epochs that share a reference, and calls the $\chi^2$ comparisons approximate. We did not run injection or blank-position tests for this version; the paper's conclusion from SPHEREx is limited to "neither detects nor rules out" Image 1.

### Change 9: Qualify or quantitatively test the imaging comparison
**Status:** You'll change it in the next version.

Done as suggested: the comparative claim is replaced with the narrower statement that the imaging is compatible with an ordinary host (Section 5.1).

### Change 10: Specify the nonzero-offset domain
**Status:** You'll change it in the next version.

Done as suggested.

### Change 11: Report the candidate cut values
**Status:** You'll change it in the next version.

Section 3.3 now gives the candidate's broadband deviance, joint two-band deviance and correlation for the reported test, and explains how 0.819 relates to 0.815.

### Change 12: Calibrate or qualify the cross-instrument correlation
**Status:** You'll change it in the next version.

We took the second option: the caption now states that the GBM-only controls do not calibrate the BAT–GBM correlations and describes the mask weighting (BAT counts mask-weighted at 99% partial coding).
