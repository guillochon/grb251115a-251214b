# Does the public trigger light curve contradict Figure 2?

**No discrepancy with the November event data.** We can reproduce the blue curve of Figure 2a to the nearest count in all 55 bins. The second pulse is much more prominent below 50 keV. In [GCN 42792](https://gcn.nasa.gov/circulars/42792), the GBM team independently described two peaks in the 50–300 keV data on 21 November 2025, before the December burst.

![Trigger data, energy dependence and Figure 2a reconstruction](../analysis/output/gbm_quicklook.png)

## What was verified

The [linked GIF](https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251115139/quicklook/glg_lc_medres34_bn251115139.gif) was inaccessible in this session. Its filename suggests a channel 3+4 display. The top panel above is an independent reconstruction from the actual trigger telemetry. Its detector sum, time resolution and background treatment have not been checked against the GIF.

* The TRIGDAT header gives GBM trigger 784869607.66655, detectors n7 and n8, channels 3 and 4. Their CTIME boundaries span 50.08–293.29 and 51.73–297.80 keV. The 69 consecutive 1.024 s TRIGDAT bins match the summed CTIME counts exactly. The first peak, dip and second peak give 1,240, 560 and 765 counts over a median baseline of 530. Subtracting the baseline gives a second-to-first peak ratio of 0.33.
* Holding the detectors (n6+n7+n8) and bin edges fixed, the same raw time-tagged events give second-to-first ratios of 1.35 at 10–50 keV, 0.67 at 50–300 keV and 1.07 at 10–300 keV. These are peak heights in 256 ms bins, with a constant background from −100 to −20 and +40 to +120 s. They depend on bin placement. Comparing the two colored curves isolates energy dependence. The top panel also changes detector set and time resolution.
* Figure 2a uses the archived [finding points](../data/lc_finding.csv). Selecting channels by arithmetic midpoint in the TTE EBOUNDS tables and using 10–300 keV gives r = 0.99717 with the November figure points even when treating the plotted times as trigger-relative. A search over a common ±1 s translation in 1 ms steps finds +16 ms. With the first bin starting at trigger −1.496 s and each bin lasting 0.256 s, r = 0.999997. This compares two reductions of the same November event. The offset was inferred from November alone and supplies no new timing evidence for lensing.
* The fitted count model is 690.7523 times the plotted ordinate plus 550.7447 + 0.10244 t, with t the displayed time in seconds. The largest absolute residual is 0.039 count or less. The largest absolute difference between the normalized square root of the raw counts and the plotted uncertainty is 0.000121. For the same edges at 15–350 keV the residual RMS is 9.00 counts, versus 0.021 at 10–300 keV. The [archived summary](../analysis/skydex/finding/results_summary.json) lists 15–350 keV for the cross-instrument **statistic**. That entry alone cannot specify the November **plot**.
* Figure 2b, using the [independent points](../data/lc_mathur.csv) and 8–300 keV on its own time grid, gives r = 0.99996 between the plotted November curve and the raw event counts. Its fitted residual RMS is 1.39 counts.
* The displayed GBM and BAT points give cross-burst correlations of 0.96442 and 0.95899. The reported 0.9662 and 0.962 need the precise analysis windows, energy selection and original BAT reduction to reproduce. We did not re-extract the December BAT events in this check.

## Reproduction

Run `uv run python analysis/gbm_quicklook.py /path/to/bn251115139` using the [November trigger files](https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251115139/current/) and the CTIME cache that `analysis/fetch_ctime.py` assembles from HEASARC in `.ctime-replay/`. The [diagnostic record](../analysis/output/gbm_quicklook.json) contains the input filenames and hashes. The [per-bin table](../analysis/output/gbm_quicklook.csv) lists the raw counts, two time coordinates and the background-subtracted curves.
