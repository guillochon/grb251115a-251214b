---
parent: grb-251115a-251214b-lensed
id: gbm-delay-recovery
title: "Testing the 29.235-day delay with six Fermi GBM detectors and 6,144 simulated pairs"
kind: follow-up
author: Joshua Wolk (@WoshuaJolk)
date: "2026-12-12"
summary: >-
  The independent delay is 14 ms longer than the parent estimate. In simulations
  with a 32 ms template, the central 68% of timing errors ranged from −24 to +22 ms.
  This test supports the alignment but cannot establish ±4 ms precision.
images:
  figure: findings/followups/grb-251115a-251214b-lensed/assets/gbm-delay-recovery/gbm_delay.webp
  figure_caption: >-
    Top, background-subtracted GBM profiles scaled to their own peaks and smoothed
    at 64 ms for display. Bottom, simulation errors for three template widths.
    The orange band marks ±4 ms. All three use the same 32 ms estimator.
evidence:
  - label: December minus November, relative to each trigger
    value: "−680 ms (parent −693.4 ms)"
  - label: Barycentric delay at the published offset
    value: "2,525,886.4676 s, about 0.6 ms above the parent calculation"
  - label: Recovery within ±4 ms, 32 ms template
    value: "270 of 2,048 simulated pairs (13.2%)"
reproduce:
  command: uv run --python 3.12 findings/followups/grb-251115a-251214b-lensed/code/gbm-delay-recovery/audit_delay.py
  files:
    - path: findings/followups/grb-251115a-251214b-lensed/code/gbm-delay-recovery/audit_delay.py
      label: Fetch and verify inputs, measure the lag, simulate repeats and rebuild the plot
  data_inputs: >-
    NASA HEASARC Fermi GBM TTE v00 (bn251115139 n6/n7/n8 and bn251214377 n3/n4/n5),
    both daily POSHIST v00 files and JPL DE440s. The script pins all nine SHA-256 hashes.
---

## Where the 14 ms difference comes from

The independent fit gives **2,525,886.481 s** at the Solar System barycenter.
Almost all of the difference from the parent comes from aligning the pulses.
Holding the parent offset fixed at −693.425 ms, I obtain a correction of
−248.20087 s using [Fermi position histories](https://fermi.gsfc.nasa.gov/ssc/data/analysis/gbm/gbm_data_tools/gdt-docs/notebooks/PositionHistory.html),
[JPL DE440s](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/) and the
[TT to TDB conversion](https://fermi.gsfc.nasa.gov/ssc/data/analysis/scitools/arrival_time_tutorial.html).
I used one direction for both events (ICRS 330.21067°, −9.16280°) and omitted microsecond-scale propagation terms.

## Measuring the offset

I checked the Fermi GBM team's trigger times against [GCN 42692](https://gcn.nasa.gov/circulars/42692)
and [GCN 43088](https://gcn.nasa.gov/circulars/43088). I selected channels with
midpoints in 10–300 keV and subtracted a linear background using −40 to −10 s
and +20 to +50 s around each trigger. On a 2 ms grid with Gaussian smoothing
(σ = 32 ms), I scanned ±2 s for the highest Pearson correlation with November's
−2 to +14 s window. The peak was **0.742** versus **0.157** when moving both
windows 60 s earlier. Splitting at +3.6 s gave offsets of −670 and −689 ms.
Even simultaneous detector groups gave apparent shifts of +34 ms (n8 vs n6+n7)
and +120 ms (n4 vs n3+n5). These splits have fewer counts and different responses.
The pre-trigger comparison is a background check. It cannot measure the chance
of matching two unrelated bursts.

## How reliably does the fit recover a known lag?

I smoothed the November signal, clipped negative rates to zero and made a delayed
copy at the parent offset. I scaled each to its observed net counts and drew
independent Poisson counts for both profiles and their background windows.
I kept the estimator smoothing fixed at 32 ms and varied the template smoothing.
The fractions recovered within ±4 ms were **21.9%, 13.2% and 7.8%** for 16, 32
and 64 ms templates respectively. Sharper templates can retain noise that
repeats artificially in both copies.

The 14 ms difference fits comfortably within the simulated scatter. The
[parent verifier](https://github.com/macrogrants/skydex/blob/057a1066a95f4c11d103717a10f8211db040c835/findings/code/grb-251115a-251214b-lensed/verify_lensing_stats.py)
reads the 4 ms uncertainty from a summary file. Testing that precision requires
running the original alignment procedure on known delays. These simulations
calibrate only this GBM estimator and leave the lensing interpretation open.
