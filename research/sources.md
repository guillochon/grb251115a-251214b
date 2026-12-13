# Sources of the numbers in the paper

Every number in `paper/main.tex` comes from one of these. Paths under `analysis/skydex/` are unchanged
copies of the skydex record (commit `ba64512`, 2026-12-12).

| Section of the paper | Numbers | Source |
|---|---|---|
| Table 1 (the bursts) | trigger times, T90, Epeak, fluences, LAT angles, BAT partial coding, XRT times, UVOT white mag | GCN 42692, 42696, 42733, 42792, 43088, 43089, 43098, 43105, 43112, 43120, 43129 (abstracts in `research/gcn-circulars/abstracts_scix.txt`, fetched from SciX) |
| Introduction | 0.05–0.4 per cent, median delay ~1 month; 7 d; 2,700 bursts; 17 bursts within 2′; lens masses 1e4–1e7 | Mao 1992, Grossman & Nowak 1994, Ahlgren & Larsson 2020, Ryczanowski et al. 2026, and the claims table of `followups/lensed-grb-literature-context.md` |
| 2.1 catalog search and 3.1 barycentric delay | 3,619 bursts, 6.5e6 pairs, 0.569, 2,525,886.467 ± 0.004 s | `finding/results_summary.json` (`statistics_inputs`, `timing_ssb`); `analysis/output/verify_lensing_stats.txt` |
| 3.1 and Appendix A, delay checks | −248.20 s; 2,525,886.481 s; 14 ms; −24 to +22 ms; 13 per cent within ±4 ms | `followups/gbm-delay-recovery.md`; `followups/vlt-uvot-astrometry-sie-audit.md` (item 5) |
| 3.3 and Appendix A, null samples | 282 / 39,621 / 9; 273 / 37,128 / 33 / 104 / 103 / 5,460; 160; 279 / 38,781; 24.0 ± 4.5; 32.7 ± 6.2; 0.062, 0.084, 0.004 per cent; 0/2,790; 2,100 counts; r ≥ 0.819 | `finding/results_summary.json` (`empirical_null_real_grbs`); `followups/independent-gbm-37k-null-and-cspec-audit.md`; `followups/spectral-lightcurve-xray-audit.md`; `followups/bloom-dimmed-gbm-false-match-rate.md` |
| 3.1 light curves | r = 0.966, 0.808, 0.962, χ² = 71.9/60, 0.937; deviances 80.0 and 58.3 for 61; stretch 1.014 ± 0.026, 0.959 ± 0.023, 0.9992 ± 0.0015 | `finding/results_summary.json`; `followups/spectral-lightcurve-xray-audit.md`; `followups/raw-heasarc-eso-audit.md`; `followups/josh-bloom-gbm-reanalysis.md` |
| 3.2 energy | 2.64 ± 0.23, χ² = 5.76/6, p = 0.45, slope −0.005 ± 0.112, 110–180 keV band 2.2σ; CSPEC 4.58/6; 2.77, 2.99, 5.8/3; Band fit values; lags; 164 keV–10 MeV; 20 per cent power | `analysis/output/verify_lensing_stats.txt` (and the band values in `results_summary.json`); `followups/independent-gbm-37k-null-and-cspec-audit.md`; `followups/josh-bloom-gbm-reanalysis.md`; `followups/spectral-lightcurve-xray-audit.md` |
| 4.1 counterparts | Source 4 position, 14.1″, flux; 5 photons, 0.35 bg; ratio 1.95 (+0.99/−0.80), 0.7σ; 2.47e-3 ct/s; u = 21.66 ± 0.27; p = 0.012, 0.013, 0.025; 2.4σ fading; 1.10 ± 0.44″ at 11°; 0.96 ± 0.40″ at 19° | GCN 42733; `finding/results_summary.json`; `analysis/output/verify_lensing_stats.txt`; `followups/raw-heasarc-eso-audit.md`; `followups/vlt-uvot-astrometry-sie-audit.md` |
| 4.2 galaxy | Δχ² = 30.4; 0.55–0.76″; 0.81″ FWHM; 0.26″; z = 21.12, z_phot 0.702 ± 0.067; 17–33 galaxies; b/a 0.848, 0.49, 0.44 ± 0.08, 0.39 ± 0.09, Δχ² 18.6, 12.3; 0.36–0.50″, 0.45–0.67 r_e, 2.5–3.6 kpc; 0.48″, 3.2σ, 5.0σ; SNR 2.86 at z = 0.734; θ_E, σ_v; 194 ± 40; 31–95 d | `finding/results_summary.json`; `followups/vlt-uvot-astrometry-sie-audit.md`; `followups/master-lat-coverage-and-galaxy-shape.md`; `followups/wep-fors2-lens-group-audit.md`; `followups/spectral-lightcurve-xray-audit.md` |
| 4.3 coverage | 16 mag; 80/101 s, 18.6/19.0 mag; 4.4′; 97° at onset, outside 70° for 3,000 s; ZTF gap | GCN 42694, 42696; `followups/master-lat-coverage-and-galaxy-shape.md` |
| 5.2, Table 3 | every p-value and σ in the table | `analysis/significance.py` → `analysis/output/significance.csv`, `paper/tables/significance.tex`; Mathur 2026 (Zenodo) for 2.7–4.1σ and 4.6σ; `followups/raw-heasarc-eso-audit.md` for 3.5–4.5σ |
| 5.2, windowed-trials table | 4,664 long bursts; 83,249 overlapping pairs, 52–70 and 3.3 expected matches; 166,616 precise pairs, 0.16 chance overlaps; 3.8–3.9σ, 4.5σ, 5.5–6.0σ; delay-weighted 4.0–4.2σ, 4.7–4.8σ, 5.7–6.2σ, factor 2.4–3.5, median delays 6–81 d | `analysis/windowed_trials.py` → `analysis/output/windowed_trials.csv`, `analysis/output/windowed_delay.csv`, Choi et al. 2007 VDF, `paper/tables/windowed_trials.tex`, from `data/raw/heasarc-grb-catalogs/` (HEASARC `fermigbrst`, `swiftgrbba`, fetched 2026-12-12); false-match rates from `followups/bloom-dimmed-gbm-false-match-rate.md` |
| 5.2 X-ray follow-up | GRB 251115A absent from the Swift GRB table; six sources in the XRT factor | `data/raw/heasarc-grb-catalogs/swiftgrbba.xml` (no GRB 251115A row); GCN 42733; `analysis/significance.py` (`P_XRT`) |
| Abstract, 2.1, 3.1, 3.3, 5.2, 5.4, 6, Tables 2-4, Figure 6 | every macro in `paper/numbers.tex` (retrospective 4.7σ and 3.2–3.9σ, historical 4.0–4.2σ and 5.7–6.2σ, flat-window values, false-match rates, factor products) | `analysis/number_macros.py`; the comment after each macro names its file and selection |
| 3.1 adopted delay | 2,525,886.47 ± 0.02 s (68 per cent of simulated errors within −24 to +22 ms) | `followups/gbm-delay-recovery.md` (summary) |
| 4.2 galaxy checks | q = 0.78 at 44.5°, 0.85 at 47.3°; A_V = 1.05 ± 0.12 and 1.06; χ² = 50.3/2; shear 0.015–0.023 vs 0.015 | `finding/grb-251115a-251214b-lensed.md` (lens-model invariants and caveats) |
| 5.4 visibility | dates of the ground, HST and JWST windows; 3° from the ecliptic | `analysis/visibility.py` → `analysis/output/visibility.csv`; HST 62.5° limit from the HST Reduced Gyro Mode Primer (June 2024); JWST 85–135° from JDox, "JWST Field of Regard" |
| Acknowledgments | texts and grant numbers | legacysurvey.org/acknowledgment; Gaia DR4 credit page; archive.eso.org publication acknowledgment; HEASARC acknow.html; ZTF DR6 release notes §1.a |
| 4.1 X-ray Source 4 (this work) | 6/5/4 events by aperture and band; backgrounds 0.43, 0.50; vignetting 0.88–0.89; index 0.81 ± 0.27; 4.7e-3 ct/s; ratios 1.0 (0.6–1.7), 1.2 (0.8–2.0), 0.8–1.4; p = 0.05, 0.11; hardness −0.20 vs −0.04 to −0.14 | `analysis/xrt_source4.py` → `analysis/output/xrt_source4.txt`, from HEASARC event files and the XRT CALDB in `data/raw/`; hardness from `finding/results_summary.json` |
| 5.1 redshift limits (this work) | u = 17.76 ± 0.08 at 277–527 s; z ≲ 3; z = 2.186 candidate 2.1 ± 0.5, 1.5 ± 0.5 Å; Fe II 2344 0.14 ± 0.50 Å; 6,700 trials; limits 2.6–3.0 Å (total) and 10–17 Å (afterglow) at 1.4 < z < 2.2; afterglow shares 0.40, 0.15, 0.28 (blend g/r/z 23.15/22.19/20.76 from GCN 43131); 3.76 Å and 0.30 dex; 92–98 per cent; continuum to 3850 Å; galaxy g = 23.70 | GCN 43105; `analysis/xshooter_absorption.py` → `analysis/output/xshooter_absorption.txt` (ESO ADP spectra in `data/raw/`); de Ugarte Postigo et al. 2012, Table 1 (`research/deugartepostigo2012/`); `finding/grb-251115a-251214b-lensed.md` (galaxy photometry) |
| SPHEREx Image 1 test (this work) | analysis/spherex_image1.py → analysis/output/spherex_image1.txt; SPHEREx DR1 level-2 cutouts from IRSA; excess 141 ± 75 µJy (1.55 µm) and 397 ± 231 µJy (4.33 µm) at 3.57 h; −18 ± 29 and 5 ± 31 µJy at 13.4 h; predictions 128–876, 267–3095, 18–22, 72–224 µJy; χ² 11.0 (faint lensing), 11.2 (none), 33.3 (middle); 2MASS stars agree to ~10 per cent; mission facts from Bock2026 abstract; acknowledgment texts from IRSA Missions/spherex.html and Missions/2mass.html |
| Figures | all plotted values | `paper/figures/make_*.py` docstrings name their inputs |

## Referee revision

The [replay report](review2.md) maps the revised claims to the inputs, tests and assumptions. The 279-burst estimates above remain historical.

| Revised text | Source |
|---|---|
| Catalog selection and tests of the candidate | The [original SkyDex report](https://github.com/macrogrants/skydex/blob/983dbfc5e73c3a06b9e974b70ef3a8e03c43396f/findings/grb-251115a-251214b-lensed.md#L449-L452) describes selecting the highest-ranked LAT–Swift pair in the sky search and evaluating waveform and hardness on that pair. The [archived verifier](../analysis/skydex/finding/verify_lensing_stats.py#L149) reads the search probability as an input. The exact ranking inputs remain unknown. The [dimmed controls](../analysis/skydex/followups/bloom-dimmed-gbm-false-match-rate.md#L29) were a subsequent check. |
| Pulse timing and localization | The [delay audit](../analysis/skydex/followups/gbm-delay-recovery.md) splits the profile at 3.6 s. Rerunning the archived estimator on six hash-verified TTE files gives −669.79 and −688.63 ms relative to the two triggers, a difference of 18.84 ms. The [LAT-to-afterglow separation](../analysis/output/xrt_geometry.json) is 125.27″ or 2.1′, using the LAT position from GCN 42696 and the December XRT position. |
| Figure 2, energy bands and displayed correlations | [November TTE, CTIME and trigger audit](gbm-quicklook.md) and `analysis/output/gbm_quicklook.json` |
| CTIME sample, target counts and waveform rates | `analysis/output/ctime/` holds `heasarc.csv`, `inputs.sha256`, `control_ids.txt`, `thresholds.json`, `rates.csv` and `injections.json` |
| Catalog and joint score, revised Figure 6 | `analysis/output/ctime/catalog_bounds.csv` and `rank_checks.csv`, generated from the HEASARC tables and the saved CTIME simulations |
| XRT conditional areas and count consistency | GCN 42696 and 42733, the Swift event files and exposure maps, `analysis/output/xrt_geometry.json` and `analysis/output/xrt_joint.json` |

## Discrepancies found while writing

- The finding cites the Mephisto photometry as GCN 43129. GCN 43129 is the Swift-BAT refined analysis; the Mephisto
  circular is GCN 43134 (checked in SciX).
- XRT Source 4: the finding and Wolk count 5 photons; Mathur counts 4. Resolved: the count is 6 within 25″ of the GCN position, 5 around the afterglow position, 4 in 0.5–3 keV (`analysis/output/xrt_source4.txt`).
- FORS2 galaxy center: the finding and Wolk differ by 0.26″.
- X-shooter seeing: the finding quotes the header value 0.56″; Wolk measures a stellar FWHM of 0.81″ in z′.
- The X-ray offset of Source 4 from the afterglow is 10.4″ (Mathur), 10.7″ (finding, GCN position) or 11.0″ (Wolk);
  the paper says "about 11″".
