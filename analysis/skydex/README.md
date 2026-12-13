# skydex source material

Unchanged copies of the skydex record of the candidate lensed pair GRB 251115A / GRB 251214B, taken from
https://github.com/macrogrants/skydex at commit `ba64512e433d4bdb3d1cf42071cc79d57fd1f963` (2026-12-12).
The skydex repository states no license; these copies are kept for provenance in this private repository.
Ask the authors before any of it is redistributed.

| Path | What | Author |
|---|---|---|
| `finding/grb-251115a-251214b-lensed.md` | the finding | Cameron Buccellato (@astronomy-AI) |
| `finding/verify_lensing_stats.py`, `results_summary.json` | the finding's verification script and results | Cameron Buccellato |
| `finding/make_composite_cutouts.py`, `assets/finding/cutout_comp_*.webp` | six-epoch photometric composite cutouts added to the finding page afterward (skydex commit `30539aa0`) | Joshua Wolk (@WoshuaJolk) |
| `followups/josh-bloom-gbm-reanalysis.md` | GBM-vs-GBM reanalysis and comments | Joshua S. Bloom |
| `followups/lensed-grb-literature-context.md`, `code/lensed-grb-literature-context/` | literature context | James Guillochon |
| `followups/spectral-lightcurve-xray-audit.md` | spectral, light-curve and X-ray audit | Varun Mathur (@twobitapps) |
| `followups/gbm-delay-recovery.md`, `raw-heasarc-eso-audit.md`, `independent-gbm-37k-null-and-cspec-audit.md`, `bloom-dimmed-gbm-false-match-rate.md`, `vlt-uvot-astrometry-sie-audit.md`, `wep-fors2-lens-group-audit.md`, `master-lat-coverage-and-galaxy-shape.md`, and their `code/` | independent audits | Joshua Wolk (@WoshuaJolk) |
| `assets/`, `followups/assets_inline/` | the published figures and cutouts | as above |

The paper's own scripts (`analysis/extract_skydex.py`, `analysis/significance.py`, `paper/figures/make_*.py`)
read these files and change no value. `analysis/output/verify_lensing_stats.txt` is the output of
`finding/verify_lensing_stats.py`. The follow-up scripts that need raw HEASARC and ESO files have not been
rerun here.
