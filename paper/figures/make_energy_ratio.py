"""Flux ratio of the two bursts in energy bands. Writes paper/figures/energy_ratio.pdf.

    uv run python paper/figures/make_energy_ratio.py

Circles: the finding's ratio in seven bands, from the face-on NaI detectors n8 (GRB 251115A)
and n4 (GRB 251214B) (analysis/skydex/finding/results_summary.json), inverted to
mu1/mu2 = F1/F2. Squares: the response-corrected ratios in two bands from J. Bloom's
GBM-vs-GBM reanalysis (skydex follow-up josh-bloom-gbm-reanalysis.md, all detectors,
68 per cent ranges). The band is the finding's weighted mean, 2.64 +/- 0.23.
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import style

ROOT = Path(__file__).resolve().parents[2]
d = json.loads((ROOT / "analysis/skydex/finding/results_summary.json").read_text(encoding="utf-8"))
bands = d["prompt_gamma_ray"]["achromaticity_n4_over_n8_8_to_320keV"]

style.apply()
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.72 * style.COLUMN))

lo = np.array([b["elo_keV"] for b in bands], float)
hi = np.array([b["ehi_keV"] for b in bands], float)
r = np.array([b["ratio"] for b in bands])
e = np.array([b["err"] for b in bands])
mid = np.sqrt(lo * hi)
mu = 1 / r
mu_lo = mu - 1 / (r + e)
mu_hi = 1 / np.clip(r - e, 1e-3, None) - mu
ax.errorbar(mid, mu, xerr=[mid - lo, hi - mid], yerr=[mu_lo, mu_hi], fmt="o", color=style.PALETTE[0],
            elinewidth=0.6, capsize=0, label="Face-on NaI (n8 vs. n4)")

# Bloom: 8-50 keV 2.77 (2.55-3.03), 50-300 keV 2.99 (2.57-3.55)
bl = [(8, 50, 2.77, 2.55, 3.03), (50, 300, 2.99, 2.57, 3.55)]
for i, (e_lo, e_hi, v, vl, vh) in enumerate(bl):
    m = np.sqrt(e_lo * e_hi) * 1.08
    ax.errorbar([m], [v], xerr=[[m - e_lo], [e_hi - m]], yerr=[[v - vl], [vh - v]], fmt="s", color=style.PALETTE[1],
                elinewidth=0.6, capsize=0, label="Response-folded (all NaI)" if i == 0 else None)

ax.axhspan(2.638 - 0.234, 2.638 + 0.234, color=style.MUTED, alpha=0.25, linewidth=0)
ax.axhline(2.638, color=style.MUTED, linewidth=0.8)
ax.set_xscale("log")
ax.set_xlim(7, 400)
ax.set_ylim(0, 6.5)
ax.set_xlabel("Energy (keV)")
ax.set_ylabel(r"Flux ratio $\mu_1/\mu_2$")
ax.legend(loc="upper left", **style.LEGEND)
style.save(fig, "energy_ratio")
