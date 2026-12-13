"""Light-curve correlation of real unrelated bursts. Writes paper/figures/null.pdf.

    uv run python analysis/extract_skydex.py      # once
    uv run python paper/figures/make_null.py

Histograms of the peak 256 ms correlation r_256 from J. Wolk's independent null
(data/null_r256_wolk.csv, skydex follow-up independent-gbm-37k-null-and-cspec-audit.md):
273 bright long GBM bursts against GRB 251115A, and all 37,128 pairs among them. Vertical
lines: the pair's GBM-GBM value (0.815, finding), the raw-archive GBM-BAT value
(0.937, raw-heasarc-eso-audit.md) and the finding's GBM-BAT value (0.966).
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import style

ROOT = Path(__file__).resolve().parents[2]
with (ROOT / "data/null_r256_wolk.csv").open(encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh))
x = np.array([float(r["r256_bin_center"]) for r in rows])
f1 = np.array([float(r["frac_vs_251115a_273"]) for r in rows])
f2 = np.array([float(r["frac_all_pairs_37128"]) for r in rows])

style.apply()
fig, ax = plt.subplots(figsize=(style.PAGE, 2.4))
ax.step(x, f1, where="mid", color=style.PALETTE[0], label="273 bursts vs. GRB 251115A")
ax.step(x, f2, where="mid", color=style.PALETTE[1], label="All 37,128 pairs")
for v, ls in [(0.8154, ":"), (0.9372, "--"), (0.9662, "-")]:
    ax.axvline(v, color=style.INK, linestyle=ls, linewidth=0.8)
ax.text(0.808, 0.163, "GBM\u2013GBM", rotation=90, ha="right", va="top", bbox=style.LABEL_BOX)
ax.text(0.931, 0.163, "GBM\u2013BAT", rotation=90, ha="right", va="top", bbox=style.LABEL_BOX)
ax.set_xlim(0, 1.02)
ax.set_ylim(0, 0.177)
ax.set_xlabel(r"Peak correlation $r_{256}$")
ax.set_ylabel("Fraction per 0.05 bin")
ax.legend(loc="upper left", **style.LEGEND)
fig.subplots_adjust(left=.085, right=.975, bottom=.2, top=.96)
style.save(fig, "null")
