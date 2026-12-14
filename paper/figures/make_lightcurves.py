"""Prompt light curves of the two bursts. Writes paper/figures/lightcurves.pdf.

    uv run python analysis/extract_skydex.py      # once, writes data/lc_*.csv
    uv run python paper/figures/make_lightcurves.py

(a) The finding's Fermi-GBM curve of GRB 251115A and Swift-BAT curve of GRB 251214B
(data/lc_finding.csv, from the skydex finding by C. Buccellato). (b) The same comparison
from an independent pipeline (data/lc_mathur.csv, skydex follow-up by V. Mathur).
(c) Both bursts in Fermi-GBM CTIME data, from the extraction of the dimmed-control test
(data/lc_gbm_ctime.csv, written by analysis/gbm_ctime_lc.py).
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import style

ROOT = Path(__file__).resolve().parents[2]


def load(name):
    with (ROOT / "data" / name).open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


style.apply()
a = load("lc_finding.csv")
b = load("lc_mathur.csv")
c = load("lc_gbm_ctime.csv")

fig, axes = plt.subplots(3, 1, figsize=(style.COLUMN, 1.3 * style.COLUMN), sharex=True)
ax = axes[0]
ax.fill_between(a["t_s"], a["gbm_251115a"] - a["gbm_251115a_err"], a["gbm_251115a"] + a["gbm_251115a_err"],
                step="mid", color=style.PALETTE[0], alpha=0.25, linewidth=0)
ax.step(a["t_s"], a["gbm_251115a"], where="mid", color=style.PALETTE[0], label="GRB 251115A, GBM")
ax.step(a["t_s"], a["bat_251214b"], where="mid", color=style.PALETTE[1], label="GRB 251214B, BAT")
ax.text(0.03, 0.9, "(a) Primary extraction", transform=ax.transAxes, bbox=style.LABEL_BOX)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.72), **style.LEGEND)
ax.set_ylabel("Normalized rate")

ax = axes[1]
ax.step(b["t_s"], b["gbm_251115a"], where="mid", color=style.PALETTE[0], label="GRB 251115A, GBM 8--300 keV")
ax.step(b["t_s"], b["bat_251214b"], where="mid", color=style.PALETTE[1], label="GRB 251214B, BAT 15--350 keV")
ax.text(0.03, 0.9, "(b) Independent extraction", transform=ax.transAxes, bbox=style.LABEL_BOX)
ax.set_ylabel("Normalized rate")

ax = axes[2]
ax.step(c["t_s"], c["gbm_251115a"], where="mid", color=style.PALETTE[0], label="GRB 251115A, GBM")
ax.step(c["t_s"], c["gbm_251214b"], where="mid", color=style.PALETTE[1], label="GRB 251214B, GBM")
ax.text(0.03, 0.9, "(c) GBM for both bursts", transform=ax.transAxes, bbox=style.LABEL_BOX)
ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.72), **style.LEGEND)
ax.set_ylabel("Normalized rate")
ax.set_xlabel("Time since onset (s)")
for ax in axes:
    ax.axhline(0, color=style.MUTED, linewidth=0.5)
    ax.set_ylim(-0.15, 1.32)
axes[2].set_ylim(-0.35, 1.32)  # the fainter burst in GBM dips further below zero
fig.subplots_adjust(hspace=0.06)
style.save(fig, "lightcurves")
