"""Significance that each analysis assigns to the pair. Writes paper/figures/significance.pdf.

    uv run python paper/figures/make_significance.py

Each bar spans the range of two-sided Gaussian significance that an analysis reports;
ticks mark single values. Sources (skydex pages copied into analysis/skydex/):
  finding: tiers 4.82, 5.50, 6.94 (grb-251115a-251214b-lensed.md, "Confidence")
  Wolk, 37k null: 5.26 and 5.43 (independent-gbm-37k-null-and-cspec-audit.md)
  Wolk, raw audit: about 3.5-4.5 (raw-heasarc-eso-audit.md)
  Mathur, note: 3.7-4.7, 4.7-5.6 with the delay factor, 2.8-3.7 if shape or delay
    selected the pair (spectral-lightcurve-xray-audit.md, evidence)
  Mathur, preprint: 2.7-4.1, up to 4.6 with the delay factor (same page, "Revisions")
The two rows of this work are read from analysis/output/windowed_delay.csv (long bursts, every
lens-delay model): the bar spans the trigger-aligned, onset-aligned and multi-pulse nulls, and the
ticks mark the ends of the all-burst range and of the multi-pulse range.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import style

with (Path(__file__).resolve().parents[2] / "analysis/output/windowed_delay.csv").open(encoding="utf-8") as fh:
    DELAY = [r for r in csv.DictReader(fh) if r["population"].startswith("long")]


def span(column, multi):
    values = [float(r[column]) for r in DELAY if r["rate"].endswith("multi-pulse only") == multi]
    return min(values), max(values)


GAMMA = [*span("sigma", False), *span("sigma", True)]
XRT = [*span("sigma_xrt", False), *span("sigma_xrt", True)]
PRIMARY = 2  # rows of this work, drawn darker
ROWS = [
    ("Delay, position, light curve", [(min(GAMMA), max(GAMMA))], GAMMA),
    ("... with XRT follow-up", [(min(XRT), max(XRT))], XRT),
    ("Baseline factor product", [(4.82, 6.94)], [4.82, 5.50, 6.94]),
    ("37,128-pair empirical null", [(5.26, 5.43)], [5.26, 5.43]),
    ("Adjusted XRT, no delay", [(3.5, 4.5)], []),
    ("Null/trials sensitivity", [(2.8, 5.6)], [3.7, 4.7]),
    ("Fisher method (Mathur 2026)", [(2.7, 4.6)], [4.1]),
]

style.apply()
fig, ax = plt.subplots(figsize=(style.COLUMN, 0.7 * style.COLUMN))
for i, (_label, spans, ticks) in enumerate(ROWS):
    y = len(ROWS) - 1 - i
    for lo, hi in spans:
        ax.plot([lo, hi], [y, y], color=style.PALETTE[0], linewidth=4, solid_capstyle="butt",
                alpha=1.0 if i < PRIMARY else 0.45)
    ax.plot(ticks, [y] * len(ticks), "|", color=style.INK, markersize=8)
ax.axvline(5, color=style.MUTED, linestyle="--", linewidth=0.7)
ax.set_yticks(range(len(ROWS)))
ax.set_yticklabels([r[0] for r in ROWS][::-1])
ax.tick_params(axis="y", which="minor", left=False, right=False)
ax.set_xlim(2, 7.5)
ax.set_ylim(-0.6, len(ROWS) - 0.4)
ax.set_xlabel(r"Reported significance ($\sigma$, two-sided)")
style.save(fig, "significance")
