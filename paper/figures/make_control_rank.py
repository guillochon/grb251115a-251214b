"""Plot the separate-burst ranking checks and the fixed waveform cuts.

Run python paper/figures/make_control_rank.py with the archived CSVs.
"""
import csv

import matplotlib.pyplot as plt
import numpy as np
import style


def read(name):
    with (style.ROOT / "analysis/output/ctime" / name).open() as f:
        return list(csv.DictReader(f))


def main():
    style.apply()
    rows = read("rank_checks.csv")
    cuts = read("catalog_bounds.csv")
    fig, ax = plt.subplots(figsize=(style.COLUMN, 2.47))
    for i, key in enumerate(["original", "pool high r"]):
        selected = [r for r in rows if r["variant"] == key]
        for split in range(5):
            pair = sorted((r for r in selected if int(r["split"]) == split), key=lambda r: r["train_half"])
            x = [float(r["iso_z"]) for r in pair]
            y = (4 - 3*i) + (2 - split)*.46
            # Offset vertically to keep nearly equal estimates distinguishable.
            ax.plot(x, [y-.075, y+.075], lw=.55, color=style.MUTED, zorder=1)
            for z, shift, marker in zip(x, [-.075, .075], ["o", "s"], strict=True):
                ax.scatter(z, y+shift, s=15, marker=marker,
                           color=style.PALETTE[i], edgecolor="white", lw=.32, zorder=2)
    for y, key in [(6, "grid"), (5.5, "grid r only")]:
        r = next(t for t in cuts if t["sky"] == "isotropic" and t["cut"] == key)
        ax.scatter(float(r["sigma_min"]), y, s=28, marker="D", color=style.INK)
    ax.axhline(5.2, color=style.MUTED, linewidth=.5)
    ax.axhline(2.5, color=style.MUTED, linewidth=.5)
    ax.set_yticks([6, 5.5, 4, 1], ["Three cuts", "Correlation", "Joint score", "Pooled bins"])
    ax.set_ylim(-.3, 6.45)
    ax.set_xlim(3, 5)
    ax.set_xticks(np.arange(3, 5.01, .5))
    ax.set_xlabel(r"Model equivalent ($\sigma$, two-sided)")
    ax.set_axisbelow(True)
    ax.grid(axis="x", alpha=.25)
    ax.tick_params(axis="y", which="both", length=0)
    fig.subplots_adjust(left=.24, right=.965, bottom=.21, top=.98)
    style.save(fig, "control_rank")


if __name__ == "__main__":
    main()
