"""Test sample membership with the same simulated photons for retained IDs.

Enumerate every omission of two templates from the 281, and exclude 2026
templates separately. This is conditional on the available profiles and noise.
It cannot identify the historic sample or reproduce its random stream.
"""
import csv

import numpy as np
from ctime_summary import CUTS
from ctime_trials import MODES, OUT


def leave_two(events):
    """Hit totals for i < j omitted, counting edges between them only once."""
    counts = events.sum(axis=0).astype(np.int64)
    if np.diagonal(counts).any():
        raise ValueError("self comparison")
    incident = counts + counts.T
    degree = incident.sum(axis=0)
    i, j = np.triu_indices(len(counts), 1)
    return counts.sum() - degree[i] - degree[j] + incident[i, j]


def main():
    lib = np.load(OUT / "pass_masks.npz")
    ids = (OUT / "control_ids.txt").read_text().splitlines()
    early = np.array([name[2:8] < "260101" for name in ids])
    rows = []
    for mode in MODES:
        for index, cut in enumerate(CUTS):
            for scenario, events in [
                ("ten seeds both roles", lib[mode][:, index]),
                ("three seeds forward", np.triu(lib[mode][:3, index])),
            ]:
                hits = leave_two(events)
                m = len(ids)-2
                denom = len(events) * m * (m-1) // (2 if scenario == "three seeds forward" else 1)
                n = int(early.sum())
                draws = len(events) * n * (n-1) // (2 if scenario == "three seeds forward" else 1)
                rows.append(dict(mode=mode, cut=cut, scenario=scenario, subsets=len(hits),
                                 comparisons=denom, min_hits=hits.min(), max_hits=hits.max(),
                                 min_rate=hits.min()/denom, max_rate=hits.max()/denom,
                                 through_2025_n=n, through_2025_rate=events[:, early][:, :, early].sum()/draws))
    with (OUT / "membership.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
