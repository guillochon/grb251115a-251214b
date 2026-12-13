"""Resample distinct bursts, preserving shared light curves, role and seed.
Run after ctime_trials.py. With --saved, use the checked-in compressed pass masks.
"""
import argparse
import csv
import json
import math

import numpy as np
from ctime_trials import CACHE, MODES, OUT, SEEDS
from significance import sigma

CUTS = ("historical screen", "fixed", "grid", "grid r only")
REPS = 10000


def bootstrap(events, members, weights):
    """Weighted directed edges. Never match a resampled burst with itself.

    Each weight vector is a multinomial resample of burst IDs. All ten draws
    of a given pair travel together. The denominator counts only distinct IDs.
    """
    counts = events.sum(axis=0)
    mask = members[:, None] & members[None, :]
    if np.diagonal(counts).any():
        raise ValueError("self match")
    counts = counts * mask
    n = int(members.sum())
    trials = len(events) * n * (n-1)
    sub = weights[:, members]
    denom = len(events) * (sub.sum(1)**2 - (sub**2).sum(1))
    i, j = np.nonzero(counts)
    hits = np.zeros(len(weights))
    for k in range(0, len(i), 64):
        u, v = i[k:k+64], j[k:k+64]
        hits += ((weights[:, u] * weights[:, v]) * counts[u, v]).sum(1)
    q = hits / denom
    lo, hi = np.quantile(q, [0.025, 0.975])
    influence = counts.sum(0) + counts.sum(1)
    rates = (counts.sum() - influence[members]) / (len(events) * (n-1) * (n-2))
    return dict(n=n, draws=trials, hits=int(counts.sum()), pairs=int(np.triu(counts + counts.T, 1).astype(bool).sum()),
                rate=float(counts.sum()/trials), low=float(lo), high=float(hi), zero_fraction=float((hits == 0).mean()),
                loo_min=float(rates.min()), loo_max=float(rates.max()), max_incident=int(influence.max()),
                forward=int(np.triu(counts).sum()), reverse=int(np.tril(counts).sum()))


def write(name, rows):
    with (OUT / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()})


def pack():
    arrays = {}
    for mode in MODES:
        files = [np.load(CACHE / f"{mode}-{s}.npz") for s in SEEDS]
        if not all(np.array_equal(f["peaks"], files[0]["peaks"]) for f in files):
            raise ValueError("pulse labels changed across seeds")
        arrays[mode] = np.stack([f["outcome"] for f in files])
        arrays[mode+"_peaks"] = files[0]["peaks"]
        arrays[mode+"_anchored"] = np.stack([f["anchored"] for f in files])
    np.savez_compressed(OUT / "pass_masks.npz", **arrays)


def propagate(rows):
    with (OUT.parent / "referee_trials.csv").open() as f:
        catalog = list(csv.DictReader(f))
    for score in ("overlap", "Gaussian zero=2as", "Gaussian zero=60as"):
        for pop in ("catalog", "both GBM", "both GBM 8-25 s"):
            sky = [r for r in catalog if r["score"] == score and r["population"] == pop]
            for models in ("individual", "union"):
                areas = [float(r["expected_sky"]) for r in sky if (r["model"] == "any of nine") == (models == "union")]
                for cut in ("fixed", "grid", "grid r only"):
                    # The grid is a trigger-based target comparison. The onset
                    # template exercise is reported separately as a stress test.
                    subset = [r for r in rows if r["population"] == "all" and r["cut"] == cut
                              and (cut == "fixed" or r["mode"] == "trigger")]
                    lo = -math.expm1(-min(areas)*min(r["rate"] for r in subset))
                    hi = -math.expm1(-max(areas)*max(r["rate"] for r in subset))
                    yield dict(score=score, sample=pop, models=models, cut=cut,
                               p_min=lo, p_max=hi, z_min=sigma(hi), z_max=sigma(lo),
                               sensitivity_min=min(areas)*min(r["low"] for r in subset),
                               sensitivity_max=max(areas)*max(r["high"] for r in subset))


def main(saved):
    if not saved:
        pack()
    data = np.load(OUT / "pass_masks.npz")
    n = len((OUT / "control_ids.txt").read_text().splitlines())
    rng = np.random.default_rng(251115)
    weights = rng.multinomial(n, np.full(n, 1/n), size=REPS)
    rows, audit = [], {}
    for mode in MODES:
        events = data[mode]
        audit[mode] = dict(anchor_hits=int(data[mode+"_anchored"].sum()), anchor_draws=data[mode+"_anchored"].size,
                           historical_three_seeds=np.triu(events[:3, 0]).sum(axis=(1, 2)).tolist(),
                           hits_by_seed=events[:, 1].sum(axis=(1, 2)).tolist())
        for k, cut in enumerate(CUTS):
            for pop, members in [("all", np.ones(n, bool)), ("multi", data[mode+"_peaks"] >= 2)]:
                rows.append(dict(mode=mode, cut=cut, population=pop, **bootstrap(events[:, k], members, weights)))
    write("rates.csv", rows)
    write("sky_sensitivity.csv", list(propagate(rows)))
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--saved", action="store_true")
    main(parser.parse_args().saved)
