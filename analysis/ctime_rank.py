"""Single score with burst-disjoint training and evaluation.

Build a coarse likelihood ratio from correlation and the fixed count-ratio
joint deviance at its minimizing lag. Compare the product of this weight, a
Gaussian positional density and a lens delay density with the observed score.
Allow a stronger match in one dimension to offset a weaker match in another.
This is a new retrospective experiment, not the original blind search.
"""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from catalog_bounds import geometry, longitude_prob
from ctime_trials import CACHE, OUT, SEEDS, archive, benchmark, bins, correlations, draw, read_targets, verify, windows
from referee_trials import gaussian_cap
from significance import sigma

R_BINS = [0., .2, .4, .6, .7, .8, .9]
D_BINS = np.array([1., 1.5, 2.]) * 123
N = (len(R_BINS)+1)*(len(D_BINS)+1)


def category(m, a, b, ba, bb, ratio):
    """Brightness A fixed. B has shape (templates, 25 lags, 2 bands, 62 bins)."""
    n = len(b)
    db = np.broadcast_to(bb, b.shape)
    dev = m.poisson_dev_at_R(a.ravel(), ba.ravel(), b.reshape(n, 25, -1), db.reshape(n, 25, -1), ratio)
    j = dev.argmin(1)
    chosen = (b-db)[np.arange(n), j]
    r = correlations((a-ba).sum(0), chosen.sum(1))
    return np.searchsorted(R_BINS, r)*(len(D_BINS)+1) + np.searchsorted(D_BINS, dev.min(1))


def simulate(seed):
    m = archive()
    nets, bg, *_ = benchmark(m)
    lib = np.load(CACHE / "bloom_282_control.npz")
    profiles = m.build_templates(lib["softs"], lib["hards"], *nets, mode="trigger")
    ba, bb = np.repeat(bg[:, :, None], 62, axis=2)
    rng = np.random.default_rng(seed)
    a = draw(rng, profiles[:2], bg[0])
    b = windows(draw(rng, profiles[2:4], bg[1]))
    return np.stack([category(m, bright, b, ba, bb, nets[0]/nets[1]) for bright in a]).astype("uint8")


def reference():
    m = archive()
    nets = benchmark(m)[0]
    raw1, raw2 = read_targets(m)
    offset = m.EDGES62[0] - m.EDGES_WIDE[m.I0]
    a, ba = bins(m, raw1, offset)
    b, bb = np.stack([bins(m, raw2, offset - sh*.256) for sh in m.SHIFTS], axis=1)
    return int(category(m, a, b[None], ba, bb, nets[0]/nets[1])[0])


def hist(data, idx):
    values = data[:, idx][:, :, idx]
    twin = np.eye(len(idx), dtype=bool)
    return [np.bincount(values[:, mask].ravel(), minlength=N) for mask in (twin, ~twin)]


def weights(train):
    """Half-count per cell to keep an empty training cell finite."""
    a, b = (h+0.5 for h in train)
    return (a/a.sum())/(b/b.sum())


def shared_sum(p, i, j):
    """Sum products over unordered pairs of distinct edges with a shared endpoint."""
    degree = np.bincount(np.r_[i, j], weights=np.tile(p, 2))
    return max(0., float(degree @ degree / 2 - p @ p))


def evaluate(geo, lr, obs, test):
    v, log_ratio, v_ref, sep, d1, d2, i, j = geo
    cap = gaussian_cap(v, log_ratio + np.log(lr.max()/lr[obs]), v_ref, sep)
    use = cap > 0
    # For disjoint edges, assume independent waveform marks. Shared
    # edges can be arbitrarily dependent given the same marginal LR
    # distribution. Their expected intersection is maximized by assigning
    # the same LR to both, since both cap areas increase with LR.
    area, adjacent = [], []
    rate = test[1]/test[1].sum()
    for weight in lr:
        if weight == 0:
            area.append([0., 0.])
            adjacent.append([0., 0.])
            continue
        p = gaussian_cap(v[use], log_ratio[use]+np.log(weight/lr[obs]), v_ref, sep)
        pair = [p, longitude_prob(p, d1[use], d2[use])]
        area.append([q.sum() for q in pair])
        adjacent.append([shared_sum(q, i[use], j[use]) for q in pair])
    result = {}
    for axis, sky in enumerate(("iso", "longitude")):
        upper = float(rate @ np.array(area)[:, axis])
        lower = max(0., upper - upper**2/2 - float(rate @ np.array(adjacent)[:, axis]))
        result.update({sky+"_upper": upper, sky+"_lower": lower,
                       sky+"_z": sigma(upper), sky+"_z_high": sigma(lower) if lower else None})
    return result


def analyze():
    lib = np.load(OUT / "rank_cells.npz")
    data, obs = lib["cells"], int(lib["obs"])
    geo = geometry()
    rows = []
    for variant in ("original", "pool high r"):
        # Merge the last two correlation bins in the sensitivity run.
        merged = np.where(data >= 28, data - 4, data) if variant != "original" else data
        for split in range(5):
            halves = np.array_split(np.random.default_rng(251115+split).permutation(data.shape[1]), 2)
            for side in (0, 1):
                train, test = hist(merged, halves[side]), hist(merged, halves[1-side])
                lr = weights(train)
                if variant != "original":
                    lr[28:] = 0
                top = lr >= lr[obs]
                rows.append(dict(variant=variant, split=split, train_half=side, cell=obs, train_lr=lr[obs],
                                 heldout_efficiency=test[0][top].sum()/test[0].sum(),
                                 heldout_rate=test[1][top].sum()/test[1].sum(), **evaluate(geo, lr, obs, test)))
    with (OUT / "rank_checks.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--saved", action="store_true")
    args = parser.parse_args()
    if not args.saved:
        verify()
        with ProcessPoolExecutor(4) as pool:
            cells = np.stack(list(pool.map(simulate, SEEDS)))
        np.savez_compressed(OUT / "rank_cells.npz", cells=cells, obs=reference())
    analyze()
