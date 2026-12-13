"""Population efficiency at the observed count levels and target morphology check."""
import json

import numpy as np
from ctime_trials import CACHE, MODES, OUT, SEEDS, archive, benchmark, draw, read_targets, score, verify, windows


def wide_net(m, raw):
    """Rebin target detector sums on the same wide grid as the archived controls."""
    t, dt, counts = raw
    side = ((t >= -120) & (t <= -15)) | ((t >= 40) & (t <= 200))
    edges = m.EDGES_WIDE
    times = (edges[1:] + edges[:-1]) / 2
    totals = np.histogram(t, edges, weights=dt)[0]
    out = []
    for channels in ([0, 1, 2], [3, 4]):
        c = counts[:, channels].sum(1)
        coeff = np.polyfit(t[side], c[side] / np.maximum(dt[side], 1e-6), 1)
        summed = np.histogram(t, edges, weights=c)[0]
        out.append(np.where(totals > 0, 0.256 * (summed / np.maximum(totals, 1e-6) - np.polyval(coeff, times)), 0))
    return np.array(out)


def main():
    verify()
    m = archive()
    nets, bg, _, original, grid, _ = benchmark(m)
    ba, bb = np.repeat(bg[:, :, None], 62, axis=2)
    lib = np.load(CACHE / "bloom_282_control.npz")
    soft, hard = np.stack([wide_net(m, raw) for raw in read_targets(m)], axis=1)
    results = {}
    for mode in MODES:
        peaks = m.build_templates(soft, hard, *nets, mode=mode)[4]
        profiles = m.build_templates(lib["softs"], lib["hards"], *nets, mode=mode)
        passes = []
        for seed in SEEDS:
            # The unused diagonal of the null experiment, with independent
            # bright and faint noise on the same underlying burst.
            rng = np.random.default_rng(seed)
            a = draw(rng, profiles[:2], bg[0])
            b = windows(draw(rng, profiles[2:4], bg[1]))
            for i, item in enumerate(a):
                r, p, _ = score(m, item, b[i:i+1], ba, bb, nets[0]/nets[1], np.stack([original, grid]))
                passes.append([p[0, 0], p[1, 0], r[0] >= grid[2]])
        passed = np.array(passes)
        multi = np.tile(profiles[4] >= 2, len(SEEDS))
        results[mode] = dict(observed_peaks=peaks.tolist(), trials=len(passes), successes=passed.sum(0).tolist(),
                             multi_trials=int(multi.sum()), multi_successes=passed[multi].sum(0).tolist())
    print(results)
    (OUT / "injections.json").write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    main()
