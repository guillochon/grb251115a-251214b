"""Offline 281-burst CTIME study. Run python analysis/ctime_trials.py.

Use archived extraction and Poisson likelihood primitives without editing the
snapshot. Retain pair identities and both role assignments. Only fit the free
ratio for pairs that can pass the correlation cut. Also save the one-dimensional
correlation at minimum fixed-ratio two-band deviance for all pairs.
"""
import argparse
import importlib.util
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import fetch_ctime
import numpy as np
import verify_dimmed as vd

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".ctime-replay"
OUT = ROOT / "analysis/output/ctime"
MODES = ("trigger", "active")
SEEDS = tuple(range(2026, 2036))


def archive():
    os.environ["GRB_BLOOM_CACHE"] = str(CACHE)
    spec = importlib.util.spec_from_file_location("original", vd.SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_targets(m):
    raw = [m.load_ctime_raw(p, det) for p, _, _, det in vd.targets()]
    return raw


def bins(m, raw, shift):
    return np.array([m.bin62(*raw, channels, shift=shift) for channels in ([0, 1, 2], [3, 4])]).transpose(1, 0, 2)


def metrics(m, a, b):
    d, _, r = m.exact_same_shape(*a.sum(axis=1), *b.sum(axis=1))
    joint, _, _ = m.exact_same_shape(*a.reshape(2, -1), *b.reshape(2, -1))
    return np.array([joint, d, r])


def benchmark(m):
    raw1, raw2 = read_targets(m)
    a, b = bins(m, raw1, -0.60), bins(m, raw2, 0)
    nets = np.array([(s[0] - s[1]).sum() for s in (a, b)])
    bg = np.array([np.median(s[1], axis=1) for s in (a, b)])
    # Diagnostic with the same lag grid and reference bin edges used to
    # simulate the controls. The first control bin starts at -2.928 s.
    offset = m.EDGES62[0] - m.EDGES_WIDE[m.I0]
    fixed = bins(m, raw1, offset)
    scan = np.array([bins(m, raw2, offset - sh * 0.256) for sh in m.SHIFTS])
    dev = m.poisson_dev_at_R(*fixed.reshape(2, -1), *scan.transpose(1, 0, 2, 3).reshape(2, len(scan), -1),
                             nets[0] / nets[1])
    best = int(dev.argmin())
    return nets, bg, a, metrics(m, a, b), metrics(m, fixed, scan[best]), int(m.SHIFTS[best])


def windows(b):
    # (burst, 2, time) -> (burst, lag, 2, bin)
    return np.lib.stride_tricks.sliding_window_view(b, 62, axis=-1)[:, :, :25].transpose(0, 2, 1, 3)


def correlations(a, b):
    x = a - a.mean(axis=-1, keepdims=True)
    y = b - b.mean(axis=-1, keepdims=True)
    return (x * y).sum(-1) / np.sqrt((x*x).sum(-1) * (y*y).sum(-1))


def score(m, a, b, ba, bb, ratio, cuts):
    """One bright profile vs many dim profiles. cuts rows are joint D, broad D, r."""
    nb = len(b)
    dev = m.poisson_dev_at_R(a.ravel(), ba.ravel(), b.reshape(nb, 25, -1), bb.ravel(), ratio)
    lag = dev.argmin(1)
    at = b[np.arange(nb), lag]
    broad = a.sum(0)
    r = correlations(broad - ba.sum(0), (at - bb).sum(1))
    passed = np.zeros((len(cuts), nb), bool)
    screened = np.zeros(nb, bool)
    for j in np.flatnonzero(r >= cuts[:, 2].min()):
        joint = m.exact_same_shape(a.ravel(), ba.ravel(), at[j].ravel(), bb.ravel())[0]
        if joint > cuts[:, 0].max():
            continue
        d = m.exact_same_shape(broad, ba.sum(0), at[j].sum(0), bb.sum(0))[0]
        passed[:, j] = (joint <= cuts[:, 0]) & (d <= cuts[:, 1]) & (r[j] >= cuts[:, 2])
        if passed[0, j]:
            screened[j] = dev[j, lag[j]] < 165 or m.poisson_dev_at_R(
                broad, ba.sum(0), b[j].sum(1), bb.sum(0), ratio).min() < 90
    return r, passed, screened


def draw(rng, templates, background):
    return np.stack([rng.poisson(signal + level).astype(float)
                     for signal, level in zip(templates, background, strict=True)], axis=1)


def run(job):
    mode, seed = job
    m = archive()
    nets, bg, real, original, grid, _ = benchmark(m)
    lib = np.load(CACHE / "bloom_282_control.npz")
    profiles = m.build_templates(lib["softs"], lib["hards"], *nets, mode=mode)
    rng = np.random.default_rng(seed)
    ratio = nets[0] / nets[1]
    ba, bb = np.repeat(bg[:, :, None], 62, axis=2)
    cuts = np.stack([original, grid])
    a = draw(rng, profiles[:2], bg[0])
    b = windows(draw(rng, profiles[2:4], bg[1]))
    n = len(a)
    outcome = np.zeros((4, n, n), bool)
    for i in range(n):
        js = np.flatnonzero(np.arange(n) != i)
        r, passed, screened = score(m, a[i], b[js], ba, bb, ratio, cuts)
        outcome[:, i, js] = np.stack([screened, *passed, r >= grid[2]])
    rng = np.random.default_rng(3000 + seed - SEEDS[0])
    anchor = windows(draw(rng, profiles[2:4], bg[1]))
    anchored = score(m, real[0], anchor, real[1], bb, ratio, cuts[:1])[1][0]
    np.savez_compressed(CACHE / f"{mode}-{seed}.npz", outcome=outcome, anchored=anchored, peaks=profiles[4])
    return mode, seed, outcome.sum(axis=(1, 2)).tolist(), int(anchored.sum())


def verify():
    fetch_ctime.prepare(CACHE, check_only=True)
    lib = np.load(CACHE / "bloom_282_control.npz")
    names = (OUT / "control_ids.txt").read_text().splitlines()
    if len(set(names)) != 281 or lib["bns"].tolist() != names:
        raise ValueError("Unexpected control library or ordering")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    verify()
    nets, bg, _, fixed, grid, lag = benchmark(archive())
    record = dict(net=nets.tolist(), background=bg.tolist(), fixed=fixed.tolist(), grid=grid.tolist(), lag_bins=lag)
    print(record, flush=True)
    (OUT / "thresholds.json").write_text(json.dumps(record, indent=2) + "\n")
    with ProcessPoolExecutor(args.workers) as pool:
        for result in pool.map(run, [(mode, seed) for seed in SEEDS for mode in MODES]):
            print(result, flush=True)
