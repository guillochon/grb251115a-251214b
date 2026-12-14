"""GBM light curves of both bursts from CTIME data, for panel (c) of Figure 2.

Downloads the five target CTIME files listed in analysis/output/ctime/heasarc.csv
(GRB 251115A: n6, n7, n8; GRB 251214B: n3, n4) to data/raw/gbm-ctime/ and checks them
against analysis/output/ctime/inputs.sha256. The curves come from the archived extraction of
the dimmed-control test (verify_dimmed.SCRIPT): 62 bins of 0.256 s from -3 s, CTIME
channels 0-4 (about 8-300 keV) summed over the detectors, a linear background, and
GRB 251115A shifted by -0.60 s. That reproduces r_256 = 0.819 of
analysis/output/ctime/benchmark.txt. The time axis is then moved to the onset axis of
data/lc_finding.csv by the offset that best matches the 251115A curve to the finding's GBM
curve. Both curves are peak-normalized.

    uv run python analysis/gbm_ctime_lc.py

Writes data/lc_gbm_ctime.csv.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import os
import urllib.request
from pathlib import Path

import numpy as np
import verify_dimmed as vd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "analysis" / "output" / "ctime"
RAW = ROOT / "data" / "raw" / "gbm-ctime"
CHANNELS = [0, 1, 2, 3, 4]
SHIFT_1 = -0.60  # s, analysis/output/ctime/benchmark.txt


def fetch() -> None:
    hashes = dict(reversed(line.split()) for line in (MANIFEST / "inputs.sha256").read_text().splitlines())
    with (MANIFEST / "heasarc.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["alias"][:3] in ("b1_", "b2_")]
    RAW.mkdir(parents=True, exist_ok=True)
    for r in rows:
        path = RAW / r["alias"]
        if not path.exists():
            req = urllib.request.Request(r["url"], headers={"User-Agent": "paper-analysis/1.0"})
            path.write_bytes(urllib.request.urlopen(req, timeout=120).read())
        if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[r["alias"]]:
            raise ValueError(f"unexpected contents of {path}")


def archive():
    os.environ["GRB_BLOOM_CACHE"] = str(RAW)
    os.environ["GRB_BLOOM_FIG"] = str(RAW / "unused.webp")
    spec = importlib.util.spec_from_file_location("dimmed_archive", vd.SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> None:
    fetch()
    m = archive()
    o1, b1 = m.bin62(*m.load_ctime_raw("b1", vd.DETECTORS[0]), CHANNELS, shift=SHIFT_1)
    o2, b2 = m.bin62(*m.load_ctime_raw("b2", vd.DETECTORS[1]), CHANNELS, shift=0.0)
    n1, n2 = o1 - b1, o2 - b2
    r = float(np.corrcoef(n1, n2)[0, 1])
    t = 0.5 * (m.EDGES62[:-1] + m.EDGES62[1:])

    with (ROOT / "data" / "lc_finding.csv").open(encoding="utf-8") as f:
        ref = list(csv.DictReader(f))
    t_ref = np.array([float(x["t_s"]) for x in ref])
    g_ref = np.array([float(x["gbm_251115a"]) for x in ref])
    shifts = np.arange(-4.0, 4.0, 0.008)
    inside = [(t_ref + s >= t[0]) & (t_ref + s <= t[-1]) for s in shifts]
    score = [np.corrcoef(np.interp(t_ref[k] + s, t, n1), g_ref[k])[0, 1] for s, k in zip(shifts, inside)]
    s0 = float(shifts[int(np.nanargmax(score))])
    print(f"r_256 (GBM-GBM, CTIME 8-300 keV) = {r:.3f}; onset offset {s0:+.3f} s")

    out = ROOT / "data" / "lc_gbm_ctime.csv"
    p1, p2 = n1.max(), n2.max()
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["t_s", "gbm_251115a", "gbm_251115a_err", "gbm_251214b", "gbm_251214b_err"])
        for i in range(len(t)):
            w.writerow([f"{t[i] - s0:.3f}", f"{n1[i] / p1:.4f}", f"{np.sqrt(max(o1[i], 0)) / p1:.4f}",
                        f"{n2[i] / p2:.4f}", f"{np.sqrt(max(o2[i], 0)) / p2:.4f}"])
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
