"""Global false-alarm rate of the Mg II doublet search in the X-shooter spectrum (Appendix B).

Runs the search and scoring of analysis/xshooter_absorption.py, unchanged, on spectra that
contain no real doublet and records the maximum score of each:

1. Gaussian noise realizations: the smoothed continuum of each arm plus independent noise
   drawn from the pipeline error spectrum. These keep the wavelength-dependent noise and the
   telluric masks but not correlations between pixels.
2. The real spectrum searched for fake doublets: the 2803 A line is replaced by one whose
   spacing from 2796 A is k times the Mg II spacing. These keep the real noise, its
   correlations and the residuals near telluric bands.

Also measures rest-frame equivalent widths at z = 2.186 of the lines invoked as absent.

    uv run python analysis/mgii_calibration.py

Writes analysis/output/mgii_calibration.txt.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import ndimage

import xshooter_absorption as xa

ROOT = Path(__file__).resolve().parents[1]
N_NOISE = 200
SPACINGS = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0]
Z_CAND = 2.1856
OTHER_LINES = {"C IV 1548": 1548.20, "C IV 1551": 1550.78, "Al II 1671": 1670.79,
               "Fe II 2344": 2344.21, "Fe II 2383": 2382.77, "Fe II 2600": 2600.17}


def score(r):
    s1, s2 = r["ew2796"] / r["err2796"], r["ew2803"] / r["err2803"]
    ok = (r["ew2803"] + 2 * r["err2803"] >= 0.5 * (r["ew2796"] - 2 * r["err2796"])) and \
         (r["ew2803"] - 2 * r["err2803"] <= r["ew2796"] + 2 * r["err2796"])
    return min(s1, s2) if ok else -np.inf


def max_score(arms):
    return max(score(r) for r in xa.mgii_search(arms))


def smooth(arm):
    dw = np.median(np.diff(arm["w"]))
    c = ndimage.median_filter(arm["f"], size=int(xa.CONT_WIDTH_A / dw) | 1, mode="nearest")
    return ndimage.uniform_filter1d(c, size=int(xa.CONT_WIDTH_A / dw / 3) | 1, mode="nearest")


def ew_at(arms, lam0, z):
    lc = lam0 * (1 + z)
    for name in ["UVB", "VIS", "NIR"]:
        a = arms[name]
        w, f, e = a["w"], a["f"], a["e"]
        if not (w.min() + 50 < lc < w.max() - 50):
            continue
        half = lc * xa.BOX_KMS / xa.C_KMS
        s = (w > lc - half) & (w < lc + half)
        c = smooth(a)[s]
        if np.median(c) <= 0:
            return name, None
        pix = np.gradient(w)[s]
        return name, (np.sum((1 - f[s] / c) * pix) / (1 + z),
                      np.sqrt(np.sum((e[s] / c * pix) ** 2)) / (1 + z), bool(xa.telluric(w[s]).any()))
    return None, None


def main() -> None:
    arms = xa.load()
    out = []
    observed = max_score(arms)
    out.append(f"observed maximum doublet score: {observed:.2f}")

    rng = np.random.default_rng(20261213)
    noise = []
    for _ in range(N_NOISE):
        sim = {k: dict(v) for k, v in arms.items()}
        for name in ["VIS", "NIR"]:
            a = arms[name]
            sim[name]["f"] = smooth(a) + rng.normal(0.0, a["e"])
        noise.append(max_score(sim))
    noise = np.array(noise)
    k = int((noise >= observed).sum())
    out.append(f"Gaussian noise realizations: {k} of {N_NOISE} reach {observed:.2f} "
               f"({k / N_NOISE:.2f}); median maximum {np.median(noise):.2f}")

    fake = []
    for f in SPACINGS:
        xa.MGII = (2796.354, 2796.354 + f * (2803.531 - 2796.354))
        fake.append(max_score(arms))
    xa.MGII = (2796.354, 2803.531)
    fake = np.array(fake)
    k = int((fake >= observed).sum())
    out.append(f"fake doublet spacings {SPACINGS[0]}-{SPACINGS[-1]} x Mg II in the real spectrum: "
               f"{k} of {len(SPACINGS)} reach {observed:.2f}; maxima " + ", ".join(f"{x:.2f}" for x in fake))

    out.append(f"rest-frame equivalent widths at z = {Z_CAND} (box of {xa.BOX_KMS:.0f} km/s):")
    for name, lam0 in OTHER_LINES.items():
        arm, m = ew_at(arms, lam0, Z_CAND)
        if m is None:
            out.append(f"  {name}: no usable continuum" + (f" ({arm})" if arm else " (not covered)"))
        else:
            out.append(f"  {name} ({arm}, {lam0 * (1 + Z_CAND):.0f} A): {m[0]:.2f} +/- {m[1]:.2f} A, "
                       f"3 sigma < {max(m[0], 0) + 3 * m[1]:.1f} A" + (" (telluric)" if m[2] else ""))
    text = "\n".join(out)
    print(text)
    (ROOT / "analysis" / "output" / "mgii_calibration.txt").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
