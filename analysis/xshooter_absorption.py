"""What the X-shooter spectrum of the afterglow of GRB 251214B says about its redshift.

The spectrum (ESO programme 114.27PZ.015, 2025-12-15, 2 x 600 s, airmass 1.77; GCN 43131) is
public as pipeline-reduced, flux-calibrated 1D spectra in the three arms. The script

1. bins the continuum in 100 A windows and finds where the afterglow is detected. Flux at
   wavelength lambda rules out Lyman-alpha absorption there, so the bluest detected window
   gives an upper limit on the redshift.
2. searches for the Mg II 2796, 2803 doublet, usually the strongest absorption line in GRB
   afterglow spectra, over every redshift where both lines fall in the VIS or NIR arm away
   from strong telluric bands. At each trial redshift it measures the equivalent width of
   both lines in boxes of +/-150 km/s against a running-median continuum, and combines them
   with the 2:1 to 1:1 doublet ratio allowed by saturation. It reports the most significant
   candidates and the 3 sigma upper limit on the rest-frame equivalent width of Mg II 2796.

    uv run python analysis/xshooter_absorption.py

Inputs: data/raw/eso-xshooter-114.27PZ.015/*.fits (ESO archive, downloaded 2026-12-12).
Writes analysis/output/xshooter_absorption.txt and analysis/output/xshooter_mgii_limits.csv.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "eso-xshooter-114.27PZ.015"
OUT = ROOT / "analysis" / "output"

C_KMS = 299792.458
MGII = (2796.354, 2803.531)  # vacuum rest wavelengths (A)
LYA = 1215.67
BOX_KMS = 150.0
CONT_WIDTH_A = 60.0  # running-median continuum window
# Strong telluric absorption (observed A, air/vacuum difference negligible here)
TELLURIC = [(6860, 6960), (7160, 7340), (7590, 7710), (8120, 8350), (8940, 9850),
            (11000, 11600), (13000, 15000), (17800, 19800)]


# band, approximate center (A), AB magnitude of the blend at 15.74 h (GCN 43131), AB magnitude
# of the galaxy (Legacy Survey DR10, as quoted in the finding)
BANDS_DILUTION = [("g", 4770.0, 23.15, 23.70), ("r", 6230.0, 22.19, 22.37), ("z", 9130.0, 20.76, 21.12)]


def afterglow_share(lam):
    lams = [b[1] for b in BANDS_DILUTION]
    shares = [1 - 10 ** (-0.4 * (b[3] - b[2])) for b in BANDS_DILUTION]
    return float(np.interp(lam, lams, shares))


def load():
    arms = {}
    for f in sorted(RAW.glob("*.fits")):
        h = fits.open(f)
        arm = h[0].header["HIERARCH ESO SEQ ARM"]
        t = h[1].data
        w = t["WAVE"][0] * 10.0  # nm -> A
        fl = t["FLUX"][0].astype(float)
        er = t["ERR"][0].astype(float)
        q = t["QUAL"][0]
        ok = (q == 0) & np.isfinite(fl) & np.isfinite(er) & (er > 0)
        arms[arm] = dict(w=w[ok], f=fl[ok], e=er[ok], hdr=h[0].header)
    return arms


def telluric(w):
    m = np.zeros_like(w, dtype=bool)
    for a, b in TELLURIC:
        m |= (w > a) & (w < b)
    return m


def continuum_windows(arm, width=100.0):
    w, f, e = arm["w"], arm["f"], arm["e"]
    edges = np.arange(np.floor(w.min() / width) * width, w.max() + width, width)
    rows = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        s = (w >= a) & (w < b) & ~telluric(w)
        if s.sum() < 50:
            continue
        iv = 1 / e[s] ** 2
        mean = np.sum(f[s] * iv) / np.sum(iv)
        err = 1 / np.sqrt(np.sum(iv))
        rows.append((0.5 * (a + b), mean, err, mean / err))
    return rows


def mgii_search(arms):
    rows = []
    for arm_name in ["VIS", "NIR"]:
        arm = arms[arm_name]
        w, f, e = arm["w"], arm["f"], arm["e"]
        # running-median continuum in a window of CONT_WIDTH_A
        dw = np.median(np.diff(w))
        cont = ndimage.median_filter(f, size=int(CONT_WIDTH_A / dw) | 1, mode="nearest")
        cont = ndimage.uniform_filter1d(cont, size=int(CONT_WIDTH_A / dw / 3) | 1, mode="nearest")
        bad = telluric(w)
        zmin = w.min() / MGII[0] - 1 + 0.002
        zmax = w.max() / MGII[1] - 1 - 0.002
        z = zmin
        while z < zmax:
            ews, errs = [], []
            okz = True
            for lam0 in MGII:
                lc = lam0 * (1 + z)
                half = lc * BOX_KMS / C_KMS
                s = (w > lc - half) & (w < lc + half)
                if s.sum() < 5 or bad[s].any() or np.median(cont[s]) <= 0:
                    okz = False
                    break
                c = cont[s]
                pix = np.gradient(w)[s]
                ew = np.sum((1 - f[s] / c) * pix) / (1 + z)
                err = np.sqrt(np.sum((e[s] / c * pix) ** 2)) / (1 + z)
                ews.append(ew)
                errs.append(err)
            if okz:
                ew_c = (ews[0] / errs[0] ** 2 + ews[1] / errs[1] ** 2) / (1 / errs[0] ** 2 + 1 / errs[1] ** 2)
                err_c = 1 / np.sqrt(1 / errs[0] ** 2 + 1 / errs[1] ** 2)
                rows.append(dict(arm=arm_name, z=z, ew2796=ews[0], err2796=errs[0], ew2803=ews[1],
                                 err2803=errs[1], snr_doublet=ew_c / err_c,
                                 cont_snr=float(np.median(cont[(w > MGII[0] * (1 + z) - 20) &
                                                               (w < MGII[0] * (1 + z) + 20)] /
                                                          e[(w > MGII[0] * (1 + z) - 20) &
                                                            (w < MGII[0] * (1 + z) + 20)]))))
            z += 0.25 * BOX_KMS / C_KMS * (1 + z)
    return rows


def main() -> None:
    arms = load()
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    h = arms["VIS"]["hdr"]
    say(f"X-shooter, {h.get('DATE-OBS')}, programme {h.get('HIERARCH ESO OBS PROG ID')}, "
        f"exposure {h.get('EXPTIME')} s per arm, airmass {h.get('HIERARCH ESO TEL AIRM START')}")
    say()
    say("Continuum in 100 A windows (telluric bands masked): center, mean flux, error, S/N")
    detected = []
    for arm_name in ["UVB", "VIS", "NIR"]:
        for c, m, er, snr in continuum_windows(arms[arm_name]):
            say(f"  {arm_name} {c:7.0f} A  {m: .3e}  {er:.1e}  {snr:5.1f}")
            if snr > 3:
                detected.append(c)
    blue = min(detected)
    say()
    say(f"bluest 100 A window with the continuum above 3 sigma: {blue:.0f} A")
    say(f"  Lyman-alpha there would need z > {blue / LYA - 1:.2f}; detection rules out a forest blueward "
        f"of it only up to that redshift, so z < {(blue + 50) / LYA - 1:.1f}")
    rows = mgii_search(arms)
    say()
    say(f"Mg II doublet search: {len(rows)} trial redshifts, "
        f"z = {min(r['z'] for r in rows):.3f}-{max(r['z'] for r in rows):.3f} (telluric bands excluded)")
    # A real doublet has both lines in absorption with 0.5 <= W2803/W2796 <= 1 (optically thin
    # to saturated); score each trial by the weaker line's significance, allowing 2 sigma slack
    # on the ratio.
    def doublet_score(r):
        s1, s2 = r["ew2796"] / r["err2796"], r["ew2803"] / r["err2803"]
        ratio_ok = (r["ew2803"] + 2 * r["err2803"] >= 0.5 * (r["ew2796"] - 2 * r["err2796"])) and (r["ew2803"] - 2 * r["err2803"] <= r["ew2796"] + 2 * r["err2796"])
        return min(s1, s2) if ratio_ok else -np.inf
    for r in rows:
        r["doublet_score"] = doublet_score(r)
    top = sorted(rows, key=lambda r: -r["doublet_score"])[:8]
    say("  most significant doublet candidates (rest EW in A; score = S/N of the weaker line):")
    for r in top:
        say(f"    z = {r['z']:.4f} ({r['arm']}): W2796 = {r['ew2796']:.2f} +/- {r['err2796']:.2f}, "
            f"W2803 = {r['ew2803']:.2f} +/- {r['err2803']:.2f}, score {r['doublet_score']:.1f}")
    with (OUT / "xshooter_mgii_limits.csv").open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    # 3 sigma limits in redshift ranges: on Mg II 2796, and on the sum of the doublet, which is
    # what the low-resolution sample of de Ugarte Postigo et al. (2012, Table 1) measures: a
    # log-normal with 10^<log EW> = 3.76 A and sigma = 0.30 dex, 27 detections and 4 limits.
    sample_mean, sample_sig = np.log10(3.76), 0.30
    # The galaxy under the afterglow dilutes any afterglow absorption line. Its share of the
    # light at the time of the spectrum comes from the X-shooter acquisition photometry of the
    # blend (GCN 43131) and the Legacy Survey DR10 photometry of the galaxy (finding), and is
    # interpolated linearly in wavelength between the band centers. The slit and the
    # acquisition aperture need not catch the same share of the galaxy, so this is approximate.
    say()
    say("  share of the light from the afterglow at the time of the spectrum:")
    for band, lam, m_tot, m_gal in BANDS_DILUTION:
        say(f"    {band} ({lam:.0f} A): blend {m_tot}, galaxy {m_gal}, afterglow share "
            f"{afterglow_share(lam):.2f}")
    say()
    say("  3 sigma upper limits on rest-frame equivalent widths (median over trials) against the")
    say("  total continuum, the summed doublet against the afterglow alone, and the fraction of the")
    say("  de Ugarte Postigo et al. (2012) afterglows with a weaker doublet than that limit:")
    edges = [0.90, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.65, 3.0, 4.0, 5.0, 6.5]
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        s = [r for r in rows if a <= r["z"] < b]
        if not s:
            say(f"    {a:.2f} < z < {b:.2f}: not covered (telluric or arm edges)")
            continue
        lim = np.median([3 * r["err2796"] for r in s])
        lim_sum = np.median([3 * np.hypot(r["err2796"], r["err2803"]) for r in s])
        lim_ag = np.median([3 * np.hypot(r["err2796"], r["err2803"])
                            / afterglow_share(MGII[0] * (1 + r["z"])) for r in s])
        frac = 0.5 * (1 + math.erf((np.log10(lim_ag) - sample_mean) / (sample_sig * math.sqrt(2))))
        say(f"    {a:.2f} < z < {b:.2f}: W2796 < {lim:.1f} A, sum < {lim_sum:.1f} A of the total, "
            f"< {lim_ag:.0f} A of the afterglow; {100 * frac:.0f} per cent of the sample weaker "
            f"({len(s)} trials)")
    (OUT / "xshooter_absorption.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
