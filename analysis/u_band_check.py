"""Check that the Mephisto u limit and the UVOT u excess are compared like with like (Section 4.1).

The Mephisto u limit on GRB 251214B (GCN 43134; u > 22.68 AB, 3 sigma, 2 x 300 s from
11:49:07 UT) caps a smoothly fading lensed Image 1 at the epoch of the November UVOT u excess
(u_AB = 21.66 +/- 0.27 at T0 + 10.05 hr). This script quantifies the four ways the comparison
could fail to be like with like:

1. Bandpass: Mephisto u is a flat 320-365 nm band (Yang et al. 2024, research/yang2024/ms.tex);
   the Swift UVOT u transmission comes from the SVO Filter Profile Service (Swift/UVOT.U).
   Both magnitudes are AB. For f_nu ~ nu^-beta the AB magnitudes differ by the printed amount.
2. Decay: the u-band decay index of GRB 251214B itself, from the UVOT u point of GCN 43105
   (17.76 UVOT mag, AB - Vega = +1.02, at 277-527 s) to the Mephisto u limit.
3. Cap: 2.64 x the limit, faded with the shallowest decay index of the paper (0.85) to 10.05 hr.
4. Dust: the prompt flux ratio is free of dust, but observed u samples about 2000 A in the rest
   frame of a lens at z = 0.70. The script prints the extra extinction toward Image 2 that
   would remove the tension, in u and as A_V for Milky Way (G23, R_V = 3.1) and SMC bar (G03)
   curves from the dust_extinction package.

    uv run --with dust_extinction python analysis/u_band_check.py

Writes analysis/output/u_band_check.txt. Downloads the UVOT u curve from SVO on each run.
"""

from __future__ import annotations

import io
import math
import urllib.request
from pathlib import Path

import astropy.units as u
import numpy as np
from dust_extinction.averages import G03_SMCBar
from dust_extinction.parameter_averages import G23

ROOT = Path(__file__).resolve().parents[1]
SVO = "https://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=Swift/UVOT.U"
MU = 2.64
Z_LENS = 0.70
ALPHA_MIN = 0.85
MEPH_U = (22.68, 10310.0)  # AB 3 sigma limit, mid-time in s after the BAT trigger (GCN 43134)
UVOT_U = (17.76 + 1.02, 402.0)  # GCN 43105, converted to AB
EXCESS = (21.66, 0.27, 10.05 * 3600)  # November UVOT u excess, AB


def ujy(m: float) -> float:
    return 10 ** ((23.9 - m) / 2.5)


def ab(w, t, beta):
    nu = 2.998e18 / w
    return -2.5 * np.log10(np.trapezoid(nu ** -beta * t / w, w) / np.trapezoid(t / w, w))


def pivot(w, t):
    return math.sqrt(np.trapezoid(t * w, w) / np.trapezoid(t / w, w))


def main() -> None:
    req = urllib.request.Request(SVO, headers={"User-Agent": "paper-analysis/1.0"})
    wu, tu = np.loadtxt(io.StringIO(urllib.request.urlopen(req).read().decode()), unpack=True)
    wm = np.linspace(3200.0, 3650.0, 451)
    tm = np.ones_like(wm)
    out = [f"pivot wavelength: UVOT u {pivot(wu, tu):.0f} A, Mephisto u {pivot(wm, tm):.0f} A"]
    for beta in (0.5, 1.0, 1.5, 2.0):
        out.append(f"  beta = {beta}: m(UVOT u) - m(Mephisto u) = {ab(wu, tu, beta) - ab(wm, tm, beta):+.3f} mag")
    f_uvot, f_meph = ujy(UVOT_U[0]), ujy(MEPH_U[0])
    alpha_u = math.log(f_uvot / f_meph) / math.log(MEPH_U[1] / UVOT_U[1])
    out.append(f"GRB 251214B u-band decay index from {UVOT_U[1]:.0f} s to {MEPH_U[1]:.0f} s: > {alpha_u:.2f}")
    cap = MU * f_meph * (EXCESS[2] / MEPH_U[1]) ** -ALPHA_MIN
    f_exc = ujy(EXCESS[0])
    lo = f_exc - ujy(EXCESS[0] + EXCESS[1])
    out.append(f"cap on Image 1 at 10.05 hr: {cap:.2f} uJy; excess {f_exc:.2f} uJy (-{lo:.2f}); "
               f"difference {(f_exc - cap) / lo:.1f} sigma")
    need = 2.5 * math.log10(f_exc / cap)
    out.append(f"extra u-band extinction toward Image 2 that removes the tension: {need:.2f} mag")
    rest = pivot(wm, tm) / (1 + Z_LENS)
    for name, model in (("Milky Way G23 R_V=3.1", G23(Rv=3.1)), ("SMC bar G03", G03_SMCBar())):
        ratio = float(model(np.array([rest]) * u.AA)[0])
        out.append(f"  {name}: A({rest:.0f} A rest)/A_V = {ratio:.2f}, so Delta A_V = {need / ratio:.2f} mag")
    text = "\n".join(out)
    print(text)
    (ROOT / "analysis/output/u_band_check.txt").write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
