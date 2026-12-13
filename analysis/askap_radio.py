"""ASKAP radio flux density at the position of GRB 251214B, before and after both bursts.

No radio follow-up of either burst was reported in GCN Circulars. ASKAP imaged the field in
its VAST, EMU and FLASH surveys at 0.86-0.94 GHz from 2025 July to 2026 October, including
1.3 d after GRB 251115A and 42 d after GRB 251214B. The synthesized beam (12-25 arcsec) holds
both candidate images and the galaxy, so a radio afterglow of either burst would appear as an
unresolved source at the position.

The script reads the cutouts that analysis/fetch_askap.py downloads from CASDA (needs a login)
into data/raw/askap-casda/ and, for each Stokes I image,
1. takes the surface brightness at the position (bilinear interpolation, Jy/beam), which for an
   unresolved source is its flux density;
2. estimates the local noise as 1.4826 times the median absolute deviation of the pixels between
   RMS_INNER and RMS_OUTER from the position, after clipping pixels above 5 sigma;
3. records the brightest pixel within one beam of the position, to see whether a source sits
   just off it;
4. prints the measurements against time since each burst, and the weighted mean of the
   pre-burst VAST epochs as the baseline.

    uv run python analysis/askap_radio.py
"""

from __future__ import annotations

import csv
import warnings
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/askap-casda"
OUT = ROOT / "analysis/output"

RA, DEC = 330.21053, -9.16290  # UVOT afterglow of GRB 251214B (GCN 43105)
T0_A = Time("2025-11-15T03:20:02.67", scale="utc")  # GRB 251115A, GBM trigger (GCN 42692)
T0_B = Time("2025-12-14T09:02:18.03", scale="utc")  # GRB 251214B, GBM trigger (GCN 43088)
RMS_INNER, RMS_OUTER = 60.0, 170.0  # arcsec, annulus for the noise
SURVEY = {887: "VAST", 943: "EMU", 855: "FLASH"}  # by observing frequency (MHz); the headers name no field


def mad_rms(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    for _ in range(5):
        s = 1.4826 * np.median(np.abs(x - np.median(x)))
        x = x[np.abs(x - np.median(x)) < 5 * s]
    return 1.4826 * float(np.median(np.abs(x - np.median(x))))


def measure(path: Path) -> dict:
    with fits.open(path) as hdul:
        h = hdul[0].header
        img = np.squeeze(hdul[0].data).astype(float)
    w = WCS(h).celestial
    x0, y0 = w.world_to_pixel(SkyCoord(RA, DEC, unit="deg"))
    flux = float(map_coordinates(img, [[y0], [x0]], order=1)[0])
    if not np.isfinite(flux):  # the position is masked in this tile
        return {}
    yy, xx = np.indices(img.shape)
    pix = abs(h["CDELT2"]) * 3600
    r = np.hypot(xx - x0, yy - y0) * pix
    rms = mad_rms(img[(r > RMS_INNER) & (r < RMS_OUTER)])
    bmaj, bmin = h["BMAJ"] * 3600, h["BMIN"] * 3600
    near = r < bmaj
    k = np.nanargmax(np.where(near, img, -np.inf))
    peak, peak_r = float(img.flat[k]), float(r.flat[k])
    t = Time(h["DATE-OBS"], scale="utc")
    return {
        "date": t.iso[:16], "mjd": t.mjd, "survey": SURVEY.get(round(h["CRVAL3"] / 1e6), "?"), "sbid": h.get("SBID", ""),
        "freq_mhz": h["CRVAL3"] / 1e6, "bmaj": bmaj, "bmin": bmin,
        "dt_a_d": (t - T0_A).to_value("day"), "dt_b_d": (t - T0_B).to_value("day"),
        "flux_ujy": 1e6 * flux, "rms_ujy": 1e6 * rms, "snr": flux / rms,
        "peak_ujy": 1e6 * peak, "peak_offset_arcsec": peak_r, "peak_snr": peak / rms,
    }


def main() -> None:
    warnings.simplefilter("ignore")  # FITS header fixes and empty-slice warnings from masked tiles
    measured = [measure(p) for p in sorted(RAW.glob("*.fits"))]
    blank = sum(1 for d in measured if not d)
    rows = sorted((d for d in measured if d), key=lambda d: d["mjd"])
    if not rows:
        raise SystemExit(f"no cutouts in {RAW}; run analysis/fetch_askap.py first")
    lines = [
        f"ASKAP Stokes I at {RA}, {DEC} (GCN 43105), {len(rows)} images ({blank} more masked at the position); flux = surface brightness at the "
        "position (unresolved source), rms = clipped MAD in a "
        f"{RMS_INNER:.0f}-{RMS_OUTER:.0f} arcsec annulus",
        "  date              survey  SBID   freq  beam (arcsec)  t-T0(A) d  t-T0(B) d   flux uJy    rms   S/N"
        "   max within 1 beam (uJy, offset, S/N)",
    ]
    for d in rows:
        lines.append(
            f"  {d['date']}  {d['survey']:6s} {d['sbid']!s:>6s}  {d['freq_mhz']:4.0f}  {d['bmaj']:4.1f} x {d['bmin']:4.1f}"
            f"  {d['dt_a_d']:+9.1f}  {d['dt_b_d']:+9.1f}  {d['flux_ujy']:+8.0f}  {d['rms_ujy']:5.0f}  {d['snr']:+5.1f}"
            f"   {d['peak_ujy']:+6.0f} at {d['peak_offset_arcsec']:4.1f}\"  {d['peak_snr']:+4.1f}"
        )
    pre = [d for d in rows if d["dt_a_d"] < 0]
    if pre:
        wts = np.array([1 / d["rms_ujy"] ** 2 for d in pre])
        mean = float(np.sum(wts * np.array([d["flux_ujy"] for d in pre])) / wts.sum())
        lines.append(f"pre-burst weighted mean: {mean:+.0f} +- {wts.sum() ** -0.5:.0f} uJy ({len(pre)} images)")
    post = [d for d in rows if d["dt_a_d"] > 0]
    lines.append(
        "post-burst: largest S/N at the position "
        f"{max(d['snr'] for d in post):+.1f}; 3 sigma limits {min(3 * d['rms_ujy'] for d in post):.0f}-"
        f"{max(3 * d['rms_ujy'] for d in post):.0f} uJy"
    )
    text = "\n".join(lines)
    print(text)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "askap_radio.txt").write_text(text + "\n", encoding="utf-8")
    with open(OUT / "askap_radio.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)


if __name__ == "__main__":
    main()
