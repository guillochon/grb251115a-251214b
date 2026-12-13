"""When the field of GRB 251214B can be observed, from the ground and from HST and JWST.

For each night from 2026-12-12 to 2027-12-31 this computes, at Paranal (VLT) and Maunakea
(Keck), the hours that the field spends above airmass 2 while the Sun is below -18 deg, and
the solar elongation of the field at 0h UT. HST in reduced-gyro mode observes at solar elongation above 62.5 deg (HST RGM Primer, June 2024) and
JWST between 85 and 135 deg (JDox, "JWST Field of Regard"). It writes
analysis/output/visibility.csv and prints the windows.

    uv run python analysis/visibility.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False  # the bundled IERS table is enough at this precision

ROOT = Path(__file__).resolve().parents[1]
# UVOT position of the afterglow of GRB 251214B (GCN 43105), as used in the paper
FIELD = SkyCoord(330.21052 * u.deg, -9.16296 * u.deg)
SITES = {
    "Paranal": EarthLocation(lat=-24.6272 * u.deg, lon=-70.4042 * u.deg, height=2635 * u.m),
    "Maunakea": EarthLocation(lat=19.8261 * u.deg, lon=-155.4747 * u.deg, height=4145 * u.m),
}
START, STOP = "2026-12-12", "2027-12-31"
STEP_MIN = 10
MAX_AIRMASS = 2.0  # altitude 30 deg


def dark_hours(site: EarthLocation, day: Time) -> float:
    """Hours of the 24 h from local noon on `day` with the Sun below -18 deg and airmass < 2."""
    noon = day + (12 * u.hour - site.lon.to(u.deg).value / 15 * u.hour)
    t = noon + np.arange(0, 24 * 60, STEP_MIN) * u.min
    frame = AltAz(obstime=t, location=site)
    sun_alt = get_sun(t).transform_to(frame).alt.deg
    alt = FIELD.transform_to(frame).alt.deg
    ok = (sun_alt < -18) & (alt > np.degrees(np.arcsin(1 / MAX_AIRMASS)))
    return ok.sum() * STEP_MIN / 60


def windows(days, flags):
    """Contiguous date ranges where flags is true."""
    out, start, prev = [], None, None
    for d, f in zip(days, flags, strict=True):
        if f and start is None:
            start = d
        if not f and start is not None:
            out.append((start, prev))
            start = None
        prev = d
    if start is not None:
        out.append((start, prev))
    return out


def main() -> None:
    days = Time(START) + np.arange(0, (Time(STOP) - Time(START)).jd + 1, 1) * u.day
    elong = get_sun(days).separation(FIELD).deg  # in GCRS: transforming the Sun to ICRS would move the origin to the barycenter
    rows = []
    for d, e in zip(days, elong, strict=True):
        rows.append({"date": d.iso[:10], "elongation_deg": round(e, 1),
                     **{f"{k}_hours": dark_hours(s, d) for k, s in SITES.items()}})
    out = ROOT / "analysis" / "output"
    out.mkdir(parents=True, exist_ok=True)
    with (out / "visibility.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    dates = [r["date"] for r in rows]
    for k in SITES:
        for a, b in windows(dates, [r[f"{k}_hours"] >= 1.0 for r in rows]):
            print(f"{k}: at least 1 h dark at airmass < 2 from {a} to {b}")
    for name, lo, hi in [("HST", 62.5, 180), ("JWST", 85, 135)]:
        for a, b in windows(dates, [lo <= r["elongation_deg"] <= hi for r in rows]):
            print(f"{name}: elongation {lo}-{hi} deg from {a} to {b}")
    print(f"elongation on {dates[0]}: {rows[0]['elongation_deg']} deg; "
          f"minimum {min(r['elongation_deg'] for r in rows)} deg")
    print("wrote analysis/output/visibility.csv")


if __name__ == "__main__":
    main()
