"""Download the images shown in Figure 1 (paper/figures/cutouts.pdf).

    uv run python analysis/fetch_cutout_images.py

Writes to data/raw/cutout-images/ (kept out of git; rerunning fetches only missing files):

  ls_dr10_grz.fits       Legacy Survey DR10 g, r, z cutout, 0.262 arcsec/px, 120 px, centered on
                         the galaxy (legacysurvey.org fits-cutout service).
  sw00021874001uuu_sk.img.gz
                         Swift-UVOT u sky image of tile ObsID 00021874001 (2025 Nov 15, the frame
                         that contains the candidate Image 1 excess), HEASARC public archive.
  sw01423875000uwh_sk.img.gz
                         Swift-UVOT white sky images of ObsID 01423875000 (GRB 251214B, Swift
                         trigger 1423875): the settled frame at +63 s and the frame at +15 min.
  sw01423875001uuu_sk.img.gz, sw01423875002uuu_sk.img.gz
                         Swift-UVOT u sky images of the follow-up ObsIDs 01423875001 and 002.
  ztf_20251213085162_zr_cutout.fits
                         ZTF r-band science image of 2025 Dec 13 (field 391, CCD 10, quadrant 3),
                         a 90 arcsec cutout from the IRSA ZTF image service.

These are the same archive files the composite cutouts of the skydex finding were built from
(analysis/skydex/finding/make_composite_cutouts.py). All services are public; no login.
"""

from __future__ import annotations

import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/raw/cutout-images"

RA, DEC = 330.210672, -9.162801  # galaxy center (LS DR10), the center of Figure 1
HEASARC = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs"
FILES = {
    "ls_dr10_grz.fits": (
        f"https://www.legacysurvey.org/viewer/fits-cutout?ra={RA}&dec={DEC}"
        "&layer=ls-dr10&pixscale=0.262&size=120&bands=grz"
    ),
    "sw00021874001uuu_sk.img.gz": f"{HEASARC}/2025_11/00021874001/uvot/image/sw00021874001uuu_sk.img.gz",
    "sw01423875000uwh_sk.img.gz": f"{HEASARC}/2025_12/01423875000/uvot/image/sw01423875000uwh_sk.img.gz",
    "sw01423875001uuu_sk.img.gz": f"{HEASARC}/2025_12/01423875001/uvot/image/sw01423875001uuu_sk.img.gz",
    "sw01423875002uuu_sk.img.gz": f"{HEASARC}/2025_12/01423875002/uvot/image/sw01423875002uuu_sk.img.gz",
    "ztf_20251213085162_zr_cutout.fits": (
        "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2025/1213/085162/"
        f"ztf_20251213085162_000391_zr_c10_o_q3_sciimg.fits?center={RA},{DEC}&size=90arcsec&gzip=false"
    ),
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, url in FILES.items():
        path = OUT / name
        if path.exists() and path.stat().st_size > 0:
            print(f"have {path.relative_to(ROOT).as_posix()}")
            continue
        print(f"fetch {url}")
        req = urllib.request.Request(url, headers={"User-Agent": "python-urllib (paper figure fetch)"})
        with urllib.request.urlopen(req, timeout=300) as resp:
            data = resp.read()
        path.write_bytes(data)
        print(f"  wrote {path.relative_to(ROOT).as_posix()} ({len(data) / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
