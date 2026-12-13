"""Download ASKAP cutouts of the GRB 251214B position from CASDA. Needs a CASDA (OPAL) login.

CASDA answers catalog queries without a login but serves images only to a logged-in user, so
this script is the one step a person runs by hand. It asks for the CASDA user name and
password at the terminal, does not store them, and writes nothing but the cutouts.

1. Queries the CASDA TAP service for Stokes I restored images (the convolved product) that
   contain the position and start after MJD T_MIN: the VAST, EMU and FLASH epochs around
   GRB 251115A and GRB 251214B.
2. Requests a cutout of radius RADIUS around the position from each and downloads it to
   data/raw/askap-casda/ (kept out of git), skipping files already there.

    uv run --with astroquery python analysis/fetch_askap.py

analysis/askap_radio.py measures the cutouts.
"""

from __future__ import annotations

from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord

RA, DEC = 330.21053, -9.16290  # UVOT afterglow of GRB 251214B (GCN 43105)
T_MIN = 60800.0  # MJD 2025-05-21, about six months before GRB 251115A
RADIUS = 3 * u.arcmin
OUT = Path(__file__).resolve().parents[1] / "data/raw/askap-casda"

QUERY = f"""
SELECT obs_collection, obs_id, obs_publisher_did, access_url, filename, t_min, em_min
FROM ivoa.obscore
WHERE dataproduct_type = 'cube' AND dataproduct_subtype = 'cont.restored.t0'
  AND filename LIKE 'image.i.%restored.conv.fits'
  AND 1 = CONTAINS(POINT('ICRS', {RA}, {DEC}), s_region)
  AND t_min > {T_MIN}
ORDER BY t_min
"""


def main() -> None:
    from astroquery.casda import Casda
    from astroquery.utils.tap.core import TapPlus

    table = TapPlus(url="https://casda.csiro.au/casda_vo_tools/tap").launch_job(QUERY).get_results()
    # One image per observation: drop the high- and low-resolution variants of the same scheduling block.
    keep = [i for i, f in enumerate(table["filename"]) if "highres" not in f and "lowres" not in f]
    table = table[keep]
    print(f"{len(table)} images contain the position after MJD {T_MIN}:")
    for row in table:
        print(f"  {row['obs_collection']:6s} {row['obs_id']:12s} MJD {row['t_min']:.3f}  {row['filename']}")

    OUT.mkdir(parents=True, exist_ok=True)
    # CASDA names a cutout cutout-<job>-imagecube-<n>.fits, with <n> from obs_publisher_did "cube-<n>".
    have = {p.stem.rsplit("-", 1)[-1] for p in OUT.glob("cutout-*-imagecube-*.fits")}
    todo = table[[did.split("-")[-1] not in have for did in table["obs_publisher_did"]]]
    if len(todo) == 0:
        print(f"all cutouts already in {OUT}")
        return

    casda = Casda()
    user = input("CASDA (OPAL) user name: ").strip()
    casda.login(username=user, store_password=False)  # astroquery asks for the password
    centre = SkyCoord(RA, DEC, unit="deg")
    urls = casda.cutout(todo, coordinates=centre, radius=RADIUS)
    files = casda.download_files(urls, savedir=str(OUT))
    print(f"downloaded {len(files)} files to {OUT}")


if __name__ == "__main__":
    main()
