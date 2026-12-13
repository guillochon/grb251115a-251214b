"""Download the public VLT data of GRB 251214B that analysis/vlt_images.py and the VLT figure use.

All files come from the ESO Science Archive without a login (the proprietary periods have
ended): the raw frames from https://dataportal.eso.org/dataPortal/file/<dp_id> and the
pipeline-reduced spectrum (phase 3, ADP) from the same URL. The frames were found with the
ESO TAP service (https://archive.eso.org/tap_obs, tables dbo.raw and ivoa.ObsCore, programme
IDs 114.27PZ.015 and 114.27PZ.016); `--list` repeats those queries.

  X-shooter acquisition camera, 2025 Dec 15 (114.27PZ.015), 3 x 20 s in z'
      -> data/raw/eso-xshooter-acq-114.27PZ.015/
  FORS2 I_BESS images through no mask, 2026 Apr 23 (114.27PZ.016), 2 x 60 s, CHIP1
  (the detector that holds the target), and the reduced 1D spectrum of slit 1 on the
  galaxy (2,760 s with grism 300I and filter OG590)
      -> data/raw/eso-fors2-114.27PZ.016/
  Gaia stars within 10 arcmin (G < 21), for registering the frames
      -> data/raw/gaia-vlt-field/gaia.csv  (DR4 if the ESA archive serves it, else DR3)

The X-shooter spectrum of 2025 Dec 15 (ADP.2026-01-19T10:49:15.*) is already in
data/raw/eso-xshooter-114.27PZ.015/ (analysis/xshooter_absorption.py).

    uv run python analysis/fetch_vlt.py           # download what is missing
    uv run python analysis/fetch_vlt.py --list    # print the archive listing

ESO serves raw frames Unix-compressed (.Z); they are decompressed with `gzip -dc`.
"""

from __future__ import annotations

import subprocess
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
XSH_DIR = ROOT / "data/raw/eso-xshooter-acq-114.27PZ.015"
FORS_DIR = ROOT / "data/raw/eso-fors2-114.27PZ.016"
GAIA_DIR = ROOT / "data/raw/gaia-vlt-field"

RA, DEC = 330.21053, -9.16290  # UVOT afterglow of GRB 251214B (GCN 43105)

XSH_ZPRIME = ["XSHOO.2025-12-15T00:48:45.900", "XSHOO.2025-12-15T00:49:25.760", "XSHOO.2025-12-15T00:50:01.550"]
FORS2_I = ["FORS2.2026-04-23T08:37:56.039", "FORS2.2026-04-23T08:40:10.234"]  # CHIP1 (CCID20-14-5-3)
FORS2_SPEC = "ADP.2026-05-06T09:59:03.073"  # GRB251214B_U1_1, 300I+OG590, 2,760 s

PORTAL = "https://dataportal.eso.org/dataPortal/file/"
TAP = "https://archive.eso.org/tap_obs/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def tap(url: str, query: str) -> str:
    q = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query})
    with urllib.request.urlopen(f"{url}?{q}", timeout=180) as r:
        return r.read().decode()


def listing() -> None:
    print(tap(TAP, "SELECT dp_id, dp_cat, dp_type, dp_tech, exposure, filter_path, det_chip1id, release_date "
                   "FROM dbo.raw WHERE prog_id IN ('114.27PZ.015', '114.27PZ.016') AND object LIKE '%251214B%' "
                   "AND dp_tech LIKE 'IMAGE%' ORDER BY date_obs"))
    print(tap(TAP, "SELECT dp_id, t_exptime, target_name, obs_title, obs_release_date FROM ivoa.ObsCore "
                   "WHERE proposal_id IN ('114.27PZ.015', '114.27PZ.016') AND target_name LIKE '%251214B%U1_1' "
                   "OR obs_title LIKE 'GRB_251214B%'"))


def get(dp_id: str, out_dir: Path) -> Path:
    out = out_dir / (dp_id.replace(":", "_") + ".fits")
    if out.exists() and out.stat().st_size > 0:
        return out
    out_dir.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(PORTAL + dp_id, timeout=300) as r:
        data = r.read()
    if data[:2] == b"\x1f\x9d":  # Unix compress
        tmp = out.with_suffix(".fits.Z")
        tmp.write_bytes(data)
        with out.open("wb") as fh:
            subprocess.run(["gzip", "-dc", str(tmp)], stdout=fh, check=True)
        tmp.unlink()
    else:
        out.write_bytes(data)
    print(f"  {dp_id} -> {out.relative_to(ROOT).as_posix()} ({out.stat().st_size / 1e6:.1f} MB)")
    return out


def gaia() -> None:
    out = GAIA_DIR / "gaia.csv"
    if out.exists() and out.stat().st_size > 0:
        return
    GAIA_DIR.mkdir(parents=True, exist_ok=True)
    for table in ("gaiadr4.gaia_source", "gaiadr3.gaia_source"):
        q = (f"SELECT source_id, ra, dec, pmra, pmdec, ref_epoch, phot_g_mean_mag FROM {table} "
             f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.1667)) "
             f"AND phot_g_mean_mag < 21")
        try:
            text = tap(GAIA_TAP, q)
        except Exception as exc:  # DR4 may not be served under this name
            print(f"  {table}: {exc}")
            continue
        out.write_text(f"# {table}\n" + text)
        print(f"  {table}: {text.count(chr(10)) - 1} stars -> {out.relative_to(ROOT).as_posix()}")
        return
    raise SystemExit("no Gaia table answered")


def main() -> None:
    if "--list" in sys.argv:
        listing()
        return
    for dp in XSH_ZPRIME:
        get(dp, XSH_DIR)
    for dp in FORS2_I + [FORS2_SPEC]:
        get(dp, FORS_DIR)
    gaia()


if __name__ == "__main__":
    main()
