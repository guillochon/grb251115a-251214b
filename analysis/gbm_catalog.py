"""Fermi-GBM burst catalog entries for GRB 251115A and GRB 251214B (Table 1).

Queries the HEASARC fermigbrst table over TAP for the two triggers and writes the catalog
duration, fluence, 1.024 s peak flux and best-fit fluence spectrum to
analysis/output/gbm_catalog.csv. The catalog values use the standard GBM intervals and
energy ranges for both bursts: T90 in 50-300 keV, fluence and peak flux in 10-1000 keV.

    uv run python analysis/gbm_catalog.py
"""

from __future__ import annotations

import csv
import io
import urllib.parse
import urllib.request
from pathlib import Path

from astropy.io.votable import parse_single_table

ROOT = Path(__file__).resolve().parents[1]
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
# Trigger times (MJD) of GCN 42692 and GCN 43088, matched to within 1 minute.
TRIGGER_MJD = (60994.13892, 61023.37660)
COLUMNS = ["trigger_name", "name", "trigger_time", "t90", "t90_error", "t90_start",
           "fluence", "fluence_error", "flux_1024", "flux_1024_error",
           "flnc_best_fitting_model", "flnc_band_epeak", "flnc_band_epeak_pos_err",
           "flnc_band_epeak_neg_err", "flnc_comp_epeak", "flnc_comp_epeak_pos_err",
           "flnc_comp_epeak_neg_err"]


def main() -> None:
    where = " or ".join(f"(trigger_time > {t - 7e-4:.5f} and trigger_time < {t + 7e-4:.5f})"
                        for t in TRIGGER_MJD)
    query = f"SELECT {', '.join(COLUMNS)} FROM fermigbrst WHERE {where}"
    params = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": query})
    req = urllib.request.Request(f"{TAP}?{params}", headers={"User-Agent": "paper-analysis/1.0"})
    table = parse_single_table(io.BytesIO(urllib.request.urlopen(req, timeout=120).read())).to_table()
    rows = [{c: row[c] for c in table.colnames} for row in table]
    out = ROOT / "analysis" / "output" / "gbm_catalog.csv"
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys() if rows else COLUMNS)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)
    print(f"wrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
