"""Extract the tabulated data that the skydex finding and its follow-ups publish in their front matter.

The skydex pages (copied unchanged into analysis/skydex/) carry their plotted light curves and
null distributions as YAML lists. This script turns them into CSV files in data/, which the
figure scripts read. It changes no value.

    uv run python analysis/extract_skydex.py

Sources (skydex commit ba64512e433d4bdb3d1cf42071cc79d57fd1f963, https://github.com/macrogrants/skydex):
  finding  findings/grb-251115a-251214b-lensed.md                 (C. Buccellato)
  follow-up spectral-lightcurve-xray-audit.md                      (V. Mathur)
  follow-up independent-gbm-37k-null-and-cspec-audit.md            (J. Wolk)
"""

from __future__ import annotations

import csv
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SKY = ROOT / "analysis" / "skydex"
OUT = ROOT / "data"


def front_matter(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def write(name: str, header: list[str], rows: list[list]) -> None:
    OUT.mkdir(exist_ok=True)
    with (OUT / name).open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"wrote data/{name} ({len(rows)} rows)")


def main() -> None:
    # Finding: GBM light curve of GRB 251115A and BAT light curve of GRB 251214B, 256 ms bins,
    # peak-normalized, GRB 251214B shifted by the delay.
    fm = front_matter(SKY / "finding" / "grb-251115a-251214b-lensed.md")
    series = fm["viewer_data"]["plot"]["series"]
    gbm, bat = series[0]["points"], series[1]["points"]
    assert len(gbm) == len(bat)
    rows = []
    for g, b in zip(gbm, bat, strict=True):
        assert abs(g[0] - b[0]) < 1e-9
        rows.append([g[0], g[1], g[2], b[1]])
    write("lc_finding.csv", ["t_s", "gbm_251115a", "gbm_251115a_err", "bat_251214b"], rows)

    # Mathur audit: GBM 8-300 keV (251115A) and BAT 15-350 keV (251214B), own pipeline.
    fm = front_matter(SKY / "followups" / "spectral-lightcurve-xray-audit.md")
    s = fm["plot"]["series"]
    rows = [[a[0], a[1], b[1]] for a, b in zip(s[0]["points"], s[1]["points"], strict=True)]
    write("lc_mathur.csv", ["t_s", "gbm_251115a", "bat_251214b"], rows)

    # Wolk 37k audit: distribution of r_256 of real unrelated bursts against GRB 251115A,
    # and over all real pairs.
    fm = front_matter(SKY / "followups" / "independent-gbm-37k-null-and-cspec-audit.md")
    s = fm["plot"]["series"]
    rows = [[a[0], a[1], b[1]] for a, b in zip(s[0]["points"], s[1]["points"], strict=True)]
    write("null_r256_wolk.csv", ["r256_bin_center", "frac_vs_251115a_273", "frac_all_pairs_37128"], rows)


if __name__ == "__main__":
    main()
