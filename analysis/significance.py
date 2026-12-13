"""Recombine the chance-coincidence factors of the finding and its follow-ups.

The finding multiplies five factors that it treats as independent. The follow-ups re-measure
some of the factors and argue that others should be dropped. This script multiplies the
factors for each choice and converts the product to a two-sided Gaussian significance, the
convention that the finding uses. It writes analysis/output/significance.csv and the LaTeX
table paper/tables/significance.tex.

    uv run python analysis/significance.py

Every input value is quoted from a skydex page (copied into analysis/skydex/) and the page is
named next to it. The products are only as good as the assumption of independence, which
Section 5 of the paper discusses.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# ---- inputs, with their sources -------------------------------------------------------------
# finding (grb-251115a-251214b-lensed.md, "Confidence"; results_summary.json)
P_GLOBAL = 0.569          # trials of the blind 18.4-yr search, top-ranked LAT-Swift pair
P_XRT = 2.70e-4           # area of the six GCN 42733 error circles inside the LAT circle
P_WAVE_PARENT = (9 + 1) / (39621 + 1)  # 9 of 39,621 real GBM pairs match (r256, r64, HR)
P_DT = 8.68e-3            # delay of 29.235 d within a 6,723 d catalog
P_UVOT = (23 + 1) / (2000 + 1)  # 23 of 2,000 sky apertures, 1.5 arcsec search radius
# follow-ups
P_UVOT_BLIND = 0.0250     # vlt-uvot-astrometry-sie-audit: unclipped blind sky null
P_WAVE_37K = 9.16e-4      # independent-gbm-37k-null-and-cspec-audit: 33 / 37,128 pairs
P_WAVE_DIMMED = 8.4e-4    # bloom-dimmed-gbm-false-match-rate: criterion 4, active-window, 0.084%
P_WAVE_160 = 0.0062       # spectral-lightcurve-xray-audit: rank bound from 0 of 160 bursts
P_XRT_MATHUR = 4.5e-4     # spectral-lightcurve-xray-audit: chance probability of Source 4


def sigma(p: float) -> float:
    """Two-sided Gaussian significance of a p-value, by bisection on erfc."""
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / math.sqrt(2.0)) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


CASES = [
    # label, factors (name, value), source of the choice
    ("Baseline, five-factor product", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_PARENT), ("delay", P_DT), ("UVOT", P_UVOT)], "finding"),
    ("Baseline, gamma rays and XRT", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_PARENT)], "finding"),
    ("Five-factor, unclipped UVOT null", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_PARENT), ("delay", P_DT), ("UVOT", P_UVOT_BLIND)], "Wolk (astrometry audit)"),
    ("Four-factor, no delay prior", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_PARENT), ("UVOT", P_UVOT)], "Wolk (raw audit); Bloom"),
    ("Gamma rays and XRT, 37,128-pair null", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_37K)], "Wolk (37k audit)"),
    ("Gamma rays and XRT, dimmed-GBM null", [("global", P_GLOBAL), ("XRT", P_XRT), ("wave", P_WAVE_DIMMED)], "Wolk (dimmed controls)"),
    ("Light-curve bound and XRT, no trials", [("XRT", P_XRT_MATHUR), ("wave", P_WAVE_160)], "Mathur (audit)"),
    ("Search trials and XRT only", [("global", P_GLOBAL), ("XRT", P_XRT)], "Mathur (audit)"),
]


def tex_num(p: float) -> str:
    m, e = f"{p:.1e}".split("e")
    return f"${m} \\times 10^{{{int(e)}}}$"


def main() -> None:
    out = ROOT / "analysis" / "output"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, factors, source in CASES:
        p = math.prod(v for _, v in factors)
        rows.append((label, " x ".join(n for n, _ in factors), p, sigma(p), source))
    with (out / "significance.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "factors", "p", "sigma_two_sided", "source"])
        for r in rows:
            w.writerow([r[0], r[1], f"{r[2]:.3e}", f"{r[3]:.2f}", r[4]])
    for r in rows:
        print(f"{r[0]:40s} {r[1]:35s} p = {r[2]:.2e}  {r[3]:.2f} sigma")

    tab = ROOT / "paper" / "tables"
    tab.mkdir(parents=True, exist_ok=True)
    lines = [
        "% Written by analysis/significance.py. Do not edit by hand.",
        "\\begin{tabular}{llcc}",
        "\\toprule",
        "Choice of factors & Factors multiplied & $p$ & Significance ($\\sigma$) \\\\",
        "\\midrule",
    ]
    for label, fac, p, z, _ in rows:
        fac_tex = fac.replace(" x ", ", ")
        lines.append(f"{label} & {fac_tex} & {tex_num(p)} & {z:.1f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    (tab / "significance.tex").write_text("\n".join(lines), encoding="utf-8")
    print("wrote paper/tables/significance.tex")


if __name__ == "__main__":
    main()
