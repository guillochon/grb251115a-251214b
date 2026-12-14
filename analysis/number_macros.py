"""Number macros for the manuscript. Writes paper/numbers.tex.

Every statistical number that the text quotes from an analysis script enters paper/main.tex
through a macro defined here, so the text cannot drift from the analysis. Each macro is one
finding: a selection from a CSV in analysis/output/, a constant of analysis/significance.py, or a
value quoted from a page under analysis/skydex/. The comment after each definition in
paper/numbers.tex names that source.

    uv run python analysis/number_macros.py           # rewrite paper/numbers.tex
    python3 analysis/number_macros.py --check         # fail if it is stale, a macro is unused, or the
                                                # abstract disagrees (util/check.py runs this)

The macros are math-safe (\\ensuremath), so both `\\sigGamma$\\sigma$` and `$\\sigGamma\\sigma$`
work. The abstract may not use macros (.cursor/rules/abstract.mdc); it repeats the values of the
macros listed in ABSTRACT as plain TeX, and --check compares them.

Standard library only: CI runs the check without numpy.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

import significance as S

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/output"
TEX = ROOT / "paper/numbers.tex"
MAIN = ROOT / "paper/main.tex"
DASH = "\\text{--}"

# Macros whose values the abstract must repeat as plain TeX.
ABSTRACT = ["ctGridRate", "sigHeld", "sigJoint", "latOffset"]

# Values quoted from follow-up analyses, not recomputed here: (value, source).
QUOTED = {
    "sigFisher": ("2.7" + DASH + "4.1", "analysis/skydex/followups/spectral-lightcurve-xray-audit.md, Revisions: "
                                        "Fisher's method without the delay factor"),
    "sigFisherDelay": ("4.6", "analysis/skydex/followups/spectral-lightcurve-xray-audit.md, Revisions: "
                              "Fisher's method with the delay factor"),
    "sigAdjusted": ("3.5" + DASH + "4.5", "analysis/skydex/followups/raw-heasarc-eso-audit.md: non-uniform XRT "
                                          "tiling and no delay prior"),
}


# ---- formatting ------------------------------------------------------------------------------
def integer(n: float) -> str:
    return f"{int(n):,}".replace(",", "{,}")


def rng(lo: float, hi: float, fmt: str = ".1f") -> str:
    a, b = format(lo, fmt), format(hi, fmt)
    return a if a == b else a + DASH + b


def general(x: float, digits: int = 2) -> str:
    """Up to `digits` significant figures, never in exponent form: 51.6 -> 52, 0.159 -> 0.16."""
    return str(int(round(x))) if abs(x) >= 10 ** (digits - 1) else format(x, f".{digits}g")


def sci(x: float, digits: int = 1) -> str:
    m, e = f"{x:.{digits}e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


def sci_rng(lo: float, hi: float, digits: int = 1) -> str:
    """Both ends on the exponent of the larger: 9.9e-5 to 1.3e-4 -> (1.0--1.3) x 10^-4."""
    mh, eh = f"{hi:.{digits}e}".split("e")
    ml = format(lo / 10 ** int(eh), f".{digits}f")
    return f"({ml}{DASH}{mh}) \\times 10^{{{int(eh)}}}"


def percent(rate: float) -> str:
    return format(100 * rate, ".3f")


# ---- inputs ----------------------------------------------------------------------------------
def rows(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def pick(table, **where) -> list[dict[str, str]]:
    """Rows whose columns start with (population, gbm_systematic) or end with (rate) the given text."""
    out = table
    for key, text in where.items():
        test = str.endswith if key == "rate" else str.startswith
        out = [r for r in out if test(r[key], text)]
    if not out:
        raise SystemExit(f"no rows match {where}")
    return out


def span(table, column: str) -> tuple[float, float]:
    values = [float(r[column]) for r in table]
    return min(values), max(values)


def replay_numbers():
    """Reconstructed light curves, waveform trials, catalog bounds and XRT fits."""
    quick = json.loads((OUT / "gbm_quicklook.json").read_text())
    curve = quick["finding"]
    source = "analysis/output/gbm_quicklook.json, 256 ms displayed bins"
    yield "figBins", str(curve["bins"]), source
    yield "figOffset", str(curve["offset_ms"]), source
    yield "figPrimary", format(curve["plotted_gbm_bat_r"], ".3f"), source
    yield "figIndependent", format(quick["mathur"]["plotted_gbm_bat_r"], ".3f"), source
    rates = rows("ctime/rates.csv")
    fixed = [r for r in rates if r["cut"] == "fixed" and r["population"] == "all"]
    source = "analysis/output/ctime/rates.csv, both roles, ten seeds"
    yield "rateReplay", rng(*(100*x for x in span(fixed, "rate")), ".3f"), source
    yield "bootReplay", rng(100*min(float(r["low"]) for r in fixed),
                            100*max(float(r["high"]) for r in fixed), ".3f"), source
    for key, column in [("ctControls", "n"), ("ctDraws", "draws")]:
        yield key, integer(float(fixed[0][column])), source
    yield "ctPairs", integer(int(fixed[0]["n"])*(int(fixed[0]["n"])-1)//2), source
    yield "ctMatches", " and ".join(r["hits"] for r in fixed).replace(" and ", r"\text{ and }"), source
    yield "ctGridRate", percent(float(next(r["rate"] for r in rates if r["cut"] == "grid"
                                         and r["mode"] == "trigger" and r["population"] == "all"))), source
    grid = next(r for r in rates if r["cut"] == "grid" and r["mode"] == "trigger" and r["population"] == "all")
    yield "ctGridBoot", rng(100*float(grid["low"]), 100*float(grid["high"]), ".3f"), source + ", grid, 95% bootstrap"
    inj = json.loads((OUT/"ctime/injections.json").read_text())
    yield "ctEfficiency", rng(*sorted(100*r["successes"][0]/r["trials"] for r in inj.values()), ".1f"), (
        "analysis/output/ctime/injections.json, fixed-cut diagonal")
    ranks = rows("ctime/rank_checks.csv")
    for key, variant in [("sigHeld", "original"), ("sigPool", "pool high r")]:
        subset = [r for r in ranks if r["variant"] == variant]
        yield key, rng(*span(subset, "iso_z")), "analysis/output/ctime/rank_checks.csv, iso_z, " + variant
    catalog = rows("ctime/catalog_bounds.csv")
    for key, cut in [("sigJoint", "grid"), ("sigCorr", "grid r only")]:
        row = next(r for r in catalog if r["sky"] == "isotropic" and r["cut"] == cut)
        yield key, format(float(row["sigma_min"]), ".1f"), "analysis/output/ctime/catalog_bounds.csv, " + cut
    row = next(r for r in catalog if r["sky"] == "isotropic" and r["cut"] == "grid")
    yield "sigJointBoot", rng(float(row["sigma_boot_low"]), float(row["sigma_boot_high"]), ".1f"), (
        "analysis/output/ctime/catalog_bounds.csv, grid, bootstrap endpoints")
    geo = json.loads((OUT/"xrt_geometry.json").read_text())
    yield "latOffset", format(geo["LAT"]["offset_arcsec"]/60, ".1f"), "analysis/output/xrt_geometry.json, LAT offset (arcmin)"
    source = "analysis/skydex/followups/gbm-delay-recovery.md, Measuring the offset"
    first, second = 670, 689  # Magnitudes of the two negative shifts in ms.
    yield "pulseOne", str(first), source
    yield "pulseTwo", str(second), source
    yield "pulseDifference", str(second-first), source
    for key, value in [("xrtDisk", geo["LAT"]["LAT90"]), ("xrtCentral", geo["LAT"]["central"]),
                       ("xrtMap", geo["quarter_pixel"]["tile"]["count_fraction"])]:
        yield key, sci(value), "analysis/output/xrt_geometry.json, " + key
    xrt = json.loads((OUT/"xrt_joint.json").read_text())
    for key, model in [("xrtLens", "lens"), ("xrtBare", "lens_no_constant"), ("xrtSteady", "persistent_only_in_november")]:
        yield key, format(xrt[model]["p"], ".2g"), "analysis/output/xrt_joint.json, " + model


def build() -> list[tuple[str, str, str]]:
    """(macro name, TeX value, source) for every number."""
    out: list[tuple[str, str, str]] = []

    def add(name: str, value: str, source: str) -> None:
        out.append((name, value, source))

    # Illustrative SIS distance at one arcsecond. The ratio is the face-on NaI fit.
    report = (OUT / "verify_lensing_stats.txt").read_text()
    delay_match = re.search(r"Exact SSB \(TDB\) delay\s*:\s*([\d,.]+)", report)
    ratio_match = re.search(r"Magnification mu1/mu2\s*:\s*([\d.]+) \+/- ([\d.]+)", report)
    if not delay_match or not ratio_match:
        raise ValueError("Missing SSB delay or prompt magnification ratio in verify_lensing_stats.txt")
    delay_s = float(delay_match[1].replace(",", ""))
    ratio, ratio_error = map(float, ratio_match.groups())
    arcsec_rad = math.radians(1 / 3600)
    gpc_m = 1e9 * 149_597_870_700 / arcsec_rad
    distance = 2 * 299_792_458 * delay_s / arcsec_rad**2 * (ratio + 1) / (ratio - 1)
    src = "analysis/output/verify_lensing_stats.txt, SSB delay and face-on flux ratio"
    add("sisDistance", f"{distance / gpc_m:.1f}", src + ", SIS distance at 1 arcsec (Gpc)")
    add("sisRatioError", f"{200 * ratio_error / (ratio**2 - 1):.0f}", src + ", fractional error (%)")

    # -- search ranked by delay and position likelihood ratios (historical estimate)
    src = "analysis/output/windowed_delay.csv, long bursts, all lens-delay models: "
    delay = pick(rows("windowed_delay.csv"), population="long")
    all_null = [r for r in delay if not r["rate"].endswith("multi-pulse only")]
    multi = pick(delay, rate="multi-pulse only")
    add("sigGamma", rng(*span(all_null, "sigma")), src + "sigma, trigger- and onset-aligned nulls")
    add("pGamma", sci_rng(*span(all_null, "p")), src + "p, trigger- and onset-aligned nulls")
    add("sigGammaMulti", rng(*span(multi, "sigma")), src + "sigma, multi-pulse null")
    add("pGammaMulti", sci_rng(*span(multi, "p")), src + "p, multi-pulse null")
    add("sigGammaXrt", rng(*span(delay, "sigma_xrt")), src + "sigma_xrt, all three nulls")
    lo, hi = span(delay, "delay_factor")
    add("delayGain", rng(1 / hi, 1 / lo), src + "1 / delay_factor")
    lo, hi = span(delay, "median_delay_d")
    add("delayMedians", rng(lo, hi, ".0f"), src + "median_delay_d")

    # -- flat 1 d - 1 yr window
    src = "analysis/output/windowed_trials.csv, long bursts, 3.7 deg GBM systematic: "
    flat = pick(rows("windowed_trials.csv"), gbm_systematic="nominal", population="long")
    trig, onset, mult = (pick(flat, rate=x)[0] for x in ("trigger-aligned", "onset-aligned", "multi-pulse only"))
    add("nLongBursts", integer(float(trig["n_bursts"])), src + "n_bursts")
    add("nOverlapPairs", integer(float(trig["n_overlap"])), src + "n_overlap")
    add("lamOverlap", general(float(trig["lambda_overlap"])) + DASH + general(float(onset["lambda_overlap"])),
        src + "lambda_overlap, trigger- and onset-aligned nulls")
    add("lamOverlapMulti", general(float(mult["lambda_overlap"])), src + "lambda_overlap, multi-pulse null")
    add("nPrecisePairs", integer(float(trig["n_tight_window"])), src + "n_tight_window")
    add("nPreciseChance", general(float(trig["e_tight"])), src + "e_tight")
    add("sumRadii", format(float(trig["r_obs_deg"]), ".2f"), src + "r_obs_deg")
    add("pFlat", sci_rng(float(trig["p_tight"]), float(onset["p_tight"])), src + "p_tight, trigger- and onset-aligned")
    add("sigFlat", rng(float(onset["sigma_tight"]), float(trig["sigma_tight"])),
        src + "sigma_tight, trigger- and onset-aligned")
    add("pFlatMulti", sci(float(mult["p_tight"])), src + "p_tight, multi-pulse null")
    add("sigFlatMulti", rng(float(mult["sigma_tight"]), float(mult["sigma_tight"])), src + "sigma_tight, multi-pulse")
    add("sigFlatXrt", rng(*span(flat, "sigma_tight_xrt")), src + "sigma_tight_xrt, all three nulls")

    # -- light-curve false-match rates per unrelated pair, in per cent
    src = "analysis/output/windowed_trials.csv: rate_per_pair, "
    add("rateTrig", percent(float(trig["rate_per_pair"])), src + "dimmed GBM, trigger-aligned")
    add("rateOnset", percent(float(onset["rate_per_pair"])), src + "dimmed GBM, onset-aligned")
    add("rateMulti", percent(float(mult["rate_per_pair"])), src + "dimmed GBM, multi-pulse only")

    # -- factor products of the finding and its follow-ups
    src = "analysis/significance.py: "
    add("pGlobal", general(S.P_GLOBAL), src + "P_GLOBAL")
    # -- reproduction of the original sky-only ranking (analysis/original_sky_selection.py)
    src = "analysis/output/original_sky_selection_top15.csv, Masked_ExactSwiftLAT_ArcminErr: "
    top = rows("original_sky_selection_top15.csv")
    add("logBTop", f"{float(top[0]['logB']):.2f}", src + "logB of rank 1")
    add("logBSecond", f"{float(top[1]['logB']):.2f}", src + "logB of rank 2")
    sky = pick(rows("original_sky_selection_summary.csv"), label="Masked_ExactSwiftLAT_ArcminErr")[0]
    add("pSkyReplay", f"{float(sky['p_max_logB']):.3f}",
        "analysis/output/original_sky_selection_summary.csv, Masked_ExactSwiftLAT_ArcminErr: p_max_logB")
    add("pXrt", sci(S.P_XRT), src + "P_XRT")
    add("pWave", sci(S.P_WAVE_PARENT), src + "P_WAVE_PARENT")
    add("pDelay", sci(S.P_DT), src + "P_DT")
    add("pUvot", general(S.P_UVOT), src + "P_UVOT")
    add("pUvotBlind", general(S.P_UVOT_BLIND), src + "P_UVOT_BLIND")
    src = "analysis/output/significance.csv: "
    cases = {r["case"]: r for r in rows("significance.csv")}

    def case(label: str, column: str = "sigma_two_sided") -> float:
        return float(cases[label][column])

    add("sigFive", rng(case("Baseline, five-factor product"), case("Baseline, five-factor product")),
        src + "Baseline, five-factor product")
    add("pFive", sci(case("Baseline, five-factor product", "p")), src + "Baseline, five-factor product, p")
    add("sigNoDelay", format(case("Four-factor, no delay prior"), ".1f"), src + "Four-factor, no delay prior")
    add("sigBaseXrt", format(case("Baseline, gamma rays and XRT"), ".1f"), src + "Baseline, gamma rays and XRT")
    add("sigNullXrt", rng(case("Gamma rays and XRT, 37,128-pair null"), case("Gamma rays and XRT, dimmed-GBM null")),
        src + "Gamma rays and XRT, 37,128-pair and dimmed-GBM nulls")
    add("sigTrialsXrt", format(case("Search trials and XRT only"), ".1f"), src + "Search trials and XRT only")

    for name, (value, source) in QUOTED.items():
        add(name, value, source + " (quoted, not recomputed)")
    out.extend(replay_numbers())
    return out


def render(entries) -> str:
    lines = [
        "%% Written by analysis/number_macros.py from the files in analysis/. Do not edit by hand:",
        "%% change the analysis, rerun it, then `uv run python analysis/number_macros.py`.",
        "%% One macro per finding; the comment names the file and the selection it comes from.",
        "%% None of these may appear in the title or the abstract (.cursor/rules/abstract.mdc).",
    ]
    for name, value, source in entries:
        lines.append(f"\\newcommand{{\\{name}}}{{\\ensuremath{{{value}}}}} % {source}")
    return "\n".join(lines) + "\n"


def plain(value: str) -> str:
    """A value as it reads once spacing, math shifts and grouping are removed."""
    return re.sub(r"[\s$]", "", value.replace(DASH, "--").replace("{,}", ","))


def check(entries, text: str) -> list[str]:
    problems = []
    if not TEX.exists() or TEX.read_text(encoding="utf-8") != text:
        problems.append("paper/numbers.tex is stale: run `uv run python analysis/number_macros.py`")
    main = MAIN.read_text(encoding="utf-8")
    body = main.split("\\end{abstract}", 1)[-1]
    for name, _, _ in entries:
        if not re.search(rf"\\{name}(?![A-Za-z])", body):
            problems.append(f"\\{name} is defined but never used in paper/main.tex")
    match = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", main, re.S)
    abstract = plain(match.group(1).replace("{,}", ",")) if match else ""
    values = {name: value for name, value, _ in entries}
    for name in ABSTRACT:
        if plain(values[name]) not in abstract:
            problems.append(f"the abstract does not contain the value of \\{name}: {plain(values[name])}")
    return problems


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="verify instead of writing")
    args = ap.parse_args()
    entries = build()
    text = render(entries)
    if args.check:
        problems = check(entries, text)
        print(f"number macros: {len(entries)}")
        print("\n".join(problems) if problems else "numbers: OK")
        return 1 if problems else 0
    TEX.write_text(text, encoding="utf-8")
    print(f"wrote paper/numbers.tex ({len(entries)} macros)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
