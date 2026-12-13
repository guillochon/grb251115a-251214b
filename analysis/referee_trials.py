"""Offline sensitivity checks for the retrospective statistic in windowed_trials.py.

Use catalog trigger times for every pair, including the reference. Condition on
times, radii and instrument membership. Under isotropy, integrate each qualifying
sky cap exactly. Summing their areas gives a mean count without an assumption of
independent pairs. The quoted waveform rates and Poisson conversion are scenarios.
Run with python analysis/referee_trials.py. No downloads or waveform simulation.
"""

import csv
import math

import numpy as np
import windowed_trials as w
from significance import sigma


def area(radius_deg):
    """Fraction of the sphere within a given angular radius."""
    return np.sin(np.radians(np.minimum(radius_deg, 180)) / 2) ** 2


def gaussian_cap(variance, log_density_ratio, v_obs, sep_obs):
    """Integrate the null above the target Gaussian score, angles in degrees.

    The score is proportional to density(dt) * exp(-sep^2 / (2v)) / v.
    v is the sum of the variances per coordinate, in the tangent plane.
    """
    log_gain = log_density_ratio + np.log(v_obs / variance) + sep_obs**2 / (2 * v_obs)
    return area(np.sqrt(2 * variance * np.maximum(log_gain, 0)))


def overlap_cap(prob, log_density_ratio, p_obs):
    """Original inverse-area score with a common clock and inclusive ties."""
    keep = log_density_ratio >= np.log(prob / p_obs) - 1e-12
    return np.where(keep, prob, 0.0)


def summarize(prob, actual, populations, model, score):
    rates = [v for k, v in w.RATES.items() if k.endswith("aligned")]
    for label, mask in populations.items():
        e = float(prob[mask].sum())
        lo, hi = sorted(-math.expm1(-e * rate) for rate in rates)
        yield dict(model=model, score=score, population=label, window_pairs=int(mask.sum()),
                   observed_sky=int(np.count_nonzero(mask & (actual <= prob) & (prob > 0))),
                   expected_sky=e, p_min=lo, p_max=hi, sigma_min=sigma(hi), sigma_max=sigma(lo))


def audit():
    b = w.load_bursts()
    sel = np.flatnonzero(~(b["t90"] <= w.LONG_T90))
    i, j = w.pairs_in_window(b["mjd"][sel])
    i, j = sel[i], sel[j]
    ia, ib = (np.flatnonzero(b["name"] == name).item() for name in w.PAIR)
    ref = np.flatnonzero((i == ia) & (j == ib)).item()
    dt = b["mjd"][j] - b["mjd"][i]
    xyz = w.unit(b["ra"], b["dec"])
    # Chord squared / 4 equals the fractional area of the cap at the measured separation.
    actual = np.sum((xyz[i] - xyz[j]) ** 2, axis=1) / 4
    sep = math.degrees(2 * math.asin(math.sqrt(actual[ref])))
    gbm = b["source"] == "GBM"
    known = np.isfinite(b["t90"])
    duration = (b["t90"] >= 8) & (b["t90"] <= 25)
    both = gbm[i] & gbm[j]
    populations = {"catalog": np.ones(len(i), bool), "known duration": known[i] & known[j],
                   "both GBM": both, "both GBM 8-25 s": both & duration[i] & duration[j]}
    print(f"catalog delay {dt[ref]:.7f} d, separation {sep:.6f} deg, "
          f"{(~known[sel]).sum()} missing durations, {(b['err'][sel] == 0).sum()} zero radii")
    r = w.radius99(b, *w.SYSTEMATICS["nominal (Connaughton+2015, 3.7 deg)"])
    # A zero is a rounded external localization. Preserve it in the overlap
    # benchmark, but test finite replacements for the continuous score.
    p = area(r[i] + r[j])
    variances = {}
    for arcsec in (2, 60):
        radii = np.where(r == 0, arcsec / 3600 * w.K90_TO_99, r)
        variances[f"Gaussian zero={arcsec}as"] = (radii[i]**2 + radii[j]**2) / w.K1_TO_99**2
    union = {}
    for bias in w.BIAS_SLOPES:
        for z in w.Z_SOURCES:
            density, _ = w.delay_density(z, bias)
            model = f"a={bias:g} z={z:g}"
            log_ratio = np.log(density(dt)) - np.log(density(dt[ref]))
            with np.errstate(divide="ignore"):
                caps = {"overlap": overlap_cap(p, log_ratio, p[ref])}
            for name, v in variances.items():
                caps[name] = gaussian_cap(v, log_ratio, v[ref], sep)
            for name, cap in caps.items():
                if name != "overlap" and not math.isclose(cap[ref], actual[ref], rel_tol=1e-10):
                    raise ValueError("Gaussian threshold does not recover the reference separation")
                if name != "overlap":
                    cap[ref] = actual[ref]  # include the equality despite roundoff
                yield from summarize(cap, actual, populations, model, name)
                # Each score selects a concentric cap for each given pair.
                union[name] = np.maximum(union.get(name, 0), cap)
    for name, cap in union.items():
        yield from summarize(cap, actual, populations, "any of nine", name)


def waveform_sensitivity(rows):
    """Keep geometry fixed and change only the reported waveform cuts."""
    e = [r["expected_sky"] for r in rows if r["population"] == "catalog"
         and r["score"] == "overlap" and r["model"] != "any of nine"]
    # Criteria 1-4 of skydex/followups/bloom-dimmed-gbm-false-match-rate.md.
    for name, low, high in [("broadband", 0.0819, 0.0878), ("both deviances", 0.0181, 0.0188),
                            ("broadband + r", 0.00291, 0.00391), ("both + r", 0.00062, 0.00084)]:
        z_min = sigma(-math.expm1(-max(e) * high))
        z_max = sigma(-math.expm1(-min(e) * low))
        print(f"{name}: {z_min:.2f} to {z_max:.2f} (illustrative two-sided equivalents)")


def main():
    rows = list(audit())
    waveform_sensitivity(rows)
    with (w.ROOT / "analysis/output/referee_trials.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in row.items()})
    for r in rows:
        if r["model"] in ("a=1 z=2", "any of nine"):
            print(r)


if __name__ == "__main__":
    main()
