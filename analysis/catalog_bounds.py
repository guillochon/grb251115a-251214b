"""Fixed-threshold maximum over every eligible GBM pair and nine delay models.

A pair shares at most one member with another distinct pair, so its sky event
is pairwise independent of any other sky event conditional on times, errors
and (in the RA experiment) declinations. Assume the waveform vector is
independent of sky draws, with marginal q for each pair. Then intersections
are bounded by q p_i p_j even with arbitrary waveform dependence. Apply the
first two Bonferroni inequalities. These are model bounds, not confidence limits.
"""
import csv
import math

import numpy as np
import windowed_trials as w
from ctime_trials import OUT
from referee_trials import gaussian_cap
from significance import sigma


def longitude_prob(area, d1, d2):
    """Random independent longitude given declinations in degrees."""
    u, v = np.radians(d1), np.radians(d2)
    t = (area - np.sin((u-v)/2)**2) / (np.cos(u)*np.cos(v))
    return (2/np.pi)*np.arcsin(np.sqrt(np.clip(t, 0, 1)))


def bounds(p, q):
    mean = math.fsum(p)
    cross = (mean**2 - float(p @ p))/2
    return q*max(max(p), mean-cross), min(1., q*mean)


def geometry():
    cat = w.load_bursts()
    keep = (cat["source"] == "GBM") & ~(cat["t90"] <= w.LONG_T90)
    b = {k: v[keep] for k, v in cat.items()}
    i, j = w.pairs_in_window(b["mjd"])
    ref = np.flatnonzero((b["name"][i] == w.PAIR[0]) & (b["name"][j] == w.PAIR[1])).item()
    dt = b["mjd"][j] - b["mjd"][i]
    xyz = w.unit(b["ra"], b["dec"])
    sep = np.degrees(2*np.arcsin(np.linalg.norm(xyz[i[ref]]-xyz[j[ref]])/2))
    radii = w.radius99(b, *w.SYSTEMATICS["nominal (Connaughton+2015, 3.7 deg)"])
    radii[radii == 0] = (2/3600)*w.K90_TO_99
    v = (radii[i]**2 + radii[j]**2)/w.K1_TO_99**2
    log_ratio = np.full(len(v), -np.inf)
    for a in w.BIAS_SLOPES:
        for z in w.Z_SOURCES:
            f, _ = w.delay_density(z, a)
            log_ratio = np.maximum(log_ratio, np.log(f(dt))-np.log(f(dt[ref])))
    return v, log_ratio, v[ref], sep, b["dec"][i], b["dec"][j], i, j


def caps():
    v, log_ratio, v_ref, sep, d1, d2, _, _ = geometry()
    union = gaussian_cap(v, log_ratio, v_ref, sep)
    return {"isotropic": union, "fixed declinations": longitude_prob(union, d1, d2)}


def main():
    with (OUT / "rates.csv").open() as f:
        rates = list(csv.DictReader(f))
    rows = []
    for sky, p in caps().items():
        p = p[p > 0]
        for row in rates:
            if row["population"] != "all" or row["cut"] == "historical screen":
                continue
            if row["mode"] != "trigger" and row["cut"] != "fixed":
                continue
            q = float(row["rate"])
            low, high = bounds(p, q)
            rows.append(dict(sky=sky, mode=row["mode"], cut=row["cut"], nonzero=len(p), area_sum=p.sum(),
                             largest_share=p.max()/p.sum(), rate=q, lower=low, upper=high,
                             sigma_min=sigma(high), sigma_max=sigma(low),
                             # Same conversion at the burst-level bootstrap endpoints of the rate.
                             sigma_boot_low=sigma(bounds(p, float(row["high"]))[1]),
                             sigma_boot_high=sigma(bounds(p, float(row["low"]))[1])))
    with (OUT / "catalog_bounds.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
