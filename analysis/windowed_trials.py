"""Chance-pair trials for a lensing search restricted by delay and sky position.

The blind search ranked every pair of 3,619 bursts (Section 3.1); what entered its ranking
statistic is not documented. This script asks a narrower, retrospective question: how many
pairs of long GRBs are separated by 1 d <= dt <= 1 yr and have overlapping 99% localization
regions? In this scenario, the same waveform rate applies to every pair, so the expected
number of unrelated pairs that also pass the light-curve test is

    lambda = N_pairs x (false-match rate per pair)

and the Poisson approximation for at least one such pair is 1 - exp(-lambda).

It also counts the stricter set of pairs localized at least as precisely as GRB 251115A and
GRB 251214B, weighted by each pair's chance of overlapping, which gives this pair credit for
its LAT and Swift positions instead of a pass/fail overlap cut.

    uv run python analysis/windowed_trials.py            # uses the saved catalogs
    uv run python analysis/windowed_trials.py --fetch    # downloads them again from HEASARC

Inputs (data/raw/heasarc-grb-catalogs/, queried from the HEASARC TAP service):
  fermigbrst.xml  Fermi GBM Burst Catalog. Where Swift, the LAT or the IPN gave a better
                  position, the catalog carries it; radii below 1 deg are taken to be such
                  external 90% radii, radii of 1 deg or more to be GBM 1-sigma statistical radii.
  swiftgrbba.xml  Swift GRB table compiled by the Burst Advocates. Adds bursts that GBM did
                  not record, with XRT (90%, arcsec) or BAT (90%, arcmin) radii.

GBM systematics, added in quadrature to the statistical radius before scaling to 99%:
  Connaughton et al. (2015) 3.7 deg core (nominal), Goldstein et al. (2020) 1.8 deg for the
  better half of RoboBA positions (tight), and Hurley et al. (2013) 6 deg with the radius
  tripled, which contains about 98% of IPN positions (loose).

Delay weighting. Instead of a flat 1 d - 1 yr window, the delay can enter the ranking through
its likelihood ratio L(dt) = p_lens(dt) / p_chance(dt). p_chance is flat in dt; p_lens is the delay
distribution of singular-isothermal-sphere galaxy lenses with the early-type velocity-dispersion
function of Choi, Park & Vogeley (2007), lens redshifts weighted by optical depth, and source
positions uniform within the Einstein radius, optionally weighted by (mu_faint)^a so that the fainter
image is detectable (a = 0 no bias; a = 1.5 for Euclidean counts). Pairs are ranked by
S = L(dt) / p_overlap, a delay score times an inverse area, and the expected
number of chance matches is rate x sum(p_overlap) over pairs with S >= S(this pair).

Writes analysis/output/windowed_trials.csv, analysis/output/windowed_delay.csv and
paper/tables/windowed_trials.tex.
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import warnings
from pathlib import Path

import numpy as np
from significance import P_UVOT, P_XRT, sigma

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/heasarc-grb-catalogs"
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
QUERIES = {
    "fermigbrst": "SELECT name, trigger_name, ra, dec, error_radius, trigger_time, t90, fluence, flux_256 FROM fermigbrst",
    "swiftgrbba": ("SELECT name, time, trigger_obs, ra, dec, error_radius, bat_t90, bat_fluence, xrt_ra, xrt_dec, "
                   "xrt_error_radius, uvot_ra, uvot_dec, uvot_error_radius, other_obs FROM swiftgrbba"),
}

CUTOFF_MJD = 61041.0      # 2026-01-01: the catalogs as they stood when the pair was found
WINDOW_D = 365.25         # delay window, MIN_DT_D <= dt <= 1 yr
MIN_DT_D = 1.0            # as in the blind search; shorter gaps are mostly re-triggers of one burst
LONG_T90 = 2.0            # s
EXTERNAL_MAX_DEG = 1.0    # GBM-catalog radii below this are Swift, LAT or IPN positions
K90_TO_99 = math.sqrt(math.log(100) / math.log(10))   # Rayleigh radius ratio r99 / r90
K1_TO_99 = math.sqrt(2 * math.log(100))               # Rayleigh radius ratio r99 / sigma
SYSTEMATICS = {  # name: (systematic deg, multiplier on the combined 1-sigma radius)
    "tight (Goldstein+2020, 1.8 deg)": (1.8, K1_TO_99),
    "nominal (Connaughton+2015, 3.7 deg)": (3.7, K1_TO_99),
    "loose (Hurley+2013, 6 deg, x3)": (6.0, 3.0),
}
PAIR = ("GRB251115139", "GRB251214377")
VDF = (161.0, 2.32, 2.67)           # sigma_* (km/s), alpha, beta: Choi, Park & Vogeley (2007), early types
Z_SOURCES = (1.2, 2.0, 4.0)         # source redshifts spanned by the lens model (Section 4.5)
BIAS_SLOPES = (0.0, 1.0, 1.5)       # integral count slope a for the fainter-image magnification bias

# Quoted scenarios only. The archived target IDs differ from the catalog (research/review1.md).
RATES = {
    "dimmed GBM, trigger-aligned": 6.2e-4,
    "dimmed GBM, onset-aligned": 8.4e-4,
    "dimmed GBM, multi-pulse only": 4.0e-5,
}


def fetch() -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    for name, query in QUERIES.items():
        subprocess.run(["curl", "-sS", "-m", "600", TAP, "--data-urlencode", "REQUEST=doQuery",
                        "--data-urlencode", "LANG=ADQL", "--data-urlencode", "MAXREC=100000",
                        "--data-urlencode", f"QUERY={query}", "-o", str(RAW / f"{name}.xml")], check=True)
        print(f"fetched {name}")


def read(name: str):
    from astropy.io.votable import parse_single_table
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return parse_single_table(RAW / f"{name}.xml").to_table()


def col(t, name) -> np.ndarray:
    c = t[name]
    return np.array(c.filled(np.nan) if hasattr(c, "filled") else c, dtype=float)


def load_bursts() -> dict[str, np.ndarray]:
    """One row per burst: name, MJD, RA, Dec, radius (deg), is_external, T90 (s)."""
    g = read("fermigbrst")
    gb = {
        "name": np.array([str(x) for x in g["name"]]),
        "mjd": col(g, "trigger_time"), "ra": col(g, "ra"), "dec": col(g, "dec"),
        "err": col(g, "error_radius"), "t90": col(g, "t90"),
    }
    gb["external"] = gb["err"] < EXTERNAL_MAX_DEG

    s = read("swiftgrbba")
    has_xrt = ~np.isnan(col(s, "xrt_ra"))
    sw = {
        "name": np.array([str(x) for x in s["name"]]),
        "mjd": col(s, "time"),
        "ra": np.where(has_xrt, col(s, "xrt_ra"), col(s, "ra")),
        "dec": np.where(has_xrt, col(s, "xrt_dec"), col(s, "dec")),
        "err": np.where(has_xrt, col(s, "xrt_error_radius") / 3600.0, col(s, "error_radius") / 60.0),
        "t90": col(s, "bat_t90"),
    }
    sw["err"] = np.where(np.isnan(sw["err"]), 5.0 / 60.0, sw["err"])  # unknown -> 5 arcmin
    sw["external"] = np.ones(len(sw["mjd"]), bool)
    # keep Swift-table bursts that no GBM trigger within 1 d matches in position
    new = np.isfinite(sw["ra"]) & np.isfinite(sw["mjd"])
    r_gbm = radius99(gb, *SYSTEMATICS["nominal (Connaughton+2015, 3.7 deg)"])
    xg, xs = unit(gb["ra"], gb["dec"]), unit(np.nan_to_num(sw["ra"]), np.nan_to_num(sw["dec"]))
    for k in np.flatnonzero(new):
        near = np.flatnonzero(np.abs(gb["mjd"] - sw["mjd"][k]) < MIN_DT_D)
        sep = np.degrees(np.arccos(np.clip(xg[near] @ xs[k], -1, 1)))
        if np.any(sep <= r_gbm[near] + sw["err"][k] * K90_TO_99 + 0.5):
            new[k] = False

    out = {k: np.concatenate([gb[k], sw[k][new]]) for k in gb}
    out["source"] = np.concatenate([np.full(len(gb["mjd"]), "GBM"), np.full(new.sum(), "Swift")])
    keep = (out["mjd"] < CUTOFF_MJD) & np.isfinite(out["ra"]) & np.isfinite(out["err"])
    order = np.argsort(out["mjd"][keep])
    return {k: v[keep][order] for k, v in out.items()}


def radius99(b: dict[str, np.ndarray], sys_deg: float, k: float) -> np.ndarray:
    gbm = np.hypot(b["err"], sys_deg) * k
    return np.where(b["external"], b["err"] * K90_TO_99, gbm)


def unit(ra, dec) -> np.ndarray:
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=1)


def pairs_in_window(mjd: np.ndarray):
    """Index pairs (i, j), i < j, with 0 < t_j - t_i <= WINDOW_D (mjd sorted)."""
    end = np.searchsorted(mjd, mjd + WINDOW_D, side="right")
    n = end - np.arange(len(mjd)) - 1
    i = np.repeat(np.arange(len(mjd)), n)
    j = i + 1 + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
    dt = mjd[j] - mjd[i]
    ok = dt >= MIN_DT_D
    return i[ok], j[ok]


def sis_delays(z_s: float, a: float, n: int = 240) -> tuple[np.ndarray, np.ndarray]:
    """Delays (d) and weights of SIS galaxy lenses for a source at z_s, on a (z_l, sigma, y) grid."""
    import astropy.units as u
    from astropy.cosmology import FlatLambdaCDM
    cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
    c_kms = 299792.458
    zl = np.linspace(0.005, z_s - 0.005, n)
    d_l = cosmo.angular_diameter_distance(zl).to(u.Mpc).value
    d_s = cosmo.angular_diameter_distance(z_s).to(u.Mpc).value
    d_ls = cosmo.angular_diameter_distance(zl, z_s).to(u.Mpc).value
    d_c = cosmo.comoving_distance(zl).to(u.Mpc).value
    s_star, alpha, beta = VDF
    sig = np.linspace(30.0, 500.0, n)
    phi = (sig / s_star) ** alpha * np.exp(-((sig / s_star) ** beta)) / sig
    theta_e = 4 * np.pi * (sig[None, :] / c_kms) ** 2 * (d_ls / d_s)[:, None]           # rad
    tau = phi[None, :] * np.gradient(sig)[None, :] * theta_e**2 * (d_c**2 * np.gradient(d_c))[:, None]
    y = (np.arange(n) + 0.5) / n                                                          # beta / theta_E
    wy = y * (1 / y - 1) ** a                    # uniform in source-plane area x (mu_faint)^a
    mpc_days = u.Mpc.to(u.m) / 299792458.0 / 86400.0
    t_scale = (1 + zl) * d_l * d_s / d_ls * mpc_days                                      # d per rad^2
    dt = t_scale[:, None, None] * 2 * theta_e[:, :, None] ** 2 * y[None, None, :]
    w = tau[:, :, None] * wy[None, None, :]
    return dt.ravel(), (w / w.sum()).ravel()


def delay_density(z_s: float, a: float):
    """p_lens(dt) per day, smoothed on log-spaced bins, as a callable."""
    dt, w = sis_delays(z_s, a)
    edges = np.logspace(-2, 4, 241)
    h, _ = np.histogram(dt, edges, weights=w)
    dens = h / np.diff(edges)
    mid = np.sqrt(edges[1:] * edges[:-1])
    logd = np.log(np.maximum(dens, 1e-300))
    return lambda t: np.exp(np.interp(np.log(t), np.log(mid), logd)), float(np.interp(0.5, np.cumsum(h), mid))


def count_delay_weighted(b, mask, r99, density) -> dict[str, float]:
    """Rank window pairs by S = p_lens(dt) / p_overlap and sum p_overlap over S >= S(this pair)."""
    sel = np.flatnonzero(mask)
    i, j = pairs_in_window(b["mjd"][sel])
    i, j = sel[i], sel[j]
    dt = b["mjd"][j] - b["mjd"][i]
    rsum = np.minimum(r99[i] + r99[j], 180.0)
    p_ov = (1 - np.cos(np.radians(rsum))) / 2
    ia = np.flatnonzero(b["name"] == PAIR[0])[0]
    ib = np.flatnonzero(b["name"] == PAIR[1])[0]
    r_obs = min(float(r99[ia] + r99[ib]), 180.0)
    # Use the same trigger-time clock for the threshold and the trials.
    # The refined SSB lag of this pair is unavailable for the other pairs.
    ref = np.flatnonzero((i == ia) & (j == ib)).item()
    s_obs = density(dt[ref]) / p_ov[ref]
    with np.errstate(divide="ignore"):    # zero-radius pairs rank first and add nothing
        keep = density(dt) / p_ov >= s_obs * (1 - 1e-9)
    flat = rsum <= r_obs + 1e-9
    return {"n_ranked": int(keep.sum()), "e_ranked": float(p_ov[keep].sum()),
            "delay_factor": float(p_ov[keep].sum() / p_ov[flat].sum())}


def count(b, mask, r99) -> dict[str, float]:
    sel = np.flatnonzero(mask)
    i, j = pairs_in_window(b["mjd"][sel])
    i, j = sel[i], sel[j]
    xyz = unit(b["ra"], b["dec"])
    sep = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", xyz[i], xyz[j]), -1, 1)))
    rsum = np.minimum(r99[i] + r99[j], 180.0)
    p_ov = (1 - np.cos(np.radians(rsum))) / 2      # chance two random positions overlap
    ia = np.flatnonzero(b["name"] == PAIR[0])
    ib = np.flatnonzero(b["name"] == PAIR[1])
    r_obs = float(r99[ia[0]] + r99[ib[0]])
    tight = rsum <= r_obs + 1e-9
    return {
        "n_bursts": int(mask.sum()),
        "n_window": int(len(i)),
        "n_overlap": int((sep <= rsum).sum()),
        "e_overlap": float(p_ov.sum()),
        "r_obs_deg": r_obs,
        "n_tight_window": int(tight.sum()),
        "e_tight": float(p_ov[tight].sum()),
        "n_tight_overlap": int((tight & (sep <= rsum)).sum()),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fetch", action="store_true", help="download the catalogs from HEASARC again")
    args = ap.parse_args()
    if args.fetch or not (RAW / "fermigbrst.xml").exists():
        fetch()
    b = load_bursts()
    long_ = ~(b["t90"] <= LONG_T90)          # missing T90 counts as long (more trials)
    like = (b["t90"] >= 6) & (b["t90"] <= 25)  # illustrative duration cut, dimmed controls use 8-25 s
    print(f"{len(b['mjd'])} bursts before 2026-01-01 ({(b['source'] == 'GBM').sum()} GBM, "
          f"{(b['source'] == 'Swift').sum()} Swift-only); {long_.sum()} long; {like.sum()} with 6 <= T90 <= 25 s")

    rows = []
    for sys_name, (sys_deg, k) in SYSTEMATICS.items():
        r99 = radius99(b, sys_deg, k)
        for pop_name, mask in [("long (T90 > 2 s)", long_), ("6 <= T90 <= 25 s", like)]:
            c = count(b, mask, r99)
            for rate_name, rate in RATES.items():
                lam = c["n_overlap"] * rate
                p_g = -math.expm1(-lam)
                lam_t = c["e_tight"] * rate
                p_t = -math.expm1(-lam_t)
                rows.append({
                    "gbm_systematic": sys_name, "population": pop_name, "rate": rate_name,
                    "rate_per_pair": rate, **c,
                    "lambda_overlap": lam, "p_overlap": p_g, "sigma_overlap": sigma(p_g),
                    "lambda_tight": lam_t, "p_tight": p_t, "sigma_tight": sigma(p_t),
                    "sigma_tight_xrt": sigma(p_t * P_XRT), "sigma_tight_xrt_uvot": sigma(p_t * P_XRT * P_UVOT),
                    "sigma_overlap_xrt": sigma(p_g * P_XRT), "sigma_overlap_xrt_uvot": sigma(p_g * P_XRT * P_UVOT),
                })
    out = ROOT / "analysis/output"
    out.mkdir(parents=True, exist_ok=True)
    r99 = radius99(b, *SYSTEMATICS["nominal (Connaughton+2015, 3.7 deg)"])
    drows = []
    for bias in BIAS_SLOPES:
        for z_s in Z_SOURCES:
            density, median = delay_density(z_s, bias)
            for pop_name, mask in [("long (T90 > 2 s)", long_), ("6 <= T90 <= 25 s", like)]:
                c = count_delay_weighted(b, mask, r99, density)
                for rate_name, rate in RATES.items():
                    lam = c["e_ranked"] * rate
                    p = -math.expm1(-lam)
                    drows.append({"bias_slope": bias, "z_source": z_s, "median_delay_d": median,
                                  "population": pop_name, "rate": rate_name, "rate_per_pair": rate,
                                  **c, "lambda": lam, "p": p,
                                  "sigma": sigma(p), "sigma_xrt": sigma(p * P_XRT),
                                  "sigma_xrt_uvot": sigma(p * P_XRT * P_UVOT)})
    with (out / "windowed_delay.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(drows[0]))
        w.writeheader()
        w.writerows({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()} for r in drows)
    for r in drows:
        if r["rate"].endswith("onset-aligned") or r["rate"].endswith("multi-pulse only"):
            print(f"a={r['bias_slope']} z_s={r['z_source']} median={r['median_delay_d']:5.1f} d "
                  f"{r['population']:17s} {r['rate']:30s} N={r['n_ranked']:6d} E={r['e_ranked']:.4f} "
                  f"factor={r['delay_factor']:.3f} {r['sigma']:.2f}s +XRT {r['sigma_xrt']:.2f}s")
    with (out / "windowed_trials.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    for r in rows:
        print(f"{r['gbm_systematic'][:7]:7s} {r['population']:17s} {r['rate']:30s} "
              f"N_win={r['n_window']:7d} N_ov={r['n_overlap']:6d} (E {r['e_overlap']:8.1f}) "
              f"lam={r['lambda_overlap']:7.3f} {r['sigma_overlap']:.2f}s | precise N={r['n_tight_window']:6d} "
              f"E={r['e_tight']:.3f} seen={r['n_tight_overlap']} lam={r['lambda_tight']:.2e} {r['sigma_tight']:.2f}s "
              f"+XRT {r['sigma_tight_xrt']:.2f}s +UVOT {r['sigma_tight_xrt_uvot']:.2f}s")
    print(f"observed sum of 99% radii = {rows[0]['r_obs_deg']:.3f} deg")
    write_table(rows, drows)


def tex_int(n: int) -> str:
    return f"{n:,}".replace(",", "{,}")


def tex_lam(x: float) -> str:
    if x >= 0.1:
        return f"{x:.2g}" if x < 10 else f"{x:.0f}"
    m, e = f"{x:.1e}".split("e")
    return f"${m} \\times 10^{{{int(e)}}}$"


def sig_range(lo: dict, hi: dict, key: str) -> str:
    """Significance range from the least to the most favorable light-curve null."""
    a, b = f"{lo[key]:.1f}", f"{hi[key]:.1f}"
    return a if a == b else f"{a}--{b}"


def write_table(rows, drows=None) -> None:
    """Two blocks: the overlap cut for each GBM systematic, then the precise-localization set."""
    def get(sys_key, pop, rate):
        return next(r for r in rows if r["gbm_systematic"].startswith(sys_key)
                    and r["population"].startswith(pop) and r["rate"].endswith(rate))

    pops = [("long", "Long or unknown"), ("6", "$6 \\le T_{90} \\le 25$~s")]
    lines = [
        "% Written by analysis/windowed_trials.py. Do not edit by hand.",
        "\\begin{tabular}{llrcccc}",
        "\\toprule",
        "GBM systematic & Bursts & $N_{\\rm pair}$ & $\\lambda_{\\rm all}$ & $\\lambda_{\\rm multi}$ "
        "& $\\sigma$ & $\\sigma$ with XRT \\\\",
        "\\midrule",
        "\\multicolumn{7}{l}{\\textit{Overlapping 99\\% localization regions}} \\\\",
    ]
    for sys_key, sys_tex in [("tight", "$1.8^\\circ$"), ("nominal", "$3.7^\\circ$"), ("loose", "$6^\\circ$, $\\times 3$")]:
        for pop, pop_tex in pops:
            a, b, m = (get(sys_key, pop, x) for x in ("trigger-aligned", "onset-aligned", "multi-pulse only"))
            lines.append(f"{sys_tex} & {pop_tex} & {tex_int(a['n_overlap'])} & "
                         f"{tex_lam(a['lambda_overlap'])}--{tex_lam(b['lambda_overlap'])} & {tex_lam(m['lambda_overlap'])} & "
                         f"{sig_range(b, m, 'sigma_overlap')} & {sig_range(b, m, 'sigma_overlap_xrt')} \\\\")
    lines += ["\\midrule",
              f"\\multicolumn{{7}}{{l}}{{\\textit{{Localized at least as precisely as this pair "
              f"(sum of 99\\% radii $\\le {rows[0]['r_obs_deg']:.2f}^\\circ$)}}}} \\\\"]
    for pop, pop_tex in pops:
        a, b, m = (get("nominal", pop, x) for x in ("trigger-aligned", "onset-aligned", "multi-pulse only"))
        lines.append(f"Any & {pop_tex} & {tex_int(a['n_tight_window'])} ({a['e_tight']:.2g}) & "
                     f"{tex_lam(a['lambda_tight'])}--{tex_lam(b['lambda_tight'])} & {tex_lam(m['lambda_tight'])} & "
                     f"{sig_range(b, m, 'sigma_tight')} & {sig_range(b, m, 'sigma_tight_xrt')} \\\\")
    if drows:
        lines += ["\\midrule",
                  "\\multicolumn{7}{l}{\\textit{Ranked by delay density and inverse overlap area "
                  "(SIS galaxy lenses, $z_s = 2$); median lens delay in parentheses}} \\\\"]
        for bias in BIAS_SLOPES:
            for pop, pop_tex in pops:
                a_, b_, m_ = (next(r for r in drows if r["bias_slope"] == bias and r["z_source"] == 2.0
                                   and r["population"].startswith(pop) and r["rate"].endswith(x))
                              for x in ("trigger-aligned", "onset-aligned", "multi-pulse only"))
                lines.append(f"$a = {bias:g}$ ({a_['median_delay_d']:.0f}~d) & {pop_tex} & "
                             f"{tex_int(a_['n_ranked'])} ({a_['e_ranked']:.2g}) & "
                             f"{tex_lam(a_['lambda'])}--{tex_lam(b_['lambda'])} & {tex_lam(m_['lambda'])} & "
                             f"{sig_range(b_, m_, 'sigma')} & {sig_range(b_, m_, 'sigma_xrt')} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    tab = ROOT / "paper/tables"
    tab.mkdir(parents=True, exist_ok=True)
    (tab / "windowed_trials.tex").write_text("\n".join(lines), encoding="utf-8")
    print("wrote paper/tables/windowed_trials.tex")


if __name__ == "__main__":
    main()
