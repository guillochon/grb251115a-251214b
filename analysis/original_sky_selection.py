"""Original sky-only GRB pair selection and mask-preserving RA-scramble null.

Reproduces the blind sky-coincidence ranking that selected GRB 251115A and
GRB 251214B at Rank 1 from the HEASARC Fermi-GBM trigger table (fermigtrig),
with zero light-curve, duration (T90), fluence, hardness, or short-delay terms
entering the ranking statistic.

Usage:
    uv run python analysis/original_sky_selection.py

Inputs:
    data/original_sky_selection_input.csv
        Public HEASARC Fermi-GBM trigger rows (GRB, UNCERT, TRANSNT) with the
        exact columns consumed by the sky filter (coordinates, localization
        error, MJD, trigger type, localization source, spacecraft geo lat/lon,
        Sun separation, Galactic latitude, and angular separation from the 40
        known Galactic SGR/XRB positions listed in KNOWN_GAL).

Outputs:
    analysis/output/original_sky_selection_summary.csv
        Summary of observed vs. 1,000x mask-preserving RA-scrambled null
        statistics for all four sample definitions.
    analysis/output/original_sky_selection_top15.csv
        Top 15 ranked pairs (dt >= 1.0 d) in the primary arcminute-aware sample
        (Masked_ExactSwiftLAT_ArcminErr, N = 3,619).
"""

from __future__ import annotations

import csv
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
INPUT_CSV = REPO_ROOT / "data" / "original_sky_selection_input.csv"
OUTPUT_DIR = REPO_ROOT / "analysis" / "output"

# 40 known Galactic SGR/XRB coordinates (ICRS deg) excluded with a 10 deg cone.
KNOWN_GAL = np.array(
    [
        (293.732, 21.897), (272.164, -20.411), (286.810, 9.322), (237.725, -54.307),
        (75.278, 45.276), (64.641, 57.539), (278.435, -8.519), (274.501, -16.131),
        (275.576, -16.074), (278.718, -8.766), (248.965, -47.589), (162.530, -59.889),
        (280.330, -4.936), (26.593, 61.751), (257.195, -40.152), (81.504, -66.077),
        (281.604, -2.936), (299.590, 35.202), (308.107, 40.958), (306.016, 33.867),
        (84.727, 26.316), (83.633, 22.015), (135.529, -40.555), (186.657, -62.770),
        (195.322, -61.602), (152.442, -58.293), (266.138, -28.741), (288.798, 10.946),
        (40.918, 61.434), (275.091, 7.185), (244.979, -15.640), (255.987, -37.844),
        (170.313, -60.623), (254.458, 35.342), (19.271, -73.443), (257.282, -36.407),
        (207.054, -63.275), (261.930, -16.205), (170.238, -61.917), (277.673, -6.754),
    ],
    dtype=np.float64,
)
_gal_ra = np.radians(KNOWN_GAL[:, 0])
_gal_dec = np.radians(KNOWN_GAL[:, 1])
GAL_VECS = np.column_stack(
    [np.cos(_gal_dec) * np.cos(_gal_ra), np.cos(_gal_dec) * np.sin(_gal_ra), np.sin(_gal_dec)]
)

# Galactic North Pole (ICRS) for |b| >= 10 deg mask checks.
_gnp_ra, _gnp_dec = np.radians(192.85948), np.radians(27.12825)
GNP_VEC = np.array(
    [np.cos(_gnp_dec) * np.cos(_gnp_ra), np.cos(_gnp_dec) * np.sin(_gnp_ra), np.sin(_gnp_dec)],
    dtype=np.float64,
)


def _parse_float(val: str) -> float:
    s = val.strip()
    if not s:
        return float("nan")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def load_catalog(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with path.open(newline="", encoding="utf-8") as fh:
        for rec in csv.DictReader(fh):
            rows.append(
                {
                    "trigger_name": rec["trigger_name"].strip(),
                    "ra": _parse_float(rec["ra"]),
                    "dec": _parse_float(rec["dec"]),
                    "error_radius": _parse_float(rec["error_radius"]),
                    "mjd": _parse_float(rec["mjd"]),
                    "trigger_type": rec["trigger_type"].strip().upper(),
                    "localization_source": rec["localization_source"].strip(),
                    "geo_lat": _parse_float(rec["geo_lat"]),
                    "geo_long": _parse_float(rec["geo_long"]),
                    "sun_sep_deg": _parse_float(rec["sun_sep_deg"]),
                    "gal_src_sep_deg": _parse_float(rec["gal_src_sep_deg"]),
                    "glat": _parse_float(rec["glat"]),
                }
            )
    return rows


def prep_sample(
    rows: list[dict[str, object]],
    allowed_types: set[str],
    exclude_gal_plane: bool = False,
    use_exact_err: bool = False,
) -> dict[str, np.ndarray]:
    """Filter triggers and assign angular localization uncertainties."""
    kept: list[dict[str, object]] = []
    for r in rows:
        ttype = str(r["trigger_type"])
        if ttype not in allowed_types:
            continue
        ra = float(r["ra"])  # type: ignore[arg-type]
        dec = float(r["dec"])  # type: ignore[arg-type]
        err = float(r["error_radius"])  # type: ignore[arg-type]
        if not (np.isfinite(ra) and np.isfinite(dec) and np.isfinite(err)):
            continue
        if abs(ra) < 1e-4 and abs(dec) < 1e-4:
            continue
        if not (0.0 < err <= 20.0):
            continue

        # Remove UNCERT/TRANSNT triggers near the Sun or inside the SAA.
        if ttype in {"UNCERT", "TRANSNT"}:
            geo_long = float(r["geo_long"])  # type: ignore[arg-type]
            geo_lat = float(r["geo_lat"])  # type: ignore[arg-type]
            sun_sep = float(r["sun_sep_deg"])  # type: ignore[arg-type]
            lon360 = np.mod(geo_long if np.isfinite(geo_long) else -999.0, 360.0)
            in_saa = ((lon360 >= 265.0) or (lon360 <= 35.0)) and ((geo_lat if np.isfinite(geo_lat) else 99.0) < 5.0)
            if (sun_sep <= 25.0) or in_saa:
                continue

        gal_sep = float(r["gal_src_sep_deg"])  # type: ignore[arg-type]
        if not (gal_sep > 10.0):
            continue
        glat = float(r["glat"])  # type: ignore[arg-type]
        if exclude_gal_plane and not (abs(glat) >= 10.0):
            continue

        sigma_gbm = float(np.hypot(err, 3.7))
        loc_src = str(r["localization_source"]).upper()
        if use_exact_err and (err < 0.5) and ("GBM" not in loc_src):
            sigma_deg = max(err, 0.05)
        else:
            sigma_deg = sigma_gbm

        rec = dict(r)
        rec["sigma_deg"] = sigma_deg
        rec["excl_deg"] = 10.0
        kept.append(rec)

    kept.sort(key=lambda x: float(x["mjd"]))  # type: ignore[arg-type]
    return {
        "trigger_name": np.array([r["trigger_name"] for r in kept], dtype=object),
        "localization_source": np.array([r["localization_source"] for r in kept], dtype=object),
        "ra": np.array([r["ra"] for r in kept], dtype=np.float64),
        "dec": np.array([r["dec"] for r in kept], dtype=np.float64),
        "error_radius": np.array([r["error_radius"] for r in kept], dtype=np.float64),
        "sigma_deg": np.array([r["sigma_deg"] for r in kept], dtype=np.float64),
        "excl_deg": np.array([r["excl_deg"] for r in kept], dtype=np.float64),
        "mjd": np.array([r["mjd"] for r in kept], dtype=np.float64),
        "glat": np.array([r["glat"] for r in kept], dtype=np.float64),
    }


def sample_masked_ras(
    cosd: np.ndarray,
    sind: np.ndarray,
    excl_cos: np.ndarray,
    exclude_gal_plane: bool,
    rng: np.random.Generator,
    n_mc: int,
) -> np.ndarray:
    """Generate (n_mc, N) scrambled RAs preserving Dec and all sky exclusion masks."""
    n = len(cosd)
    sin10 = np.sin(np.radians(10.0))
    ra_grid = np.linspace(0.0, 2.0 * np.pi, 720, endpoint=False)
    cosr = np.cos(ra_grid)
    sinr = np.sin(ra_grid)
    out = np.empty((n_mc, n), dtype=np.float32)
    for i in range(n):
        vx = cosd[i] * cosr
        vy = cosd[i] * sinr
        vz = np.full(720, sind[i])
        dots = (
            vx[:, None] * GAL_VECS[None, :, 0]
            + vy[:, None] * GAL_VECS[None, :, 1]
            + vz[:, None] * GAL_VECS[None, :, 2]
        )
        ok = np.max(dots, axis=1) < excl_cos[i]
        if exclude_gal_plane:
            sinb = np.abs(vx * GNP_VEC[0] + vy * GNP_VEC[1] + vz * GNP_VEC[2])
            ok &= sinb >= sin10
        valid_ras = ra_grid[ok]
        if len(valid_ras) == 0:
            valid_ras = ra_grid
        idx = rng.integers(0, len(valid_ras), size=n_mc)
        out[:, i] = (valid_ras[idx] + rng.uniform(0.0, 2.0 * np.pi / 720.0, size=n_mc)).astype(np.float32)
    return out


def run_masked_null(
    sample: dict[str, np.ndarray],
    label: str,
    exclude_gal_plane: bool = False,
    min_dt_days: float = 1.0,
    n_mc: int = 1000,
    seed: int = 42,
) -> tuple[dict[str, object], list[dict[str, object]]]:
    """Compute observed sky-pair log(B_ij) ranking and mask-preserving null."""
    t0 = time.time()
    n = len(sample["mjd"])
    ra_rad = np.radians(sample["ra"]).astype(np.float32)
    dec_rad = np.radians(sample["dec"]).astype(np.float32)
    sig_rad = np.radians(sample["sigma_deg"]).astype(np.float32)
    sig_deg = sample["sigma_deg"]
    sig2 = sig_rad * sig_rad
    cosd = np.cos(dec_rad)
    sind = np.sin(dec_rad)
    mjd = sample["mjd"]

    # Pair mask: i < j and |mjd_j - mjd_i| >= min_dt_days (removes same-burst re-triggers).
    dt_mat = np.abs(mjd[:, None] - mjd[None, :])
    triu_dt_mask = np.triu(dt_mat >= min_dt_days, k=1)
    sym_dt_mask = (dt_mat >= min_dt_days) & (~np.eye(n, dtype=bool))

    sp2_mat = sig2[:, None] + sig2[None, :]
    log_pref = np.log(np.float32(2.0) / sp2_mat).astype(np.float32)
    inv_sp2 = (np.float32(1.0) / sp2_mat).astype(np.float32)

    def eval_one(ra_vec: np.ndarray, return_matrix: bool = False) -> tuple[float, int, float, np.ndarray | None]:
        v = np.stack([cosd * np.cos(ra_vec), cosd * np.sin(ra_vec), sind], axis=1).astype(np.float32)
        dot_p = np.clip(v @ v.T, np.float32(-1.0), np.float32(1.0))
        near = dot_p > np.float32(0.9063)  # angular separation < 25 deg

        if return_matrix:
            log_b = log_pref - (np.float32(1.0) - dot_p) * inv_sp2
            log_b_u = np.where(triu_dt_mask & near, log_b, np.float32(-1e9))
            max_lb = float(np.max(log_b_u))
            n_str = int(np.sum(log_b_u > np.float32(4.0)))
            sym_i, sym_j = np.nonzero(sym_dt_mask & near & (log_b > np.float32(1.0)))
            vals_sym = np.exp(np.minimum(log_b[sym_i, sym_j], np.float32(30.0)))
            max_node = float(np.max(np.bincount(sym_i, weights=vals_sym, minlength=n))) if sym_i.size else 0.0
            return max_lb, n_str, max_node, log_b_u

        # Fast sparse evaluation on near pairs only (mathematically identical to dense).
        ui, uj = np.nonzero(triu_dt_mask & near)
        if ui.size:
            lb_u = log_pref[ui, uj] - (np.float32(1.0) - dot_p[ui, uj]) * inv_sp2[ui, uj]
            max_lb = float(np.max(lb_u))
            n_str = int(np.sum(lb_u > np.float32(4.0)))
            keep = lb_u > np.float32(1.0)
            if np.any(keep):
                ki, kj = ui[keep], uj[keep]
                w = np.exp(np.minimum(lb_u[keep], np.float32(30.0)))
                node_sum = np.bincount(ki, weights=w, minlength=n) + np.bincount(kj, weights=w, minlength=n)
                max_node = float(np.max(node_sum))
            else:
                max_node = 0.0
        else:
            max_lb, n_str, max_node = -1e9, 0, 0.0
        return max_lb, n_str, max_node, None

    obs_max_logb, obs_n_strong, obs_max_node, obs_logb_u = eval_one(ra_rad, return_matrix=True)
    assert obs_logb_u is not None

    rng = np.random.default_rng(seed)
    excl_cos = np.cos(np.radians(sample["excl_deg"]))
    ra_seeds = sample_masked_ras(cosd, sind, excl_cos, exclude_gal_plane, rng, n_mc)

    null_max_logb = np.empty(n_mc, dtype=np.float64)
    null_n_strong = np.empty(n_mc, dtype=np.int64)
    null_max_node = np.empty(n_mc, dtype=np.float64)
    for k in range(n_mc):
        mlb, ns, mn, _ = eval_one(ra_seeds[k], return_matrix=False)
        null_max_logb[k] = mlb
        null_n_strong[k] = ns
        null_max_node[k] = mn

    p_max_logb = float((np.sum(null_max_logb >= obs_max_logb) + 1) / (n_mc + 1))
    p_n_strong = float((np.sum(null_n_strong >= obs_n_strong) + 1) / (n_mc + 1))
    p_max_node = float((np.sum(null_max_node >= obs_max_node) + 1) / (n_mc + 1))

    print(f"\n=== {label} (N={n}, dt>={min_dt_days}d, {n_mc}x nulls, {time.time() - t0:.1f}s) ===")
    print(
        f"  Max Pair log(B_ij)   : obs = {obs_max_logb:6.3f} | "
        f"null med = {np.median(null_max_logb):6.3f}, 95% = {np.percentile(null_max_logb, 95):6.3f} | "
        f"p = {p_max_logb:.4f}"
    )
    print(
        f"  N_pairs (logB > 4.0) : obs = {obs_n_strong:6d} | "
        f"null med = {np.median(null_n_strong):6.1f} | p = {p_n_strong:.4f}"
    )
    print(
        f"  Max Node Sum(B_ij)   : obs = {obs_max_node:8.1f} | "
        f"null med = {np.median(null_max_node):8.1f} | p = {p_max_node:.4f}"
    )

    ii, jj = np.where(obs_logb_u > 3.5)
    vals = obs_logb_u[ii, jj]
    order = np.argsort(vals)[::-1][:15]
    vx = cosd * np.cos(ra_rad)
    vy = cosd * np.sin(ra_rad)
    vz = sind
    top_rows: list[dict[str, object]] = []
    for rank, k in enumerate(order, start=1):
        i, j = int(ii[k]), int(jj[k])
        sep = float(np.degrees(np.arccos(np.clip(vx[i] * vx[j] + vy[i] * vy[j] + vz[i] * vz[j], -1.0, 1.0))))
        top_rows.append(
            {
                "rank": rank,
                "trig1": str(sample["trigger_name"][i]),
                "loc1": str(sample["localization_source"][i]),
                "err1_deg": float(sample["error_radius"][i]),
                "sig1_deg": float(sig_deg[i]),
                "trig2": str(sample["trigger_name"][j]),
                "loc2": str(sample["localization_source"][j]),
                "err2_deg": float(sample["error_radius"][j]),
                "sig2_deg": float(sig_deg[j]),
                "sep_deg": sep,
                "dt_days": float(abs(mjd[j] - mjd[i])),
                "logB": float(vals[k]),
                "glat1_deg": float(sample["glat"][i]),
            }
        )

    summary = {
        "label": label,
        "N": n,
        "min_dt_days": min_dt_days,
        "obs_max_logB": obs_max_logb,
        "null_med_logB": float(np.median(null_max_logb)),
        "p_max_logB": p_max_logb,
        "obs_n_strong": obs_n_strong,
        "null_med_n_strong": float(np.median(null_n_strong)),
        "p_n_strong": p_n_strong,
        "obs_max_node": obs_max_node,
        "null_med_node": float(np.median(null_max_node)),
        "p_max_node": p_max_node,
    }
    return summary, top_rows


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = load_catalog(INPUT_CSV)

    s1 = prep_sample(rows, {"GRB"}, exclude_gal_plane=False, use_exact_err=False)
    s2 = prep_sample(rows, {"GRB", "UNCERT", "TRANSNT"}, exclude_gal_plane=False, use_exact_err=False)
    s3 = prep_sample(rows, {"GRB", "UNCERT", "TRANSNT"}, exclude_gal_plane=True, use_exact_err=False)
    s4 = prep_sample(rows, {"GRB", "UNCERT", "TRANSNT"}, exclude_gal_plane=False, use_exact_err=True)

    configs = [
        (s1, "Masked_All_GRBs_GBMfloor", False, 11),
        (s2, "Masked_GRBs_plus_UNCERT_GBMfloor", False, 22),
        (s3, "Masked_HighLat_GRBs_UNCERT", True, 33),
        (s4, "Masked_ExactSwiftLAT_ArcminErr", False, 44),
    ]

    summaries: list[dict[str, object]] = []
    top_exact: list[dict[str, object]] = []
    for sample, label, excl_gp, seed in configs:
        summary, top_rows = run_masked_null(sample, label, exclude_gal_plane=excl_gp, min_dt_days=1.0, n_mc=1000, seed=seed)
        summaries.append(summary)
        if label == "Masked_ExactSwiftLAT_ArcminErr":
            top_exact = top_rows

    summary_path = OUTPUT_DIR / "original_sky_selection_summary.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summaries[0].keys()))
        writer.writeheader()
        writer.writerows(summaries)

    top_path = OUTPUT_DIR / "original_sky_selection_top15.csv"
    with top_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(top_exact[0].keys()))
        writer.writeheader()
        writer.writerows(top_exact)

    print(f"\nWrote {summary_path.relative_to(REPO_ROOT)} and {top_path.relative_to(REPO_ROOT)}")
    print("\nTop 10 pairs in Masked_ExactSwiftLAT_ArcminErr (N=3,619):")
    for r in top_exact[:10]:
        print(
            f"  #{r['rank']:2d}  {r['trig1']} ({r['loc1']}) + {r['trig2']} ({r['loc2']}) | "
            f"sep={r['sep_deg']:.3f} deg | dt={r['dt_days']:7.2f} d | logB={r['logB']:.3f}"
        )


if __name__ == "__main__":
    main()
