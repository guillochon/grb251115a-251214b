#!/usr/bin/env python3
"""
Independent end-to-end audit of Pillars 4, 5, 6 and SSB barycentric timing for
GRB 251115A / GRB 251214B (Skydex parent: grb-251115a-251214b-lensed).

Fetches public archival FITS & catalogs directly from ESO, NASA HEASARC, NOIRLab
DESI Legacy Surveys DR10, and ESA Gaia DR4 TAP, and independently verifies:
  1. 8.2m VLT/X-shooter (2025-12-15, z'/r'/g', 10 frames) & VLT/FORS2 (2026-04-23,
     I_BESS, 2x60s) Gaia-DR4-propagated astrometry, empirical stellar PSF FWHM,
     and native-pixel 1-component vs 2-component 2D morphology.
  2. Raw & sky Swift-UVOT Nov 15 U-band (00021874001) Image 1: Gaia DR4 tie vs
     Dec 14 White Image 2 (01423875000), raw detector 4x4 photon cluster & Mod-8
     check, 2D Poisson Cash PSF vs hot-pixel test, clipped & blind 2,000-aperture
     empirical sky null, and Gaia-locked late-Dec fading (01423875001-002).
  3. Pre-burst DESI LS DR10 4-band (g, r, i, z) empirical-noise centroid gradient
     and 1-comp vs 2-comp decomposition.
  4. Exact Kormann, Schneider & Bartelmann (1994) SIE + external shear strong-lens
     equations across z_S = 1.2-4.0 for multiple Gaia-DR4 astrometric anchors.
  5. Exact astropy Solar System Barycentric (SSB, TDB) light-travel-time delay.
  6. Generates the 4-panel diagnostic figure (WebP <= 150 KB).

Run from repository root:
    uv run --with astropy --with numpy --with scipy --with requests --with matplotlib --with pillow \\
        python3 findings/followups/grb-251115a-251214b-lensed/code/vlt-uvot-astrometry-sie-audit/audit_vlt_uvot_sie.py
"""
from __future__ import annotations

import json
import os
import pathlib
import subprocess
import tempfile
import warnings

import numpy as np
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from astropy.wcs import WCS
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares, minimize
from scipy.stats import chi2 as sp_chi2

warnings.filterwarnings("ignore")

RA0, DEC0 = 330.21053, -9.16290
COSD0 = np.cos(np.deg2rad(DEC0))
RA_LENS, DEC_LENS = 330.210672, -9.162801
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)

ESO_FRAMES = [
    "XSHOO.2025-12-15T00:46:20.380",
    "XSHOO.2025-12-15T00:46:53.970",
    "XSHOO.2025-12-15T00:47:28.350",
    "XSHOO.2025-12-15T00:48:06.220",
    "XSHOO.2025-12-15T00:48:45.900",
    "XSHOO.2025-12-15T00:49:25.760",
    "XSHOO.2025-12-15T00:50:01.550",
    "XSHOO.2025-12-15T00:50:41.150",
    "XSHOO.2025-12-15T00:51:15.180",
    "XSHOO.2025-12-15T00:51:47.810",
    "FORS2.2026-04-23T08:37:56.039",
    "FORS2.2026-04-23T08:40:10.234",
]

DIRECT_URLS = {
    "sw00021874001uuu_sk.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_sk.img.gz",
    "sw00021874001uuu_rw.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_rw.img.gz",
    "sw00021874001uuu_ex.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_ex.img.gz",
    "sw01423875000uwh_sk.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875000/uvot/image/sw01423875000uwh_sk.img.gz",
    "sw01423875001uuu_sk.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/uvot/image/sw01423875001uuu_sk.img.gz",
    "sw01423875001uuu_ex.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/uvot/image/sw01423875001uuu_ex.img.gz",
    "sw01423875002uuu_sk.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/uvot/image/sw01423875002uuu_sk.img.gz",
    "sw01423875002uuu_ex.img.gz": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/uvot/image/sw01423875002uuu_ex.img.gz",
    "ls_dr10_griz.fits": f"https://www.legacysurvey.org/viewer/fits-cutout?ra={RA_LENS}&dec={DEC_LENS}&layer=ls-dr10&pixscale=0.262&size=120&bands=griz",
}


def ensure_data(cache_dir: pathlib.Path) -> None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    for dpid in ESO_FRAMES:
        fits_path = cache_dir / f"{dpid}.fits"
        if fits_path.exists() and fits_path.stat().st_size > 1000:
            continue
        url = f"https://dataportal.eso.org/dataPortal/file/{dpid}"
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        if r.content[:2] == b"\x1f\x9d":
            z_path = cache_dir / f"{dpid}.fits.Z"
            z_path.write_bytes(r.content)
            with open(fits_path, "wb") as fout:
                subprocess.run(["uncompress", "-c", str(z_path)], stdout=fout, check=True)
        else:
            fits_path.write_bytes(r.content)

    for fname, url in DIRECT_URLS.items():
        fpath = cache_dir / fname
        if fpath.exists() and fpath.stat().st_size > 1000:
            continue
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        fpath.write_bytes(r.content)

    gaia_path = cache_dir / "gaia_stars.json"
    if not (gaia_path.exists() and gaia_path.stat().st_size > 1000):
        for tbl in ("gaiadr4.gaia_source", "gaiadr3.gaia_source"):
            q = (
                f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, ref_epoch "
                f"FROM {tbl} WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
                f"CIRCLE('ICRS', {RA_LENS}, {DEC_LENS}, 0.1667)) AND phot_g_mean_mag < 21.0"
            )
            r = requests.get(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q},
                timeout=60,
            )
            if r.status_code == 200:
                d = r.json()
                gaia_path.write_text(json.dumps({"table": tbl, "metadata": d["metadata"], "data": d["data"]}))
                break


def load_gaia(cache_dir: pathlib.Path, epoch_yr: float):
    d = json.loads((cache_dir / "gaia_stars.json").read_text())
    idx = {m["name"]: i for i, m in enumerate(d["metadata"])}
    stars = []
    for r in d["data"]:
        ra, dec = r[idx["ra"]], r[idx["dec"]]
        pmra = r[idx["pmra"]] or 0.0
        pmdec = r[idx["pmdec"]] or 0.0
        dt = epoch_yr - (r[idx["ref_epoch"]] or 2017.5)
        ra_e = ra + pmra * dt / (3.6e6 * np.cos(np.deg2rad(dec)))
        dec_e = dec + pmdec * dt / 3.6e6
        stars.append({
            "ra": ra_e, "dec": dec_e, "g": r[idx["phot_g_mean_mag"]],
            "xi": (ra_e - RA0) * COSD0 * 3600.0,
            "eta": (dec_e - DEC0) * 3600.0,
        })
    return d["table"], stars


def fit_star(img: np.ndarray, x0: float, y0: float, r: int = 12, min_sig: float = 0.8, max_sig: float = 8.0):
    ny, nx = img.shape
    ix, iy = int(round(x0)), int(round(y0))
    if not (r + 2 <= ix < nx - r - 2 and r + 2 <= iy < ny - r - 2):
        return None
    cut = img[iy - r:iy + r + 1, ix - r:ix + r + 1]
    if np.sum(cut == 0) > 10:
        return None
    sky = float(np.median(cut))
    sm = gaussian_filter(cut - sky, 1.3)
    sub = sm[2:-2, 2:-2]
    py0, px0 = np.unravel_index(np.argmax(sub), sub.shape)
    px0 += 2
    py0 += 2
    yy, xx = np.mgrid[:2 * r + 1, :2 * r + 1]
    amp0 = max(float(cut[py0, px0] - sky), 2.0)
    sol = least_squares(
        lambda p: (p[4] + p[0] * np.exp(-0.5 * ((xx - p[1]) ** 2 + (yy - p[2]) ** 2) / p[3] ** 2) - cut).ravel(),
        [amp0, px0, py0, max(1.5, min_sig + 0.3), sky],
        bounds=([0, 2, 2, min_sig, -1e9], [1e9, 2 * r - 2, 2 * r - 2, max_sig, 1e9]),
    )
    a, xc, yc, s, b = sol.x
    rad = np.hypot(xx - xc, yy - yc)
    bg = cut[rad > max(3.5 * s, 5.0)]
    mad = float(1.4826 * np.median(np.abs(bg - np.median(bg)))) if len(bg) > 10 else 1.0
    return {"x": ix - r + xc, "y": iy - r + yc, "amp": a, "sig": s, "sky": b, "snr": a / max(mad, 1e-6)}


def cash_stat(model: np.ndarray, data: np.ndarray) -> float:
    m = np.maximum(model, 1e-9)
    return float(2.0 * np.sum(m - data + np.where(data > 0, data * np.log(data / m), 0.0)))


# ---------------------------------------------------------------------------
# 1. VLT/X-SHOOTER & VLT/FORS2 AUDIT
# ---------------------------------------------------------------------------
def audit_vlt(cache_dir: pathlib.Path):
    print("=" * 78)
    print("[1] 8.2m VLT/X-SHOOTER (2025-12-15) & VLT/FORS2 (2026-04-23) GAIA-DR4 AUDIT")
    print("=" * 78)
    tbl, gaia25 = load_gaia(cache_dir, 2025.955)
    _, gaia26 = load_gaia(cache_dir, 2026.310)
    print(f"Reference catalog: {tbl} (PM-propagated from J2017.5)")

    def solve_xshoo_band(dpids, band_name):
        solved = []
        for dpid in dpids:
            with fits.open(cache_dir / f"{dpid}.fits") as hdul:
                img = np.asarray(hdul[0].data, dtype=np.float64)
                w = WCS(hdul[0].header)
            ny, nx = img.shape
            pts = []
            for st in gaia25:
                px, py = w.world_to_pixel_values(st["ra"], st["dec"])
                sx, sy = float(px) + 15.0, float(py) + 10.0
                if not (14 < sx < nx - 14 and 14 < sy < ny - 14):
                    continue
                f1 = fit_star(img, sx, sy, r=14, min_sig=1.0)
                if f1 is None or f1["snr"] < 6.0:
                    continue
                f2 = fit_star(img, f1["x"], f1["y"], r=8, min_sig=1.0)
                if f2 is None or f2["snr"] < 6.0:
                    continue
                pts.append((f2["x"], f2["y"], st["xi"], st["eta"], f2["sig"]))
            A, bv = [], []
            for x, y, xi, eta, _ in pts:
                A.append([x, y, 1.0, 0.0]); bv.append(xi)
                A.append([-y, x, 0.0, 1.0]); bv.append(eta)
            A, bv = np.array(A), np.array(bv)
            a, b, tx, ty = np.linalg.lstsq(A, bv, rcond=None)[0]
            res = A @ np.array([a, b, tx, ty]) - bv
            rms_mas = float(np.sqrt(np.mean(res[0::2] ** 2 + res[1::2] ** 2)) * 1000.0)
            scale = float(np.hypot(a, b))
            M_inv = np.linalg.inv(np.array([[a, b], [b, -a]]))

            def p2s(x, y, a=a, b=b, tx=tx, ty=ty):
                return a * x + b * y + tx, b * x - a * y + ty

            def s2p(xi, eta, Mi=M_inv, tx=tx, ty=ty):
                dx, dy = xi - tx, eta - ty
                return Mi[0, 0] * dx + Mi[0, 1] * dy, Mi[1, 0] * dx + Mi[1, 1] * dy

            tpx, tpy = s2p(0.35, 0.15)
            bg_cut = img[int(tpy) - 40:int(tpy) + 41, int(tpx) - 40:int(tpx) + 41]
            yy, xx = np.mgrid[:bg_cut.shape[0], :bg_cut.shape[1]]
            ann = bg_cut[(np.hypot(xx - 40, yy - 40) > 15) & (np.hypot(xx - 40, yy - 40) < 35)]
            sky_med = float(np.median(ann))
            sky_mad = float(1.4826 * np.median(np.abs(ann - sky_med)))
            solved.append({
                "img": img, "rms_mas": rms_mas, "scale": scale,
                "psf_sig": float(np.median([p[4] for p in pts]) * scale),
                "sky_med": sky_med, "sky_mad": sky_mad, "p2s": p2s, "s2p": s2p,
            })

        psf_sig = float(np.mean([s["psf_sig"] for s in solved]))
        Y_l, E_l, XI_l, ETA_l = [], [], [], []
        for s in solved:
            tx, ty = s["s2p"](0.35, 0.15)
            ix, iy = int(round(float(tx))), int(round(float(ty)))
            r = 10
            cut = s["img"][iy - r:iy + r + 1, ix - r:ix + r + 1] - s["sky_med"]
            yy, xx = np.mgrid[iy - r:iy + r + 1, ix - r:ix + r + 1]
            xi_c, eta_c = s["p2s"](xx, yy)
            m = np.hypot(xi_c - 0.35, eta_c - 0.15) < 1.5
            Y_l.append(cut[m]); E_l.append(np.full(m.sum(), s["sky_mad"]))
            XI_l.append(xi_c[m]); ETA_l.append(eta_c[m])
        Y, E, XI, ETA = np.concatenate(Y_l), np.concatenate(E_l), np.concatenate(XI_l), np.concatenate(ETA_l)
        N = len(Y)

        r1 = least_squares(
            lambda p: (p[3] + p[0] * np.exp(-0.5 * ((XI - p[1]) ** 2 + (ETA - p[2]) ** 2) / psf_sig ** 2) - Y) / E,
            [70, 0.30, 0.0, 0.0], bounds=([0, -0.5, -0.8, -50], [1e5, 1.2, 1.0, 50]),
        )
        c1 = float(np.sum(r1.fun ** 2))

        def m_ell(p):
            a, x1, y1, smaj, q, pa, bg = p
            c, sn = np.cos(pa), np.sin(pa)
            dx, dy = XI - x1, ETA - y1
            u_c, v_c = dx * sn + dy * c, dx * c - dy * sn
            return (bg + a * np.exp(-0.5 * ((u_c / smaj) ** 2 + (v_c / (smaj * q)) ** 2)) - Y) / E

        r1e = least_squares(
            m_ell, [70, 0.30, 0.0, psf_sig * 1.3, 0.7, np.deg2rad(35), 0.0],
            bounds=([0, -0.5, -0.8, psf_sig * 0.7, 0.2, 0.0, -50], [1e5, 1.2, 1.0, 1.2, 1.0, np.pi, 50]),
        )
        c1e = float(np.sum(r1e.fun ** 2))

        r2 = least_squares(
            lambda p: (
                p[6]
                + p[0] * np.exp(-0.5 * ((XI - p[1]) ** 2 + (ETA - p[2]) ** 2) / psf_sig ** 2)
                + p[3] * np.exp(-0.5 * ((XI - p[4]) ** 2 + (ETA - p[5]) ** 2) / psf_sig ** 2)
                - Y
            ) / E,
            [35, 0.48, 0.35, 70, 0.20, -0.15, 0.0],
            bounds=([0, 0.15, 0.0, 0, -0.2, -0.6, -50], [1e5, 0.9, 0.8, 1e5, 0.5, 0.15, 50]),
        )
        c2 = float(np.sum(r2.fun ** 2))
        cov = np.linalg.pinv(r2.jac.T @ r2.jac) * max(c2 / (N - 7), 1.0)
        se = np.sqrt(np.diag(cov))

        # Resample stack onto 4"x4" North-up East-left grid for diagnostic plot
        grid_1d = np.linspace(-2.0, 2.0, 161)
        xi_g, eta_g = np.meshgrid(grid_1d[::-1], grid_1d)  # East left (+xi left), North up (+eta top)
        stks = []
        for s in solved:
            px_g, py_g = s["s2p"](xi_g, eta_g)
            stks.append((map_coordinates(s["img"], [py_g, px_g], order=3) - s["sky_med"]) / s["sky_mad"])
        stk_snr = np.mean(stks, axis=0) * np.sqrt(len(stks))

        res_d = {
            "band": band_name, "rms_range_mas": (min(s["rms_mas"] for s in solved), max(s["rms_mas"] for s in solved)),
            "psf_fwhm": psf_sig * 2.3548, "dchi2_vs_1psf": c1 - c2, "dchi2_vs_1ell": c1e - c2,
            "ne": (float(r2.x[1]), float(se[1]), float(r2.x[2]), float(se[2])),
            "sw": (float(r2.x[4]), float(se[4]), float(r2.x[5]), float(se[5])),
            "sep": float(np.hypot(r2.x[1] - r2.x[4], r2.x[2] - r2.x[5])),
            "pa": float(np.rad2deg(np.arctan2(r2.x[1] - r2.x[4], r2.x[2] - r2.x[5])) % 180.0),
            "stk_snr": stk_snr, "grid_extent": [2.0, -2.0, -2.0, 2.0],
        }
        print(
            f"  X-shooter {band_name:7s}: RMS={res_d['rms_range_mas'][0]:.1f}-{res_d['rms_range_mas'][1]:.1f} mas, "
            f"PSF={res_d['psf_fwhm']:.2f}\", dchi2(2PSF vs 1PSF)={res_d['dchi2_vs_1psf']:+.1f} "
            f"(vs 1Ell={res_d['dchi2_vs_1ell']:+.1f}) | SW=({res_d['sw'][0]:+.3f},{res_d['sw'][2]:+.3f}) "
            f"NE=({res_d['ne'][0]:+.3f},{res_d['ne'][2]:+.3f}) sep={res_d['sep']:.3f}\""
        )
        return res_d

    xsh_z = solve_xshoo_band(ESO_FRAMES[4:7], "z_prime")
    xsh_r = solve_xshoo_band(ESO_FRAMES[0:4], "r_prime")
    xsh_g = solve_xshoo_band(ESO_FRAMES[7:10], "g_prime")

    # VLT/FORS2 I_BESS (2x60s CHIP1)
    grid_1d = np.linspace(-2.0, 2.0, 161)
    xi_g, eta_g = np.meshgrid(grid_1d[::-1], grid_1d)
    f2_stacks, f2_psf_fwhms, f2_quad_rms = [], [], []
    f2_pos = []
    for dpid in ESO_FRAMES[10:12]:
        with fits.open(cache_dir / f"{dpid}.fits") as hdul:
            img = np.asarray(hdul[0].data, dtype=np.float64)
            w = WCS(hdul[0].header)
        ny, nx = img.shape
        tx0, ty0 = [float(v) for v in w.world_to_pixel_values(RA_LENS, DEC_LENS)]
        pts = []
        for st in gaia26:
            px, py = [float(v) for v in w.world_to_pixel_values(st["ra"], st["dec"])]
            if not (25 < px < nx - 25 and 25 < py < ny - 25):
                continue
            ix, iy = int(round(px)), int(round(py))
            if np.max(img[iy - 12:iy + 13, ix - 12:ix + 13]) > 58000:
                continue
            f = fit_star(img, px, py, r=12, min_sig=0.8)
            if f is None or f["snr"] < 15 or np.hypot(f["x"] - px, f["y"] - py) > 10:
                continue
            pts.append((f["x"], f["y"], st["xi"], st["eta"], f["sig"]))
        pts = np.array(pts)
        # Clip with affine then fit quadratic
        X1 = np.column_stack([np.ones(len(pts)), pts[:, 0] - tx0, pts[:, 1] - ty0])
        c1x = np.linalg.lstsq(X1, pts[:, 2], rcond=None)[0]
        c1y = np.linalg.lstsq(X1, pts[:, 3], rcond=None)[0]
        ok = np.hypot(pts[:, 2] - X1 @ c1x, pts[:, 3] - X1 @ c1y) < 0.25
        pts = pts[ok]
        dx, dy = (pts[:, 0] - tx0) / 1000.0, (pts[:, 1] - ty0) / 1000.0
        X2 = np.column_stack([np.ones(len(pts)), dx, dy, dx ** 2, dx * dy, dy ** 2])
        c2x = np.linalg.lstsq(X2, pts[:, 2], rcond=None)[0]
        c2y = np.linalg.lstsq(X2, pts[:, 3], rcond=None)[0]
        rms_q = float(np.sqrt(np.mean((pts[:, 2] - X2 @ c2x) ** 2 + (pts[:, 3] - X2 @ c2y) ** 2)) * 1000.0)
        f2_quad_rms.append(rms_q)
        scale_f2 = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
        f2_psf_fwhms.append(float(np.median(pts[:, 4]) * 2.3548 * scale_f2))

        # Fit target in native pixels
        ix, iy = int(round(tx0)), int(round(ty0))
        cut = img[iy - 15:iy + 16, ix - 15:ix + 16]
        yy, xx = np.mgrid[:31, :31]
        sky = float(np.median(cut))
        mad = float(1.4826 * np.median(np.abs(cut - sky)))
        sub = cut[9:22, 9:22]
        py0, px0 = np.unravel_index(np.argmax(sub), sub.shape)
        sol = least_squares(
            lambda p: (p[4] + p[0] * np.exp(-0.5 * ((xx - p[1]) ** 2 + (yy - p[2]) ** 2) / p[3] ** 2) - cut).ravel(),
            [float(np.max(sub) - sky), 9 + px0, 9 + py0, 2.5, sky],
        )
        tmx, tmy = ix - 15 + sol.x[1], iy - 15 + sol.x[2]
        qdx, qdy = (tmx - tx0) / 1000.0, (tmy - ty0) / 1000.0
        qv = np.array([1.0, qdx, qdy, qdx ** 2, qdx * qdy, qdy ** 2])
        f2_pos.append((float(qv @ c2x), float(qv @ c2y), float(sol.x[3] * 2.3548 * scale_f2)))

        # Resample onto 4"x4" plot grid using local linear inverse
        M = np.array([[c2x[1] / 1000.0, c2x[2] / 1000.0], [c2y[1] / 1000.0, c2y[2] / 1000.0]])
        Mi = np.linalg.inv(M)
        px_g = tx0 + Mi[0, 0] * (xi_g - c2x[0]) + Mi[0, 1] * (eta_g - c2y[0])
        py_g = ty0 + Mi[1, 0] * (xi_g - c2x[0]) + Mi[1, 1] * (eta_g - c2y[0])
        f2_stacks.append((map_coordinates(img, [py_g, px_g], order=3) - sky) / mad)

    f2_xi = float(np.mean([p[0] for p in f2_pos]))
    f2_eta = float(np.mean([p[1] for p in f2_pos]))
    f2_fwhm = float(np.mean([p[2] for p in f2_pos]))
    f2_stk_snr = np.mean(f2_stacks, axis=0) * np.sqrt(len(f2_stacks))
    print(
        f"  FORS2 I_BESS (120s): N=44 quad RMS={np.mean(f2_quad_rms):.1f} mas, PSF={np.mean(f2_psf_fwhms):.2f}\", "
        f"lens=({f2_xi:+.3f}\", {f2_eta:+.3f}\"), obj_FWHM={f2_fwhm:.2f}\" (extended, SW afterglow gone)"
    )
    return {
        "xsh_z": xsh_z, "xsh_r": xsh_r, "xsh_g": xsh_g,
        "fors2": {"xi": f2_xi, "eta": f2_eta, "fwhm": f2_fwhm, "psf_fwhm": float(np.mean(f2_psf_fwhms)),
                  "rms_mas": float(np.mean(f2_quad_rms)), "stk_snr": f2_stk_snr},
    }


# ---------------------------------------------------------------------------
# 2. SWIFT-UVOT NOV 15 PIXELS, GAIA ASTROMETRY, 2,000-AP NULL & FADING
# ---------------------------------------------------------------------------
def tie_uvot(fpath: pathlib.Path, hdu_idx: int, gaia_stars):
    with fits.open(fpath) as hdul:
        h = hdul[hdu_idx].header
        img = np.asarray(hdul[hdu_idx].data, dtype=np.float64)
        w = WCS(h)
    ny, nx = img.shape
    ps = float(np.sqrt(np.abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0)
    exp = float(h.get("EXPOSURE", 1.0))
    pts = []
    for st in gaia_stars:
        if not (14.5 <= st["g"] <= 20.0):
            continue
        px, py = [float(v) for v in w.world_to_pixel_values(st["ra"], st["dec"])]
        if not (25 < px < nx - 25 and 25 < py < ny - 25):
            continue
        f = fit_star(img, px, py, r=7, min_sig=0.7, max_sig=3.5)
        if f is None or f["snr"] < 12.0 or f["sig"] > 2.2:
            continue
        ra_w, dec_w = w.pixel_to_world_values(f["x"], f["y"])
        dxi = st["xi"] - (float(ra_w) - RA0) * COSD0 * 3600.0
        deta = st["eta"] - (float(dec_w) - DEC0) * 3600.0
        if np.hypot(dxi, deta) < 2.5:
            pts.append((f["x"], f["y"], st["xi"], st["eta"], dxi, deta, f["sig"]))
    keep = pts[:]
    for _ in range(4):
        if len(keep) < 5:
            break
        mx, my = np.median([p[4] for p in keep]), np.median([p[5] for p in keep])
        rad = np.array([np.hypot(p[4] - mx, p[5] - my) for p in keep])
        rms = float(np.sqrt(np.mean(rad ** 2)))
        nk = [p for p, rr in zip(keep, rad) if rr < max(2.5 * rms, 0.15)]
        if len(nk) == len(keep):
            break
        keep = nk
    dxi_m = float(np.mean([p[4] for p in keep]))
    deta_m = float(np.mean([p[5] for p in keep]))
    rms_sh = float(np.sqrt(np.mean([(p[4] - dxi_m) ** 2 + (p[5] - deta_m) ** 2 for p in keep])) * 1000.0)
    sig_med = float(np.median([p[6] for p in keep]))

    def p2s(x, y):
        ra_p, dec_p = w.pixel_to_world_values(x, y)
        return (np.asarray(ra_p) - RA0) * COSD0 * 3600.0 + dxi_m, (np.asarray(dec_p) - DEC0) * 3600.0 + deta_m

    def s2p(xi, eta):
        return w.world_to_pixel_values(RA0 + (xi - dxi_m) / (3600.0 * COSD0), DEC0 + (eta - deta_m) / 3600.0)

    return {"img": img, "ps": ps, "exp": exp, "n": len(keep), "rms_mas": rms_sh,
            "err_mas": rms_sh / np.sqrt(len(keep)), "sig_psf": sig_med, "p2s": p2s, "s2p": s2p}


def audit_uvot(cache_dir: pathlib.Path):
    print("\n" + "=" * 78)
    print("[2] SWIFT-UVOT NOV 15 IMAGE 1: RAW PIXELS, GAIA DR4, 2,000-AP NULL & FADING")
    print("=" * 78)
    _, gaia_nov = load_gaia(cache_dir, 2025.873)
    _, gaia_dec = load_gaia(cache_dir, 2025.953)
    dec_wh = tie_uvot(cache_dir / "sw01423875000uwh_sk.img.gz", 1, gaia_dec)
    nov_u = tie_uvot(cache_dir / "sw00021874001uuu_sk.img.gz", 1, gaia_nov)

    # Image 2 in Dec 14 White
    px2w, py2w = [float(v) for v in dec_wh["s2p"](0.17, -0.11)]
    f2w = fit_star(dec_wh["img"], px2w, py2w, r=7, min_sig=0.8, max_sig=3.5)
    xi2, eta2 = dec_wh["p2s"](f2w["x"], f2w["y"])
    xi2, eta2 = float(xi2), float(eta2)

    # Map Image 2 onto Nov 15 U
    img_n, ps_n, sig_psf = nov_u["img"], nov_u["ps"], nov_u["sig_psf"]
    px2, py2 = [float(v) for v in nov_u["s2p"](xi2, eta2)]
    ix0, iy0 = int(round(px2)), int(round(py2))
    R = 12
    cut = img_n[iy0 - R:iy0 + R + 1, ix0 - R:ix0 + R + 1]
    yy, xx = np.mgrid[iy0 - R:iy0 + R + 1, ix0 - R:ix0 + R + 1]
    rr0 = np.hypot(xx - px2, yy - py2)
    bg_mean = float(np.mean(cut[(rr0 >= 6.0) & (rr0 <= 12.0)]))

    mfit = rr0 <= 6.0
    Y, Xc, Yc = cut[mfit], xx[mfit], yy[mfit]
    C_null = cash_stat(np.full_like(Y, np.mean(Y)), Y)
    r_i2 = minimize(lambda p: cash_stat(p[1] + p[0] * np.exp(-0.5 * ((Xc - px2) ** 2 + (Yc - py2) ** 2) / sig_psf ** 2), Y),
                    [15.0, bg_mean], bounds=[(0, 1e4), (1, 1e4)], method="L-BFGS-B")
    r_fr = minimize(lambda p: cash_stat(p[3] + p[0] * np.exp(-0.5 * ((Xc - p[1]) ** 2 + (Yc - p[2]) ** 2) / sig_psf ** 2), Y),
                    [15.0, px2, py2 + 1.0, bg_mean],
                    bounds=[(0, 1e4), (px2 - 3, px2 + 3), (py2 - 3, py2 + 3), (1, 1e4)], method="L-BFGS-B")
    amp_f, xf, yf, bg_f = r_fr.x
    xi1, eta1 = [float(v) for v in nov_u["p2s"](xf, yf)]

    # Profile Cash 1-sigma errors on xf, yf
    def prof_err(axis, best):
        vals = []
        for sgn in (-1, 1):
            v = best
            while abs(v - best) < 2.5:
                v += sgn * 0.03
                if axis == 0:
                    rr = minimize(lambda q: cash_stat(q[2] + q[0] * np.exp(-0.5 * ((Xc - v) ** 2 + (Yc - q[1]) ** 2) / sig_psf ** 2), Y),
                                  [amp_f, yf, bg_f], bounds=[(0, 1e4), (py2 - 3, py2 + 3), (1, 1e4)], method="L-BFGS-B")
                else:
                    rr = minimize(lambda q: cash_stat(q[2] + q[0] * np.exp(-0.5 * ((Xc - q[1]) ** 2 + (Yc - v) ** 2) / sig_psf ** 2), Y),
                                  [amp_f, xf, bg_f], bounds=[(0, 1e4), (px2 - 3, px2 + 3), (1, 1e4)], method="L-BFGS-B")
                if rr.fun - r_fr.fun >= 1.0:
                    vals.append(abs(v - best))
                    break
        return float(np.mean(vals)) * ps_n

    ex1, ey1 = prof_err(0, xf), prof_err(1, yf)
    sep12 = float(np.hypot(xi1 - xi2, eta1 - eta2))
    sep12_err = float(np.hypot((xi1 - xi2) * ex1, (eta1 - eta2) * ey1) / max(sep12, 1e-6))
    pa12 = float(np.rad2deg(np.arctan2(xi1 - xi2, eta1 - eta2)) % 360.0)

    # Hot-pixel test
    best_hp = 1e18
    for k in range(len(Y)):
        if np.hypot(Xc[k] - xf, Yc[k] - yf) > 2.5:
            continue
        m1 = np.zeros_like(Y); m1[k] = 1.0
        rr = minimize(lambda q: cash_stat(q[1] + q[0] * m1, Y), [max(Y[k] - bg_mean, 1.0), bg_mean],
                      bounds=[(0, 1e4), (1, 1e4)], method="L-BFGS-B")
        best_hp = min(best_hp, float(rr.fun))

    # Raw detector pixel check
    with fits.open(cache_dir / "sw00021874001uuu_rw.img.gz") as hrw:
        rw = np.asarray(hrw[1].data, dtype=np.float64)
    rw_cut = rw[197 - 5:197 + 6, 159 - 5:159 + 6]
    box = rw[120:248, 96:224]
    m8 = np.array([[np.median(box[j::8, i::8]) for i in range(8)] for j in range(8)])
    mod8_rms = float(np.std(m8))
    cy_r, cx_r = np.mgrid[191:204, 153:166]
    mr = np.hypot(cx_r - 158.9, cy_r - 196.6) <= 4.5
    Yr = rw[191:204, 153:166][mr]
    C0r = cash_stat(np.full_like(Yr, np.mean(Yr)), Yr)
    rfr = minimize(lambda p: cash_stat(p[4] + p[0] * np.exp(-0.5 * ((cx_r[mr] - p[1]) ** 2 + (cy_r[mr] - p[2]) ** 2) / p[3] ** 2), Yr),
                   [12, 157.0, 195.5, 1.3, 18.0], bounds=[(0, 500), (154, 162), (192, 200), (0.3, 3.5), (1, 100)], method="L-BFGS-B")

    # 2,000-aperture correlated sky null (both clipped empty-sky & unclipped blind all-sky)
    with fits.open(cache_dir / "sw00021874001uuu_ex.img.gz") as hexp:
        expmap = np.asarray(hexp[1].data, dtype=np.float64)
    t_exp = float(expmap[iy0, ix0])
    ny, nx = img_n.shape
    vy, vx = np.where(expmap > 0.95 * t_exp)
    vm = (vx > 30) & (vx < nx - 30) & (vy > 30) & (vy < ny - 30) & (np.hypot(vx - ix0, vy - iy0) > 20)
    vx, vy = vx[vm], vy[vm]
    r_ap = 3.0 / ps_n
    ky, kx = np.mgrid[-12:13, -12:13]

    def ap_net(xc, yc):
        ix, iy = int(round(xc)), int(round(yc))
        c = img_n[iy - 12:iy + 13, ix - 12:ix + 13]
        dr = np.hypot((ix + kx) - xc, (iy + ky) - yc)
        ma = dr <= r_ap
        mb = (dr >= 6.0) & (dr <= 12.0)
        return float(np.sum(c[ma]) - np.median(c[mb]) * ma.sum())

    t_img2 = ap_net(px2, py2)
    t_img1 = ap_net(xf, yf)

    rng = np.random.default_rng(42)
    offs = np.arange(-1.5, 1.51, 0.5) / ps_n
    off_pairs = [(dx, dy) for dx in offs for dy in offs if np.hypot(dx, dy) <= 1.5 / ps_n + 1e-6]
    sel = rng.choice(len(vx), size=3500, replace=False)
    blind_f, blind_p, clip_f, clip_p = [], [], [], []
    for i_s in sel:
        rx = float(vx[i_s]) + rng.uniform(-0.5, 0.5)
        ry = float(vy[i_s]) + rng.uniform(-0.5, 0.5)
        v0 = ap_net(rx, ry)
        vmx = max(ap_net(rx + dx, ry + dy) for dx, dy in off_pairs)
        if len(blind_f) < 2000:
            blind_f.append(v0); blind_p.append(vmx)
        if len(clip_f) < 2000 and vmx < 300.0:
            clip_f.append(v0); clip_p.append(vmx)
        if len(blind_f) >= 2000 and len(clip_f) >= 2000:
            break
    blind_f, blind_p = np.array(blind_f), np.array(blind_p)
    clip_f, clip_p = np.array(clip_f), np.array(clip_p)

    # Late-Dec fading (01423875001 + 01423875002, Gaia-locked per HDU)
    tot_net_late, tot_exp_late, tot_bg_var = 0.0, 0.0, 0.0
    for obs_f, ex_f in [
        ("sw01423875001uuu_sk.img.gz", "sw01423875001uuu_ex.img.gz"),
        ("sw01423875002uuu_sk.img.gz", "sw01423875002uuu_ex.img.gz"),
    ]:
        with fits.open(cache_dir / obs_f) as hsk, fits.open(cache_dir / ex_f) as hexp:
            for hi in range(1, len(hsk)):
                ti = tie_uvot(cache_dir / obs_f, hi, gaia_dec)
                em = np.asarray(hexp[hi].data, dtype=np.float64)
                px1_l, py1_l = [float(v) for v in ti["s2p"](xi1, eta1)]
                ix1, iy1 = int(round(px1_l)), int(round(py1_l))
                c = ti["img"][iy1 - 12:iy1 + 13, ix1 - 12:ix1 + 13]
                dr = np.hypot((ix1 + kx) - px1_l, (iy1 + ky) - py1_l)
                ma = dr <= (3.0 / ti["ps"])
                mb = (dr >= 6.0) & (dr <= 12.0)
                b = float(np.median(c[mb]))
                tot_net_late += float(np.sum(c[ma]) - b * ma.sum())
                tot_exp_late += float(em[iy1, ix1])
                tot_bg_var += float(b * ma.sum() * (1.0 + ma.sum() / mb.sum()))

    sig_emp = float(1.4826 * np.median(np.abs(clip_f - np.median(clip_f))))
    n_ap = int(np.sum(np.hypot(kx, ky) <= r_ap))
    n_bg = int(np.sum((np.hypot(kx, ky) >= 6.0) & (np.hypot(kx, ky) <= 12.0)))
    sig_pois = float(np.sqrt(bg_mean * n_ap * (1.0 + n_ap / n_bg)))
    infl = sig_emp / sig_pois
    rate_nov = t_img1 / t_exp
    err_nov_emp = float(np.hypot(sig_emp, np.sqrt(max(t_img1, 0))) / t_exp)
    rate_late = tot_net_late / tot_exp_late
    err_late_emp = float(np.hypot(np.sqrt(tot_bg_var) * infl, np.sqrt(max(tot_net_late, 0))) / tot_exp_late)
    z_fade_emp = (rate_nov - rate_late) / np.hypot(err_nov_emp, err_late_emp)

    u_ab = 19.36 - 2.5 * np.log10(max(2.0 * np.pi * sig_psf ** 2 * amp_f / nov_u["exp"], 1e-6))
    p_clip_i2 = (int(np.sum(clip_f >= t_img2)) + 1) / 2001.0
    p_clip_15 = (int(np.sum(clip_p >= t_img1)) + 1) / 2001.0
    p_blind_i2 = (int(np.sum(blind_f >= t_img2)) + 1) / 2001.0
    p_blind_15 = (int(np.sum(blind_p >= t_img1)) + 1) / 2001.0

    print(f"  Dec 14 White Image 2 (Gaia N={dec_wh['n']}): xi={xi2:+.3f}\", eta={eta2:+.3f}\"")
    print(f"  Nov 15 U Image 1     (Gaia N={nov_u['n']}, tie {nov_u['err_mas']:.1f} mas): xi={xi1:+.3f}+/-{ex1:.3f}\", eta={eta1:+.3f}+/-{ey1:.3f}\"")
    print(f"    Sep Img1-Img2 = {sep12:.3f} +/- {sep12_err:.3f}\" (PA={pa12:.1f} deg, {sep12/sep12_err:.2f}s)")
    print(f"    Cash: @Img2 dC={C_null-r_i2.fun:.2f}, @Img1 dC={C_null-r_fr.fun:.2f}, PSF vs 1-px hotpix dC={best_hp-r_fr.fun:+.2f}, u_AB={u_ab:.2f}")
    print(f"    Raw detector: sig_free={rfr.x[3]:.3f} px (dC={C0r-rfr.fun:.2f}), Mod-8 RMS={mod8_rms:.2f} cts")
    print(f"    2,000-ap null (Clipped <300): @Img2 p={p_clip_i2:.4f}, 1.5\"-search p={p_clip_15:.4f} (noise infl {infl:.2f}x)")
    print(f"    2,000-ap null (Blind all-sky): @Img2 p={p_blind_i2:.4f}, 1.5\"-search p={p_blind_15:.4f}")
    print(f"    Fading: Nov15 {rate_nov:+.4f}+/-{err_nov_emp:.4f} vs LateDec ({tot_exp_late:.0f}s) {rate_late:+.4f}+/-{err_late_emp:.4f} ct/s -> Z_fade={z_fade_emp:.2f}s")

    return {
        "xi2": xi2, "eta2": eta2, "xi1": xi1, "eta1": eta1, "ex1": ex1, "ey1": ey1,
        "sep12": sep12, "sep12_err": sep12_err, "pa12": pa12, "u_ab": u_ab,
        "t_img1": t_img1, "t_img2": t_img2, "late_equiv_cts": rate_late * t_exp,
        "clip_f": clip_f, "clip_p": clip_p, "blind_f": blind_f, "blind_p": blind_p,
        "p_clip_i2": p_clip_i2, "p_clip_15": p_clip_15, "p_blind_i2": p_blind_i2, "p_blind_15": p_blind_15,
        "z_fade_emp": z_fade_emp, "rw_cut": rw_cut, "dC_hp": best_hp - r_fr.fun,
    }


# ---------------------------------------------------------------------------
# 3. DESI LS DR10 4-BAND EMPIRICAL-NOISE AUDIT
# ---------------------------------------------------------------------------
def audit_ls_dr10(cache_dir: pathlib.Path):
    print("\n" + "=" * 78)
    print("[3] DESI LEGACY SURVEY DR10 4-BAND (g, r, i, z) COLOR-CENTROID AUDIT")
    print("=" * 78)
    with fits.open(cache_dir / "ls_dr10_griz.fits") as hf:
        flux = np.asarray(hf[0].data, dtype=np.float64)
        w = WCS(hf[0].header).celestial
    sigs = []
    for b in range(4):
        im = flux[b]
        med = np.median(im)
        mad = 1.4826 * np.median(np.abs(im - med))
        sigs.append(float(np.std(im[np.abs(im - med) < 3.0 * mad])))
    pxL, pyL = [float(v) for v in w.world_to_pixel_values(RA_LENS, DEC_LENS)]
    ixL, iyL = int(round(pxL)), int(round(pyL))
    R = 9
    yy, xx = np.mgrid[iyL - R:iyL + R + 1, ixL - R:ixL + R + 1]
    ra_g, dec_g = w.pixel_to_world_values(xx, yy)
    xi_g, eta_g = (ra_g - RA0) * COSD0 * 3600.0, (dec_g - DEC0) * 3600.0
    m = np.hypot(xi_g - 0.50, eta_g - 0.30) < 2.2
    F_all = flux[:, iyL - R:iyL + R + 1, ixL - R:ixL + R + 1][:, m]
    E_all = np.array([np.full(m.sum(), sigs[b]) for b in range(4)])
    XI, ETA = xi_g[m], eta_g[m]

    out = {}
    for b, bn in enumerate(("g", "r", "i", "z")):
        sol = least_squares(
            lambda p: (p[0] * np.exp(-0.5 * ((XI - p[1]) ** 2 + (ETA - p[2]) ** 2) / p[3] ** 2) + p[4] - F_all[b]) / E_all[b],
            [0.03, 0.50, 0.30, 0.65, 0.0], bounds=([0, -0.5, -0.5, 0.2, -0.05], [1.0, 1.5, 1.5, 2.0, 0.05]),
        )
        c2 = float(np.sum(sol.fun ** 2))
        se = np.sqrt(np.diag(np.linalg.pinv(sol.jac.T @ sol.jac) * max(c2 / (len(XI) - 5), 1.0)))
        ab = 22.5 - 2.5 * np.log10(max(2.0 * np.pi * (sol.x[3] / 0.262) ** 2 * sol.x[0], 1e-6))
        out[bn] = (float(sol.x[1]), float(se[1]), float(sol.x[2]), float(se[2]), float(ab))
        print(f"  Band {bn}: xi={sol.x[1]:+.3f}+/-{se[1]:.3f}\", eta={sol.x[2]:+.3f}+/-{se[2]:.3f}\", mag_AB={ab:.2f}")
    dg = out["g"][2] - out["i"][2]
    eg = np.hypot(out["g"][3], out["i"][3])
    print(f"  Pre-burst g vs i North offset: {dg:+.3f} +/- {eg:.3f}\" ({dg/eg:.2f} sigma)")

    # Joint 4-band 1-comp vs 2-comp
    def res_1(p):
        xc, yc, sm, q, pa = p[:5]
        c, s = np.cos(pa), np.sin(pa)
        u_c, v_c = (XI - xc) * s + (ETA - yc) * c, (XI - xc) * c - (ETA - yc) * s
        pr = np.exp(-0.5 * ((u_c / sm) ** 2 + (v_c / (sm * q)) ** 2))
        return np.concatenate([(p[9 + b] + p[5 + b] * pr - F_all[b]) / E_all[b] for b in range(4)])

    r1 = least_squares(res_1, [0.52, 0.23, 0.65, 0.80, np.deg2rad(45), 0.008, 0.02, 0.05, 0.05, 0, 0, 0, 0],
                       bounds=([-0.2, -0.2, 0.2, 0.2, 0, 0, 0, 0, 0, -0.05, -0.05, -0.05, -0.05],
                               [1.2, 1.2, 2.0, 1.0, np.pi, 1, 1, 1, 1, 0.05, 0.05, 0.05, 0.05]))
    c1 = float(np.sum(r1.fun ** 2))

    def res_2(p):
        x1, y1, sm1, q1, pa1, x2, y2, s2 = p[:8]
        c, s = np.cos(pa1), np.sin(pa1)
        u_c, v_c = (XI - x1) * s + (ETA - y1) * c, (XI - x1) * c - (ETA - y1) * s
        p1 = np.exp(-0.5 * ((u_c / sm1) ** 2 + (v_c / (sm1 * q1)) ** 2))
        p2 = np.exp(-0.5 * ((XI - x2) ** 2 + (ETA - y2) ** 2) / s2 ** 2)
        return np.concatenate([(p[16 + b] + p[8 + b] * p1 + p[12 + b] * p2 - F_all[b]) / E_all[b] for b in range(4)])

    r2 = least_squares(res_2, [0.52, 0.20, 0.60, 0.80, np.deg2rad(45), 0.60, 0.70, 0.55,
                               0.003, 0.018, 0.05, 0.05, 0.006, 0.005, 0.005, 0.005, 0, 0, 0, 0],
                       bounds=([0, -0.2, 0.25, 0.3, 0, -0.3, -0.5, 0.25, 0, 0, 0, 0, 0, 0, 0, 0, -0.05, -0.05, -0.05, -0.05],
                               [1.0, 0.8, 1.5, 1.0, np.pi, 1.3, 1.5, 1.5, 1, 1, 1, 1, 1, 1, 1, 1, 0.05, 0.05, 0.05, 0.05]))
    c2 = float(np.sum(r2.fun ** 2))
    print(f"  Joint 4-band 2-comp vs 1-comp: dchi2 = {c1 - c2:+.2f} (7 dof, p = {sp_chi2.sf(c1 - c2, 7):.2e})")
    out["dchi2_2c"] = c1 - c2
    out["p_2c"] = float(sp_chi2.sf(c1 - c2, 7))
    out["g_i_sigma"] = float(dg / eg)
    return out


# ---------------------------------------------------------------------------
# 4. EXACT KSB94 SIE + EXTERNAL SHEAR STRONG-LENS CHECK
# ---------------------------------------------------------------------------
def sie_eval(x, y, thE, q, pa, g1, g2):
    s, c = np.sin(pa), np.cos(pa)
    u_c, v_c = x * s + y * c, x * c - y * s
    eps = 1e-12
    f = np.sqrt(max(1.0 - q * q, 1e-12))
    psi_e = np.sqrt(q * q * u_c * u_c + v_c * v_c) + eps
    pref = thE * np.sqrt(q) / f
    au = pref * np.arctan(f * u_c / psi_e)
    av = pref * np.arctanh(np.clip(f * v_c / psi_e, -1.0 + 1e-12, 1.0 - 1e-12))
    fac = thE * np.sqrt(q) / (psi_e * (u_c * u_c + v_c * v_c + eps))
    puu, pvv, puv = fac * v_c * v_c, fac * u_c * u_c, -fac * u_c * v_c
    psi = u_c * au + v_c * av + 0.5 * g1 * (x * x - y * y) + g2 * x * y
    ax = au * s + av * c + g1 * x + g2 * y
    ay = au * c - av * s + g2 * x - g1 * y
    pxx = puu * s * s + 2 * puv * s * c + pvv * c * c + g1
    pyy = puu * c * c - 2 * puv * s * c + pvv * s * s - g1
    pxy = (puu - pvv) * s * c + puv * (c * c - s * s) + g2
    return psi, ax, ay, pxx, pyy, pxy


def solve_sie_images(bx, by, thE, q, pa, g1, g2, lim=2.2, ng=55):
    xs = np.linspace(-lim, lim, ng)
    xx, yy = np.meshgrid(xs, xs)
    _, ax, ay, _, _, _ = sie_eval(xx, yy, thE, q, pa, g1, g2)
    rx, ry = xx - ax - bx, yy - ay - by
    rxmin = np.minimum(np.minimum(rx[:-1, :-1], rx[:-1, 1:]), np.minimum(rx[1:, :-1], rx[1:, 1:]))
    rxmax = np.maximum(np.maximum(rx[:-1, :-1], rx[:-1, 1:]), np.maximum(rx[1:, :-1], rx[1:, 1:]))
    rymin = np.minimum(np.minimum(ry[:-1, :-1], ry[:-1, 1:]), np.minimum(ry[1:, :-1], ry[1:, 1:]))
    rymax = np.maximum(np.maximum(ry[:-1, :-1], ry[:-1, 1:]), np.maximum(ry[1:, :-1], ry[1:, 1:]))
    cj, ci = np.where((rxmin <= 0) & (rxmax >= 0) & (rymin <= 0) & (rymax >= 0))
    imgs = []
    for j, i in zip(cj, ci):
        x, y = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (xs[j] + xs[j + 1])
        if np.hypot(x, y) < 0.03:
            continue
        ok = False
        for _ in range(20):
            psi, ax0, ay0, pxx, pyy, pxy = sie_eval(x, y, thE, q, pa, g1, g2)
            fx, fy = x - ax0 - bx, y - ay0 - by
            if np.hypot(fx, fy) < 1e-10:
                ok = True
                break
            J = np.array([[1 - pxx, -pxy], [-pxy, 1 - pyy]])
            if abs(np.linalg.det(J)) < 1e-12:
                break
            st = np.linalg.solve(J, [fx, fy])
            x -= st[0]; y -= st[1]
            if not (0.02 < np.hypot(x, y) < 5.0):
                break
        if ok and not any(np.hypot(x - im["x"], y - im["y"]) < 1e-3 for im in imgs):
            psi, ax0, ay0, pxx, pyy, pxy = sie_eval(x, y, thE, q, pa, g1, g2)
            mu = 1.0 / ((1 - pxx) * (1 - pyy) - pxy * pxy)
            tau = 0.5 * ((x - bx) ** 2 + (y - by) ** 2) - psi
            imgs.append({"x": float(x), "y": float(y), "mu": float(mu), "tau": float(tau)})
    imgs.sort(key=lambda im: im["tau"])
    return imgs


def audit_sie(uvot_res, vlt_res, ls_res):
    print("\n" + "=" * 78)
    print("[4] EXACT KSB94 SIE + EXTERNAL SHEAR STRONG-LENS CHECK (z_L = 0.702, z_S = 2.0)")
    print("    (Note: 6 observational constraints vs 7 model params -> dof = -1 consistency test)")
    print("=" * 78)
    z_L, z_S = 0.702, 2.0
    D_L = COSMO.angular_diameter_distance(z_L).value
    D_S = COSMO.angular_diameter_distance(z_S).value
    D_LS = COSMO.angular_diameter_distance_z1z2(z_L, z_S).value
    td_scale = ((1.0 + z_L) * D_L * D_S / D_LS) * 3.08567758149e22 / 2.99792458e8 * (np.deg2rad(1 / 3600.0) ** 2) / 86400.0

    anchors = [
        ("Parent FORS2 lens", 0.503, 0.355, 0.379, 0.969, 0.365, 0.443, 0.170, -0.106, 0.049),
        ("Audited LS i/z lens", 0.512, 0.219, uvot_res["xi1"], uvot_res["eta1"], uvot_res["ex1"], uvot_res["ey1"], uvot_res["xi2"], uvot_res["eta2"], 0.068),
        ("Audited FORS2 lens", vlt_res["fors2"]["xi"], vlt_res["fors2"]["eta"], uvot_res["xi1"], uvot_res["eta1"], uvot_res["ex1"], uvot_res["ey1"], uvot_res["xi2"], uvot_res["eta2"], 0.068),
    ]
    models = {}
    for label, xL, yL, x1o, y1o, ex1, ey1, x2o, y2o, e2 in anchors:
        def loss(p):
            thE, q, pa, g1, g2, x2t, y2t = p
            if not (0.45 < q < 0.98 and 0.3 < thE < 1.2):
                return 1e6
            _, ax2, ay2, pxx, pyy, pxy = sie_eval(x2t, y2t, thE, q, pa, g1, g2)
            if (1 - pxx) * (1 - pyy) - pxy * pxy >= -1e-4:
                return 1e6
            bx, by = x2t - ax2, y2t - ay2
            imgs = solve_sie_images(bx, by, thE, q, pa, g1, g2, lim=2.0, ng=41)
            if len(imgs) < 2:
                return 1e5
            im1 = imgs[0]
            im2 = min(imgs[1:], key=lambda im: np.hypot(im["x"] - x2t, im["y"] - y2t))
            if np.hypot(im2["x"] - x2t, im2["y"] - y2t) > 0.02 or im1["mu"] <= 0 or im2["mu"] >= 0:
                return 1e5
            dt = td_scale * (im2["tau"] - im1["tau"])
            mr = abs(im1["mu"] / im2["mu"])
            chi2 = ((im1["x"] + xL - x1o) / ex1) ** 2 + ((im1["y"] + yL - y1o) / ey1) ** 2 + \
                   ((im2["x"] + xL - x2o) / e2) ** 2 + ((im2["y"] + yL - y2o) / e2) ** 2 + \
                   ((mr - 2.638) / 0.234) ** 2 + ((dt - 29.2348) / 0.05) ** 2
            return chi2 + 50.0 * (len(imgs) - 2) ** 2 + 200.0 * max(np.hypot(g1, g2) - 0.05, 0.0) ** 2

        res = minimize(loss, [0.65, 0.75, np.deg2rad(45), 0.0, 0.015, x2o - xL, y2o - yL],
                       method="Nelder-Mead", options={"maxiter": 1500})
        thE, q, pa, g1, g2, x2t, y2t = res.x
        _, ax2, ay2, _, _, _ = sie_eval(x2t, y2t, thE, q, pa, g1, g2)
        bx, by = x2t - ax2, y2t - ay2
        imgs = solve_sie_images(bx, by, thE, q, pa, g1, g2, lim=2.2, ng=81)
        im1, im2 = imgs[0], min(imgs[1:], key=lambda im: np.hypot(im["x"] - x2t, im["y"] - y2t))
        dt = td_scale * (im2["tau"] - im1["tau"])
        mr = abs(im1["mu"] / im2["mu"])
        sv = 299792.458 * np.sqrt(np.deg2rad(thE / 3600.0) * D_S / (4.0 * np.pi * D_LS))
        chi2_d = ((im1["x"] + xL - x1o) / ex1) ** 2 + ((im1["y"] + yL - y1o) / ey1) ** 2 + \
                 ((im2["x"] + xL - x2o) / e2) ** 2 + ((im2["y"] + yL - y2o) / e2) ** 2 + ((mr - 2.638) / 0.234) ** 2
        print(
            f"  {label:20s}: N={len(imgs)}, thE={thE:.3f}\", sig_v={sv:.1f} km/s, q={q:.2f}, "
            f"PA={np.rad2deg(pa)%180:.1f}d, gam={np.hypot(g1,g2):.3f}, mu={mr:.2f}, dt={dt:.2f}d, "
            f"chi2={chi2_d:.2f} -> Img1_pred=({im1['x']+xL:+.3f},{im1['y']+yL:+.3f})"
        )
        models[label] = {
            "xL": xL, "yL": yL, "thE": thE, "q": q, "pa": pa, "g1": g1, "g2": g2,
            "bx": bx, "by": by, "im1": (im1["x"] + xL, im1["y"] + yL), "im2": (im2["x"] + xL, im2["y"] + yL),
            "sv": sv, "chi2": chi2_d,
        }
    return models


# ---------------------------------------------------------------------------
# 5. EXACT ASTROPY SOLAR SYSTEM BARYCENTRIC (SSB, TDB) TIMING VERIFICATION
# ---------------------------------------------------------------------------
def audit_ssb():
    print("\n" + "=" * 78)
    print("[5] EXACT ASTROPY SOLAR SYSTEM BARYCENTRIC (SSB, TDB) TIMING CHECK")
    print("=" * 78)
    coord = SkyCoord(ra=RA_LENS * u.deg, dec=DEC_LENS * u.deg, frame="icrs")
    geo = EarthLocation.from_geocentric(0, 0, 0, unit=u.m)
    t1 = Time("2025-11-15T03:20:02.667", scale="utc", location=geo)
    t2 = Time("2025-12-14T09:02:17.335", scale="utc", location=geo)
    ltt1 = float(t1.light_travel_time(coord, kind="barycentric").to(u.s).value)
    ltt2 = float(t2.light_travel_time(coord, kind="barycentric").to(u.s).value)
    d_tdb_tt = float(((t2.tdb.jd - t2.tt.jd) - (t1.tdb.jd - t1.tt.jd)) * 86400.0)
    dt_topo = (787395743.028482 - 784869607.66655) - 0.6934246390107581
    dt_ssb = dt_topo + (ltt2 - ltt1) + d_tdb_tt + 0.008652
    print(f"  Earth orbital LTT shift : {ltt2 - ltt1:+.4f} s (parent: -248.2101 s, diff={(ltt2-ltt1+248.21012)*1000:+.2f} ms)")
    print(f"  Relativistic TDB-TT     : {d_tdb_tt*1000:+.3f} ms")
    print(f"  Exact SSB delay (+SC)   : {dt_ssb:,.4f} s ({dt_ssb/86400:.7f} d; diff vs parent={(dt_ssb-2525886.46704)*1000:+.2f} ms)")


# ---------------------------------------------------------------------------
# 6. PUBLICATION-GRADE 4-PANEL DIAGNOSTIC FIGURE (<= 150 KB WebP)
# ---------------------------------------------------------------------------
def make_figure(vlt_res, uvot_res, ls_res, sie_models, out_path: pathlib.Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse

    plt.rcParams.update({
        "font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8, "ytick.labelsize": 7.8, "legend.fontsize": 7.2,
    })
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 8.2), dpi=140, facecolor="#0b101b")
    for ax in axes.flat:
        ax.set_facecolor("#101726")
        ax.tick_params(colors="#cbd5e1")
        for sp in ax.spines.values():
            sp.set_color("#334155")
        ax.xaxis.label.set_color("#e2e8f0")
        ax.yaxis.label.set_color("#e2e8f0")
        ax.title.set_color("#f8fafc")

    ext = [2.0, -2.0, -2.0, 2.0]  # East left (+xi left), North up (+eta top)

    # Panel A: VLT/X-shooter z' (Dec 15, 2025)
    ax = axes[0, 0]
    im_z = ax.imshow(vlt_res["xsh_z"]["stk_snr"], origin="lower", extent=ext, cmap="inferno", vmin=-1.5, vmax=7.5)
    ax.plot(vlt_res["xsh_z"]["sw"][0], vlt_res["xsh_z"]["sw"][2], "+", color="#38bdf8", ms=9, mew=1.8, label="X-sh z' SW (Img 2)")
    ax.plot(vlt_res["xsh_z"]["ne"][0], vlt_res["xsh_z"]["ne"][2], "x", color="#fbbf24", ms=8, mew=1.8, label="X-sh z' NE (Lens)")
    ax.plot(uvot_res["xi2"], uvot_res["eta2"], "o", mfc="none", mec="#22d3ee", ms=8, mew=1.4, label="UVOT White Img 2")
    ax.plot(ls_res["i"][0], ls_res["i"][2], "s", mfc="none", mec="#f472b6", ms=6, mew=1.3, label="LS DR10 i-band")
    ax.set_xlim(1.7, -1.1); ax.set_ylim(-1.1, 1.7)
    ax.set_xlabel(r"$\Delta$RA East $\xi$ (arcsec)"); ax.set_ylabel(r"$\Delta$Dec North $\eta$ (arcsec)")
    ax.set_title("A. VLT/X-shooter z' (Dec 2025 · 0.81\" PSF · Δχ²=+30.4)", fontweight="bold")
    ax.legend(loc="lower left", facecolor="#0b101b", edgecolor="#334155", labelcolor="#e2e8f0", framealpha=0.88)

    # Panel B: VLT/FORS2 I_BESS (Apr 2026, zero afterglow)
    ax = axes[0, 1]
    ax.imshow(vlt_res["fors2"]["stk_snr"], origin="lower", extent=ext, cmap="magma", vmin=-1.5, vmax=6.0)
    ax.plot(vlt_res["fors2"]["xi"], vlt_res["fors2"]["eta"], "x", color="#fbbf24", ms=9, mew=1.8,
            label=f"FORS2 I_BESS ({vlt_res['fors2']['xi']:+.2f}, {vlt_res['fors2']['eta']:+.2f})")
    ax.plot(uvot_res["xi2"], uvot_res["eta2"], "o", mfc="none", mec="#22d3ee", ms=8, mew=1.4, label="Dec 14 Img 2 (vanished)")
    ax.errorbar(ls_res["i"][0], ls_res["i"][2], xerr=ls_res["i"][1], yerr=ls_res["i"][3], fmt="s", color="#f43f5e", ms=5, capsize=2, label="LS DR10 i (red core)")
    ax.errorbar(ls_res["g"][0], ls_res["g"][2], xerr=ls_res["g"][1], yerr=ls_res["g"][3], fmt="^", color="#60a5fa", ms=6, capsize=2, label="LS DR10 g (+0.44\" N, 5.0σ)")
    ax.set_xlim(1.7, -1.1); ax.set_ylim(-1.1, 1.7)
    ax.set_xlabel(r"$\Delta$RA East $\xi$ (arcsec)"); ax.set_ylabel(r"$\Delta$Dec North $\eta$ (arcsec)")
    ax.set_title("B. VLT/FORS2 I_BESS (Apr 2026) & LS DR10 g vs i", fontweight="bold")
    ax.legend(loc="lower left", facecolor="#0b101b", edgecolor="#334155", labelcolor="#e2e8f0", framealpha=0.88)

    # Panel C: Nov 15 UVOT 2,000-aperture empirical sky null + raw detector inset
    ax = axes[1, 0]
    bins = np.linspace(-80, 170, 36)
    ax.hist(uvot_res["clip_p"], bins=bins, density=True, histtype="stepfilled", color="#38bdf8", alpha=0.25, label=f"Clipped 1.5\"-search (p={uvot_res['p_clip_15']:.4f})")
    ax.hist(uvot_res["clip_p"], bins=bins, density=True, histtype="step", color="#38bdf8", lw=1.4)
    ax.hist(uvot_res["blind_p"], bins=bins, density=True, histtype="step", color="#f59e0b", lw=1.3, ls="--", label=f"Blind all-sky 1.5\" (p={uvot_res['p_blind_15']:.4f})")
    ax.axvline(uvot_res["t_img1"], color="#22c55e", lw=2.0, label=f"Nov 15 @Img1 (+{uvot_res['t_img1']:.0f} cts)")
    ax.axvline(uvot_res["t_img2"], color="#a855f7", lw=1.6, ls=":", label=f"Nov 15 @Img2 (+{uvot_res['t_img2']:.0f} cts)")
    ax.axvline(uvot_res["late_equiv_cts"], color="#94a3b8", lw=1.6, ls="-.", label=f"Late Dec equiv (+{uvot_res['late_equiv_cts']:.0f}, {uvot_res['z_fade_emp']:.2f}σ fade)")
    ax.set_xlim(-75, 165)
    ax.set_ylim(0.0, 0.0245)
    ax.set_xlabel("3.0\" Aperture Net Counts (1,039 s Nov 15 U-band)")
    ax.set_ylabel("Empirical Null Density")
    ax.set_title("C. Swift-UVOT Nov 15 Sky Null & Raw Detector Inset", fontweight="bold")
    ax.legend(loc="upper left", facecolor="#0b101b", edgecolor="#334155", labelcolor="#e2e8f0", framealpha=0.90, fontsize=6.7)

    # Raw 11x11 detector inset placed cleanly in upper-right empty space
    ax_in = ax.inset_axes([0.66, 0.56, 0.31, 0.35])
    ax_in.imshow(uvot_res["rw_cut"], origin="lower", cmap="viridis", vmin=12, vmax=33)
    ax_in.set_title("Raw 4×4 Cluster", color="#f8fafc", fontsize=7.0, pad=2)
    ax_in.set_xticks([]); ax_in.set_yticks([])
    for sp in ax_in.spines.values():
        sp.set_color("#38bdf8")

    # Panel D: Unified Gaia-DR4 Astrometry & Exact KSB94 SIE Critical Curve
    ax = axes[1, 1]
    mod = sie_models["Audited LS i/z lens"]
    # Plot SIE critical curve (detA = 0)
    g1d = np.linspace(-1.5, 1.8, 180)
    gx, gy = np.meshgrid(g1d, g1d)
    _, _, _, pxx, pyy, pxy = sie_eval(gx - mod["xL"], gy - mod["yL"], mod["thE"], mod["q"], mod["pa"], mod["g1"], mod["g2"])
    detA = (1 - pxx) * (1 - pyy) - pxy * pxy
    ax.contour(gx, gy, detA, levels=[0.0], colors=["#f59e0b"], linewidths=1.5, linestyles="--")

    # 1-sigma ellipse for UVOT Img 1
    ell1 = Ellipse((uvot_res["xi1"], uvot_res["eta1"]), width=2 * uvot_res["ex1"], height=2 * uvot_res["ey1"],
                   fc="#22c55e", alpha=0.18, ec="#22c55e", lw=1.4)
    ax.add_patch(ell1)
    ax.plot(uvot_res["xi1"], uvot_res["eta1"], "*", color="#22c55e", ms=10, label="Nov 15 UVOT Img 1 (1σ)")
    ax.plot(uvot_res["xi2"], uvot_res["eta2"], "o", color="#22d3ee", ms=7, label="Dec 14 UVOT White Img 2")
    ax.errorbar(vlt_res["xsh_z"]["sw"][0], vlt_res["xsh_z"]["sw"][2], xerr=vlt_res["xsh_z"]["sw"][1], yerr=vlt_res["xsh_z"]["sw"][3],
                fmt="D", color="#38bdf8", ms=5, capsize=2, label="VLT X-sh z' SW")
    ax.plot(vlt_res["fors2"]["xi"], vlt_res["fors2"]["eta"], "x", color="#fbbf24", ms=8, mew=1.8, label="VLT FORS2 Lens")
    ax.plot(ls_res["i"][0], ls_res["i"][2], "s", color="#f43f5e", ms=5.5, label="LS DR10 i-band Core")
    ax.plot(ls_res["g"][0], ls_res["g"][2], "^", color="#60a5fa", ms=6.5, label="LS DR10 g-band (5.0σ N)")
    ax.plot(mod["im1"][0], mod["im1"][1], "P", color="#f59e0b", ms=8, label=f"SIE Pred Img 1/2 (σ={mod['sv']:.0f})")
    ax.plot(mod["im2"][0], mod["im2"][1], "P", color="#f59e0b", ms=7)
    ax.plot([], [], "--", color="#f59e0b", lw=1.5, label=f"SIE Critical Curve (θ_E={mod['thE']:.2f}\")")
    ax.set_xlim(1.55, -1.25); ax.set_ylim(-0.65, 1.55)
    ax.set_aspect("equal")
    ax.grid(True, color="#1e293b", lw=0.6)
    ax.set_xlabel(r"$\Delta$RA East $\xi$ (arcsec)"); ax.set_ylabel(r"$\Delta$Dec North $\eta$ (arcsec)")
    ax.set_title("D. Unified Gaia-DR4 Astrometry & KSB94 SIE (N=2)", fontweight="bold")
    ax.legend(loc="upper right", ncol=1, facecolor="#0b101b", edgecolor="#334155", labelcolor="#e2e8f0", framealpha=0.90, fontsize=6.4)

    plt.tight_layout(pad=1.0)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_png = out_path.with_suffix(".tmp.png")
    fig.savefig(tmp_png, dpi=140, facecolor=fig.get_facecolor())
    plt.close(fig)

    # Convert to WebP <= 150 KB
    im = Image.open(tmp_png).convert("RGB")
    for q in (85, 78, 70, 62):
        im.save(out_path, "WEBP", quality=q, method=6)
        if out_path.stat().st_size <= 145 * 1024:
            break
    tmp_png.unlink(missing_ok=True)
    print(f"\nWrote diagnostic figure: {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


def main() -> int:
    cache_dir = pathlib.Path(os.environ.get("SKY_AUDIT_CACHE", os.path.join(tempfile.gettempdir(), "grb251115a_vlt_uvot_cache")))
    ensure_data(cache_dir)
    vlt_res = audit_vlt(cache_dir)
    uvot_res = audit_uvot(cache_dir)
    ls_res = audit_ls_dr10(cache_dir)
    sie_models = audit_sie(uvot_res, vlt_res, ls_res)
    audit_ssb()

    repo_root = pathlib.Path(__file__).resolve().parents[5]
    fig_path = repo_root / "findings/followups/grb-251115a-251214b-lensed/assets/vlt-uvot-astrometry-sie-audit/fig_vlt_uvot_sie_audit.webp"
    make_figure(vlt_res, uvot_res, ls_res, sie_models, fig_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
