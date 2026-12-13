#!/usr/bin/env python3
"""
Independent 37,128-pair real NASA Fermi-GBM waveform null and raw CSPEC
achromaticity audit for GRB 251115A / GRB 251214B (grb-251115a-251214b-lensed).

Directly queries NASA HEASARC Xamin TAP (`fermigbrst`), downloads raw CTIME
files for the top 300 brightest long GRBs (T90 in [6, 25] s, fluence >= 2.5e-6),
and independently verifies:
  1. Raw CSPEC face-on n4/n8 achromaticity across 7 bands (8-320 keV).
  2. Direct correlation of GRB 251115A vs all ~273 real unrelated bright GRBs.
  3. Brute-force all-pairs empirical null (~37,128 real unrelated pairs), both
     unrestricted (including smooth single-pulse FREDs) and restricted to
     multi-pulse/bimodal bursts.

Requires: astropy, numpy, scipy
Run: uv run --with astropy --with numpy --with scipy python3 findings/followups/grb-251115a-251214b-lensed/code/independent-gbm-37k-null-and-cspec-audit/verify_37k_null_and_cspec.py
"""
from __future__ import annotations

import io
import math
import os
import sys
import tempfile
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
from astropy.io import fits
from astropy.io.votable import parse_single_table
from scipy.stats import chi2

NAI_NAMES = ["n0", "n1", "n2", "n3", "n4", "n5", "n6", "n7", "n8", "n9", "na", "nb"]


def fetch_cached(url: str, dest: str) -> str:
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "skydex-null-audit/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp, open(dest, "wb") as fh:
        fh.write(resp.read())
    return dest


def cspec_band_counts(path: str, bands: list[tuple[int, int]], t_lo: float, t_hi: float) -> list[tuple[float, float]]:
    with fits.open(path) as hdul:
        trig = float(hdul[0].header["TRIGTIME"])
        eb = hdul["EBOUNDS"].data
        e_mid = 0.5 * (eb["E_MIN"] + eb["E_MAX"])
        sp = hdul["SPECTRUM"].data
        tm = 0.5 * (sp["TIME"] + sp["ENDTIME"]) - trig
        dt = sp["ENDTIME"] - sp["TIME"]
        cts = sp["COUNTS"].astype(float)
        m_sig = (tm >= t_lo) & (tm <= t_hi)
        m_bg = ((tm >= -40) & (tm <= -5)) | ((tm >= 25) & (tm <= 60))
        t_sig, t_bg = float(dt[m_sig].sum()), float(dt[m_bg].sum())
        out = []
        for elo, ehi in bands:
            ch = (e_mid >= elo) & (e_mid < ehi)
            s_tot = float(cts[m_sig][:, ch].sum())
            b_tot = float(cts[m_bg][:, ch].sum())
            net = s_tot - b_tot * (t_sig / t_bg)
            err = math.sqrt(max(s_tot, 1.0) + b_tot * (t_sig / t_bg) ** 2)
            out.append((net, err))
        return out


def rebin_fast(t: np.ndarray, y: np.ndarray, g: np.ndarray) -> np.ndarray:
    bw = g[1] - g[0]
    idx = np.floor((t - (g[0] - bw / 2)) / bw).astype(int)
    out = np.zeros(len(g))
    cnt = np.zeros(len(g))
    ok = (idx >= 0) & (idx < len(g))
    np.add.at(out, idx[ok], y[ok])
    np.add.at(cnt, idx[ok], 1)
    return np.where(cnt > 0, out / np.maximum(cnt, 1), 0.0)


def load_burst_ctime(paths: list[str]) -> tuple[np.ndarray, np.ndarray, float] | None:
    t_ref = tot_all = tot_soft = tot_hard = None
    for p in paths:
        with fits.open(p) as hdul:
            trig = float(hdul[0].header["TRIGTIME"])
            sp = hdul["SPECTRUM"].data
            t0 = sp["TIME"] - trig
            dt = sp["ENDTIME"] - sp["TIME"]
            m = (t0 > -25) & (t0 < 40) & (dt < 0.1)
            if m.sum() < 200:
                continue
            tm = 0.5 * (sp["TIME"][m] + sp["ENDTIME"][m]) - trig
            c_all = sp["COUNTS"][m, 1:5].sum(axis=1) / dt[m]
            c_soft = sp["COUNTS"][m, 1:3].sum(axis=1) / dt[m]
            c_hard = sp["COUNTS"][m, 3:5].sum(axis=1) / dt[m]
            if t_ref is None:
                t_ref = tm
                tot_all, tot_soft, tot_hard = c_all.copy(), c_soft.copy(), c_hard.copy()
            else:
                tot_all += np.interp(t_ref, tm, c_all)
                tot_soft += np.interp(t_ref, tm, c_soft)
                tot_hard += np.interp(t_ref, tm, c_hard)
    if t_ref is None:
        return None
    bg = ((t_ref > -20) & (t_ref < -4)) | ((t_ref > 26) & (t_ref < 38))
    if bg.sum() < 20:
        return None
    y_all = tot_all - np.polyval(np.polyfit(t_ref[bg], tot_all[bg], 1), t_ref)
    y_soft = tot_soft - np.polyval(np.polyfit(t_ref[bg], tot_soft[bg], 1), t_ref)
    y_hard = tot_hard - np.polyval(np.polyfit(t_ref[bg], tot_hard[bg], 1), t_ref)
    g256 = np.arange(-1.5, 12.5, 0.256)
    g64 = np.arange(-1.5, 12.5, 0.064)
    lc256 = rebin_fast(t_ref, y_all, g256)
    lc64 = rebin_fast(t_ref, y_all, g64)
    ms = (t_ref >= -0.5) & (t_ref <= 12.0)
    s_sum = float(y_soft[ms].sum())
    if lc256.max() <= 0 or lc256.std() <= 0 or s_sum <= 0:
        return None
    return lc256, lc64, float(y_hard[ms].sum() / s_sum)


def is_bimodal(y: np.ndarray) -> bool:
    ym = float(y.max())
    if ym <= 0:
        return False
    yn = y / ym
    high = np.where(yn >= 0.35)[0]
    for a in high:
        for b in high:
            if b - a >= 6 and yn[a + 1 : b].min() <= 0.20:
                return True
    return False


def znorm(x: np.ndarray) -> np.ndarray:
    sd = x.std(axis=1, keepdims=True)
    return (x - x.mean(axis=1, keepdims=True)) / np.where(sd > 0, sd, 1.0)


def shift_arr(x: np.ndarray, k: int) -> np.ndarray:
    out = np.zeros_like(x)
    if k == 0:
        return x.copy()
    if k > 0:
        out[:, k:] = x[:, :-k]
    else:
        out[:, :k] = x[:, -k:]
    return out


def main() -> int:
    cache_dir = os.environ.get("SKYDEX_AUDIT_CACHE") or os.path.join(
        tempfile.gettempdir(), "skydex_grb251115a_37k_null"
    )
    null_dir = os.path.join(cache_dir, "null_ctime")
    os.makedirs(null_dir, exist_ok=True)

    # 1. Raw CSPEC face-on n4/n8 achromaticity
    c1 = fetch_cached(
        "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251115139/current/glg_cspec_n8_bn251115139_v00.pha",
        os.path.join(cache_dir, "cspec_b1_n8.pha"),
    )
    c2 = fetch_cached(
        "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251214377/current/glg_cspec_n4_bn251214377_v00.pha",
        os.path.join(cache_dir, "cspec_b2_n4.pha"),
    )
    bands_7 = [(8, 15), (15, 25), (25, 40), (40, 65), (65, 110), (110, 180), (180, 320)]
    b1_c = cspec_band_counts(c1, bands_7, -0.5, 10.5)
    b2_c = cspec_band_counts(c2, bands_7, -1.2, 9.8)
    rats = np.array([n2 / n1 for (n1, _), (n2, _) in zip(b1_c, b2_c)])
    rerrs = np.array([abs(n2 / n1) * math.hypot(e1 / n1, e2 / n2) for (n1, e1), (n2, e2) in zip(b1_c, b2_c)])
    w = 1.0 / (rerrs**2)
    mean_r = float(np.sum(w * rats) / np.sum(w))
    chi2_v = float(np.sum(((rats - mean_r) / rerrs) ** 2))
    print(f"[CSPEC n4/n8 8-320 keV] F2/F1 = {mean_r:.4f}, chi2/dof = {chi2_v:.2f}/6 (p = {chi2.sf(chi2_v, 6):.3f})")

    # 2. Target GRB 251115A CTIME
    base1 = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251115139/current/"
    t_paths = [fetch_cached(base1 + f"glg_ctime_{d}_bn251115139_v00.pha", os.path.join(cache_dir, f"b1_{d}.pha")) for d in ("n6", "n7", "n8")]
    t_res = load_burst_ctime(t_paths)
    assert t_res is not None
    t256, _, t_hr = t_res

    # 3. Query HEASARC fermigbrst for top 300 bright long GRBs
    q = urllib.parse.quote(
        "SELECT trigger_name, t90, fluence, bcat_detector_mask "
        "FROM fermigbrst WHERE t90 >= 6 AND t90 <= 25 AND fluence >= 2.5e-6 ORDER BY fluence DESC"
    )
    raw = urllib.request.urlopen(
        urllib.request.Request(f"https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?REQUEST=doQuery&LANG=ADQL&QUERY={q}", headers={"User-Agent": "skydex-null-audit/1.0"}),
        timeout=30,
    ).read()
    tab = parse_single_table(io.BytesIO(raw)).to_table()
    sample = [r for r in tab if str(r["trigger_name"]).strip() not in ("bn251115139", "bn251214377")][:300]

    def worker(row):
        tname = str(row["trigger_name"]).strip()
        mask = str(row["bcat_detector_mask"]).strip()
        yr = "20" + tname[2:4]
        dets = [NAI_NAMES[i] for i in range(min(12, len(mask))) if mask[i] == "1"][:3]
        if not dets:
            return None
        base = f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/{yr}/{tname}/current/"
        paths = []
        for d in dets:
            for ver in ("v00", "v01"):
                fn = f"glg_ctime_{d}_{tname}_{ver}.pha"
                try:
                    paths.append(fetch_cached(base + fn, os.path.join(null_dir, fn)))
                    break
                except Exception:
                    continue
        if not paths:
            return None
        loaded = load_burst_ctime(paths)
        return (tname, *loaded) if loaded else None

    loaded_list = []
    with ThreadPoolExecutor(max_workers=20) as ex:
        for fut in as_completed([ex.submit(worker, r) for r in sample]):
            res = fut.result()
            if res is not None:
                loaded_list.append(res)

    loaded_list.sort(key=lambda x: x[0])
    n = len(loaded_list)
    lc256 = np.stack([x[1] for x in loaded_list])
    hrs = np.array([x[3] for x in loaded_list])
    m256 = lc256.shape[1]

    t256_z = (t256 - t256.mean()) / t256.std()
    best_vs_t = np.full(n, -2.0)
    for k in range(-16, 17):
        best_vs_t = np.maximum(best_vs_t, (znorm(shift_arr(lc256, k)) @ t256_z) / m256)
    print(f"[vs GRB 251115A] N={n}, max r256={best_vs_t.max():.4f}, >=0.8154: {(best_vs_t >= 0.8154).sum()}/{n}, >=0.9372: {(best_vs_t >= 0.9372).sum()}/{n}")

    xz = znorm(lc256)
    rmat = np.full((n, n), -2.0, dtype=np.float32)
    for k in range(-16, 17):
        rmat = np.maximum(rmat, (xz @ znorm(shift_arr(lc256, k)).T) / m256)
    iu, ju = np.triu_indices(n, k=1)
    rsym = np.maximum(rmat[iu, ju], rmat[ju, iu])
    bi = np.array([is_bimodal(lc256[i]) for i in range(n)])
    both_bi = bi[iu] & bi[ju]
    n_pairs = len(rsym)
    print(f"[All {n_pairs:,} pairs] r256>=0.9662: {(rsym >= 0.9662).sum()}/{n_pairs:,}; bimodal-bimodal r256>=0.9372: {((rsym >= 0.9372) & both_bi).sum()}/{both_bi.sum():,} (max={rsym[both_bi].max():.4f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
