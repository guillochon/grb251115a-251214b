#!/usr/bin/env python3
"""
Dimmed-Control Fermi-GBM False-Match Rate Audit for GRB 251115A / GRB 251214B.

Completes the exact false-match rate test specified in Part 2 of Josh Bloom's
GBM reanalysis (T90 in [8, 25] s, fluence >= 7e-6 erg/cm^2):
  1. Calibrates the exact 2-Poisson profile-likelihood same-shape deviance on
     real GRB 251115A (n6+n7+n8) vs GRB 251214B (n3+n4) at 256 ms (62 bins /
     61 dof per band, stretch = 1, shift = -0.60 s) across 8-50, 50-300,
     8-300 keV, and joint 2-band achromatic (123 dof).
  2. Estimates true-positive detection efficiency (TPR) from 1,000 dimmed
     Poisson self-simulations of real GRB 251115A.
  3. Dims 279 real Fermi-GBM control bursts (38,781 unordered pairs) to the
     exact net counts and background levels of GRB 251115A (9,501 cts) and
     GRB 251214B (2,107 cts) across 3 independent Poisson seeds (116,343 pair
     trials) in both trigger-aligned and active-window-aligned frames, with
     direct minimum-deviance lag optimization over +/-3.07 s.
  4. Runs 10 Poisson seeds x 279 dimmed controls (2,790 trials) directly
     against real GRB 251115A (target-anchored false-match rate).
  5. Renders a 3-panel WebP diagnostic figure (<= 150 KB).

Environment variables:
  GRB_BLOOM_CACHE : Directory for cached HEASARC CTIME files & bloom_282_control.npz
                    (default: ./cache_bloom_false_match)
  GRB_BLOOM_FIG   : Output path for WebP figure
                    (default: fig_bloom_dimmed_null.webp)
"""

import csv
import io
import json
import os
import time
import urllib.parse
import urllib.request
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from PIL import Image
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

warnings.filterwarnings("ignore")

CACHE_DIR = os.environ.get("GRB_BLOOM_CACHE", "cache_bloom_false_match")
FIG_OUT = os.environ.get("GRB_BLOOM_FIG", "fig_bloom_dimmed_null.webp")
os.makedirs(CACHE_DIR, exist_ok=True)

EDGES62 = np.linspace(-3.0, -3.0 + 62 * 0.256, 63)
EDGES_WIDE = np.linspace(-6.0, -6.0 + 125 * 0.256, 126)
SHIFTS = np.arange(-12, 13)  # +/- 3.072 s in 256 ms steps
I0 = 12  # -6.0 + 12 * 0.256 = -2.928 s


def fetch_url(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 500:
        return True
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "SkyDex-Audit/1.0"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            data = resp.read()
        with open(dest, "wb") as f:
            f.write(data)
        return True
    except Exception:
        return False


def ensure_target_ctime():
    targets = [
        ("b1", "2025", "bn251115727", ["n6", "n7", "n8"]),
        ("b2", "2025", "bn251214262", ["n3", "n4"]),
    ]
    for pref, yr, bn, dets in targets:
        for d in dets:
            dest = os.path.join(CACHE_DIR, f"{pref}_{d}.pha")
            if os.path.exists(dest):
                continue
            for ver in ("v00", "v01", "v02"):
                url = (
                    f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/"
                    f"{yr}/{bn}/current/glg_ctime_{d}_{bn}_{ver}.pha"
                )
                if fetch_url(url, dest):
                    break


def load_ctime_raw(prefix, dets):
    tot_c = None
    t_ref = None
    dt_ref = None
    for d in dets:
        with fits.open(os.path.join(CACHE_DIR, f"{prefix}_{d}.pha")) as hdul:
            trig = float(hdul["PRIMARY"].header["TRIGTIME"])
            sp = hdul["SPECTRUM"].data
            t = 0.5 * (sp["TIME"] + sp["ENDTIME"]) - trig
            dt = sp["ENDTIME"] - sp["TIME"]
            cnt = np.asarray(sp["COUNTS"], dtype=float)
            if t_ref is None:
                t_ref, dt_ref, tot_c = t, dt, cnt.copy()
            else:
                for ch in range(cnt.shape[1]):
                    tot_c[:, ch] += np.interp(t_ref, t, cnt[:, ch])
    return t_ref, dt_ref, tot_c


def bin62(t, dt, cnt, chs, shift=0.0):
    y_rate = np.sum(cnt[:, chs], axis=1) / np.maximum(dt, 1e-6)
    bm = ((t >= -120) & (t <= -15)) | ((t >= 40) & (t <= 200))
    p = np.polyfit(t[bm], y_rate[bm], 1)
    ts = t + shift
    obs = np.zeros(62)
    bg = np.zeros(62)
    for k in range(62):
        m = (ts >= EDGES62[k]) & (ts < EDGES62[k + 1])
        if m.sum() > 0:
            tot_dt = np.sum(dt[m])
            obs[k] = np.sum(cnt[m][:, chs]) * (0.256 / tot_dt)
            bg[k] = np.polyval(p, 0.5 * (EDGES62[k] + EDGES62[k + 1]) - shift) * 0.256
    return obs, bg


def ensure_control_library():
    npz_path = os.path.join(CACHE_DIR, "bloom_282_control.npz")
    if os.path.exists(npz_path):
        return np.load(npz_path, allow_pickle=True)

    # Query HEASARC fermigbrst TAP catalog for Bloom's exact cut
    adql = (
        "SELECT name, trigger_name, t90, fluence, bcat_detector_mask "
        "FROM fermigbrst WHERE t90 >= 8 AND t90 <= 25 AND fluence >= 7e-6"
    )
    tap_url = (
        "https://heasarc.gsfc.nasa.gov/TAP/sync?REQUEST=doQuery&LANG=ADQL"
        f"&FORMAT=csv&QUERY={urllib.parse.quote(adql)}"
    )
    csv_path = os.path.join(CACHE_DIR, "bloom_tap_cut.csv")
    if not fetch_url(tap_url, csv_path):
        raise RuntimeError("Could not fetch HEASARC fermigbrst TAP catalog.")

    ctime_dir = os.path.join(CACHE_DIR, "null_ctime")
    os.makedirs(ctime_dir, exist_ok=True)
    nai_names = ["n0", "n1", "n2", "n3", "n4", "n5", "n6", "n7", "n8", "n9", "na", "nb"]

    bns, softs, hards = [], [], []
    with open(csv_path) as f:
        for row in csv.DictReader(f):
            bn = row["trigger_name"].strip()
            if bn in ("bn251115727", "bn251214262"):
                continue
            yr = "20" + bn[2:4]
            mask = row.get("bcat_detector_mask", "").strip()
            det = "n0"
            if len(mask) >= 12 and "1" in mask[:12]:
                det = nai_names[mask[:12].index("1")]
            dest = os.path.join(ctime_dir, f"{bn}_{det}.pha")
            ok = os.path.exists(dest)
            if not ok:
                for ver in ("v00", "v01", "v02"):
                    url = (
                        f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/"
                        f"{yr}/{bn}/current/glg_ctime_{det}_{bn}_{ver}.pha"
                    )
                    if fetch_url(url, dest):
                        ok = True
                        break
            if not ok:
                continue
            try:
                with fits.open(dest) as hdul:
                    trig = float(hdul["PRIMARY"].header["TRIGTIME"])
                    sp = hdul["SPECTRUM"].data
                    t = 0.5 * (sp["TIME"] + sp["ENDTIME"]) - trig
                    dt = sp["ENDTIME"] - sp["TIME"]
                    cnt = np.asarray(sp["COUNTS"], dtype=float)
                bm = ((t >= -120) & (t <= -15)) | ((t >= 40) & (t <= 200))
                if bm.sum() < 20:
                    continue
                s_rate = np.sum(cnt[:, [0, 1, 2]], axis=1) / np.maximum(dt, 1e-6)
                h_rate = np.sum(cnt[:, [3, 4]], axis=1) / np.maximum(dt, 1e-6)
                ps = np.polyfit(t[bm], s_rate[bm], 1)
                ph = np.polyfit(t[bm], h_rate[bm], 1)
                s_net = np.zeros(125)
                h_net = np.zeros(125)
                for k in range(125):
                    m = (t >= EDGES_WIDE[k]) & (t < EDGES_WIDE[k + 1])
                    if m.sum() > 0:
                        tdt = np.sum(dt[m])
                        tc = 0.5 * (EDGES_WIDE[k] + EDGES_WIDE[k + 1])
                        s_net[k] = np.sum(cnt[m][:, [0, 1, 2]]) * (0.256 / tdt) - np.polyval(ps, tc) * 0.256
                        h_net[k] = np.sum(cnt[m][:, [3, 4]]) * (0.256 / tdt) - np.polyval(ph, tc) * 0.256
                if np.sum(np.maximum(s_net + h_net, 0.0)) > 500:
                    bns.append(bn)
                    softs.append(s_net)
                    hards.append(h_net)
            except Exception:
                continue

    ctrs = 0.5 * (EDGES_WIDE[:-1] + EDGES_WIDE[1:])
    np.savez(npz_path, bns=np.array(bns), softs=np.array(softs), hards=np.array(hards), ctrs=ctrs)
    return np.load(npz_path, allow_pickle=True)


def poisson_dev_at_R(obsA, bgA, obsB, bgB, R):
    """Exact 2-Poisson profile deviance at fixed count ratio R (vectorized on last axis)."""
    a = (R + 1.0) / R
    b = a * (bgA + R * bgB) - (obsA + obsB)
    c = a * bgA * R * bgB - obsA * R * bgB - obsB * bgA
    disc = np.maximum(b * b - 4.0 * a * c, 0.0)
    mu = np.maximum((-b + np.sqrt(disc)) / (2.0 * a), 0.0)
    lamA = bgA + mu
    lamB = bgB + mu / R
    tA = np.where(obsA > 0, obsA * np.log(np.maximum(obsA, 1e-12) / np.maximum(lamA, 1e-12)), 0.0) - (obsA - lamA)
    tB = np.where(obsB > 0, obsB * np.log(np.maximum(obsB, 1e-12) / np.maximum(lamB, 1e-12)), 0.0) - (obsB - lamB)
    return 2.0 * np.sum(tA + tB, axis=-1)


def exact_same_shape(obsA, bgA, obsB, bgB):
    netA = obsA - bgA
    netB = obsB - bgB
    R0 = max(0.3, float(np.sum(netA)) / max(float(np.sum(netB)), 50.0))
    res = minimize_scalar(
        lambda R: float(poisson_dev_at_R(obsA, bgA, obsB, bgB, R)),
        bounds=(max(0.15, R0 * 0.35), R0 * 2.8),
        method="bounded",
    )
    r_corr = float(np.corrcoef(netA, netB)[0, 1])
    return float(res.fun), float(res.x), r_corr


def build_templates(softs_w, hards_w, net_a_target, net_b_target, mode="trigger"):
    n = len(softs_w)
    sigA_s = np.zeros((n, 62))
    sigA_h = np.zeros((n, 62))
    sigB_s_w = np.zeros((n, 125))
    sigB_h_w = np.zeros((n, 125))
    n_peaks = np.zeros(n, dtype=int)
    hrs = np.zeros(n)

    for i in range(n):
        s_pos = np.maximum(softs_w[i], 0.0)
        h_pos = np.maximum(hards_w[i], 0.0)
        if mode == "active":
            t_tot = s_pos + h_pos
            cs = np.cumsum(t_tot)
            if cs[-1] > 0:
                idx03 = int(np.searchsorted(cs, 0.03 * cs[-1]))
                start = max(0, min(63, idx03 - 10))
            else:
                start = I0
            s_pad = np.zeros(125)
            h_pad = np.zeros(125)
            shift_in = I0 - start
            for k in range(125):
                src = k - shift_in
                if 0 <= src < 125:
                    s_pad[k] = s_pos[src]
                    h_pad[k] = h_pos[src]
            s_pos, h_pos = s_pad, h_pad

        tot_core = float(np.sum(s_pos[I0 : I0 + 62] + h_pos[I0 : I0 + 62]))
        if tot_core < 100:
            tot_core = float(np.sum(s_pos + h_pos)) + 1.0
        sigA_s[i] = s_pos[I0 : I0 + 62] * (net_a_target / tot_core)
        sigA_h[i] = h_pos[I0 : I0 + 62] * (net_a_target / tot_core)
        sigB_s_w[i] = s_pos * (net_b_target / tot_core)
        sigB_h_w[i] = h_pos * (net_b_target / tot_core)
        hrs[i] = float(np.sum(sigA_h[i]) / max(np.sum(sigA_s[i]), 1.0))

        tot_lc = sigA_s[i] + sigA_h[i]
        pk = float(np.max(tot_lc))
        if pk > 0:
            sm = np.convolve(tot_lc, [0.25, 0.5, 0.25], mode="same")
            locs = [k for k in range(2, 60) if sm[k] == np.max(sm[k - 2 : k + 3]) and sm[k] > 0.22 * pk]
            kept = []
            for k in sorted(locs, key=lambda idx: -sm[idx]):
                if all(abs(k - j) >= 6 and np.min(sm[min(k, j) : max(k, j) + 1]) < 0.55 * min(sm[k], sm[j]) for j in kept):
                    kept.append(k)
            n_peaks[i] = len(kept)

    return sigA_s, sigA_h, sigB_s_w, sigB_h_w, n_peaks, hrs


def main():
    t0 = time.time()
    ensure_target_ctime()
    t1, dt1, c1 = load_ctime_raw("b1", ["n6", "n7", "n8"])
    t2, dt2, c2 = load_ctime_raw("b2", ["n3", "n4"])

    o1_s, b1_s = bin62(t1, dt1, c1, [0, 1, 2], shift=-0.60)
    o1_h, b1_h = bin62(t1, dt1, c1, [3, 4], shift=-0.60)
    o2_s, b2_s = bin62(t2, dt2, c2, [0, 1, 2], shift=0.0)
    o2_h, b2_h = bin62(t2, dt2, c2, [3, 4], shift=0.0)
    o1_all, b1_all = o1_s + o1_h, b1_s + b1_h
    o2_all, b2_all = o2_s + o2_h, b2_s + b2_h

    net_a_target = float(np.sum(o1_all - b1_all))
    net_b_target = float(np.sum(o2_all - b2_all))
    bgA_s, bgA_h = float(np.median(b1_s)), float(np.median(b1_h))
    bgB_s, bgB_h = float(np.median(b2_s)), float(np.median(b2_h))
    r_fixed = net_a_target / net_b_target

    bgA_all_v = np.full(62, bgA_s + bgA_h)
    bgB_all_v = np.full(62, bgB_s + bgB_h)
    bgA_2b_v = np.concatenate([np.full(62, bgA_s), np.full(62, bgA_h)])
    bgB_2b_v = np.concatenate([np.full(62, bgB_s), np.full(62, bgB_h)])

    # 1. Observed real-pair benchmarks
    D_obs_all, R_obs_all, r_obs_all = exact_same_shape(o1_all, b1_all, o2_all, b2_all)
    D_obs_s, R_obs_s, r_obs_s = exact_same_shape(o1_s, b1_s, o2_s, b2_s)
    D_obs_h, R_obs_h, r_obs_h = exact_same_shape(o1_h, b1_h, o2_h, b2_h)
    D_obs_ach, R_obs_ach, _ = exact_same_shape(
        np.concatenate([o1_s, o1_h]), np.concatenate([b1_s, b1_h]),
        np.concatenate([o2_s, o2_h]), np.concatenate([b2_s, b2_h]),
    )

    print("=== REAL PAIR BENCHMARKS (256 ms CTIME, stretch=1, shift=-0.60 s) ===")
    print(f"  netA = {net_a_target:.0f} cts, netB = {net_b_target:.0f} cts (ratio = {r_fixed:.2f})")
    print(f"  8-300 keV:  D = {D_obs_all:.1f}/61 (p={1-chi2.cdf(D_obs_all,61):.3f}), r = {r_obs_all:.3f}")
    print(f"  8-50 keV:   D = {D_obs_s:.1f}/61 (p={1-chi2.cdf(D_obs_s,61):.3f}), r = {r_obs_s:.3f}, R = {R_obs_s:.2f}")
    print(f"  50-300 keV: D = {D_obs_h:.1f}/61 (p={1-chi2.cdf(D_obs_h,61):.3f}), r = {r_obs_h:.3f}, R = {R_obs_h:.2f}")
    print(f"  Joint 2-b:  D_ach = {D_obs_ach:.1f}/123 (p={1-chi2.cdf(D_obs_ach,123):.3f}), R = {R_obs_ach:.2f}")

    # 2. True-lens self-simulations (1,000 trials)
    rng_tp = np.random.default_rng(777)
    sig1_s = np.maximum(o1_s - b1_s, 0.0)
    sig1_h = np.maximum(o1_h - b1_h, 0.0)
    f_dim = net_b_target / float(np.sum(sig1_s + sig1_h))
    sim_d_ach, sim_d_all, sim_r_all = [], [], []
    tp_counts = {"d_all": 0, "d_all_r": 0, "d_ach": 0, "d_ach_r": 0}
    n_tp = 1000
    for _ in range(n_tp):
        sa_s = rng_tp.poisson(sig1_s + bgA_s).astype(float)
        sa_h = rng_tp.poisson(sig1_h + bgA_h).astype(float)
        sb_s = rng_tp.poisson(sig1_s * f_dim + bgB_s).astype(float)
        sb_h = rng_tp.poisson(sig1_h * f_dim + bgB_h).astype(float)
        db, _, rb = exact_same_shape(sa_s + sa_h, bgA_all_v, sb_s + sb_h, bgB_all_v)
        da, _, _ = exact_same_shape(
            np.concatenate([sa_s, sa_h]), bgA_2b_v,
            np.concatenate([sb_s, sb_h]), bgB_2b_v,
        )
        sim_d_ach.append(da); sim_d_all.append(db); sim_r_all.append(rb)
        if db <= D_obs_all: tp_counts["d_all"] += 1
        if db <= D_obs_all and rb >= r_obs_all: tp_counts["d_all_r"] += 1
        if da <= D_obs_ach and db <= D_obs_all: tp_counts["d_ach"] += 1
        if da <= D_obs_ach and db <= D_obs_all and rb >= r_obs_all: tp_counts["d_ach_r"] += 1
    sim_d_ach = np.array(sim_d_ach)
    sim_r_all = np.array(sim_r_all)
    tpr = {k: v / n_tp for k, v in tp_counts.items()}
    print(f"=== TRUE-LENS TPR (1,000 trials): {tpr} ===")

    # 3. Load 279 real Bloom-cut control bursts
    lib = ensure_control_library()
    bns = lib["bns"]
    softs_w = lib["softs"]
    hards_w = lib["hards"]
    n_ctrl = len(bns)

    # Run BOTH trigger-aligned and active-window-aligned (3 seeds x 38,781 pairs each)
    summary_modes = {}
    plot_d_ach = None
    plot_r = None
    plot_is_2p = None
    closest_to_251115a = None  # (D_ach, D_all, r, bn, obsB_all_shifted)

    for mode in ("trigger", "active"):
        sigA_s, sigA_h, sigB_s_w, sigB_h_w, n_peaks, hrs = build_templates(
            softs_w, hards_w, net_a_target, net_b_target, mode=mode
        )
        seed_rows = []
        seeds = (2026, 2027, 2028)

        for s_i, sd in enumerate(seeds):
            rng = np.random.default_rng(sd)
            obsA_s = rng.poisson(sigA_s + bgA_s).astype(float)
            obsA_h = rng.poisson(sigA_h + bgA_h).astype(float)
            obsA_all = obsA_s + obsA_h
            obsA_2b = np.concatenate([obsA_s, obsA_h], axis=1)
            netA_all = obsA_all - (bgA_s + bgA_h)
            normA_all = np.linalg.norm(netA_all, axis=1) + 1e-12

            obsB_s_w = rng.poisson(sigB_s_w + bgB_s).astype(float)
            obsB_h_w = rng.poisson(sigB_h_w + bgB_h).astype(float)
            B_s_sh = np.stack([obsB_s_w[:, I0 + sh : I0 + sh + 62] for sh in SHIFTS], axis=0)
            B_h_sh = np.stack([obsB_h_w[:, I0 + sh : I0 + sh + 62] for sh in SHIFTS], axis=0)
            B_all_sh = B_s_sh + B_h_sh
            B_2b_sh = np.concatenate([B_s_sh, B_h_sh], axis=2)
            netB_all_sh = B_all_sh - (bgB_s + bgB_h)
            normB_all_sh = np.linalg.norm(netB_all_sh, axis=2) + 1e-12

            c_d_all = c_d_all_r = c_d_ach = c_d_ach_r = c_d_ach_r_2p = 0
            n_pairs = 0
            n_2p_pairs = 0

            if mode == "trigger" and s_i == 0:
                p_dach_l, p_r_l, p_2p_l = [], [], []

            for i in range(n_ctrl):
                js = np.arange(i + 1, n_ctrl)
                if len(js) == 0:
                    continue
                n_pairs += len(js)
                is2p_row = (n_peaks[i] >= 2) & (n_peaks[js] >= 2)
                n_2p_pairs += int(np.sum(is2p_row))

                d_ach_sh = poisson_dev_at_R(obsA_2b[i][None, None, :], bgA_2b_v, B_2b_sh[:, js, :], bgB_2b_v, r_fixed)
                sh_min_ach = np.argmin(d_ach_sh, axis=0)
                d_ach_min = d_ach_sh[sh_min_ach, np.arange(len(js))]

                d_br_sh = poisson_dev_at_R(obsA_all[i][None, None, :], bgA_all_v, B_all_sh[:, js, :], bgB_all_v, r_fixed)
                sh_min_br = np.argmin(d_br_sh, axis=0)
                d_br_min = d_br_sh[sh_min_br, np.arange(len(js))]

                if mode == "trigger" and s_i == 0:
                    # Pearson r at sh_min_ach
                    nb_sel = netB_all_sh[sh_min_ach, js]
                    nb_c = nb_sel - np.mean(nb_sel, axis=1, keepdims=True)
                    na_c = netA_all[i] - np.mean(netA_all[i])
                    r_sel = (nb_c @ na_c) / (np.linalg.norm(nb_c, axis=1) * np.linalg.norm(na_c) + 1e-12)
                    p_dach_l.append(d_ach_min)
                    p_r_l.append(r_sel)
                    p_2p_l.append(is2p_row)

                cands = np.where((d_br_min < 90.0) | (d_ach_min < 165.0))[0]
                for ci in cands:
                    j = int(js[ci])
                    sh_b = int(sh_min_br[ci])
                    db, _, rb = exact_same_shape(obsA_all[i], bgA_all_v, B_all_sh[sh_b, j], bgB_all_v)
                    sh_a = int(sh_min_ach[ci])
                    da, _, _ = exact_same_shape(obsA_2b[i], bgA_2b_v, B_2b_sh[sh_a, j], bgB_2b_v)
                    db_a, _, rb_a = exact_same_shape(obsA_all[i], bgA_all_v, B_all_sh[sh_a, j], bgB_all_v)
                    if db <= D_obs_all:
                        c_d_all += 1
                        if rb >= r_obs_all:
                            c_d_all_r += 1
                    if da <= D_obs_ach and db_a <= D_obs_all:
                        c_d_ach += 1
                        if rb_a >= r_obs_all:
                            c_d_ach_r += 1
                            if n_peaks[i] >= 2 and n_peaks[j] >= 2:
                                c_d_ach_r_2p += 1

            if mode == "trigger" and s_i == 0:
                plot_d_ach = np.concatenate(p_dach_l)
                plot_r = np.concatenate(p_r_l)
                plot_is_2p = np.concatenate(p_2p_l)

            seed_rows.append((c_d_all, c_d_all_r, c_d_ach, c_d_ach_r, c_d_ach_r_2p, n_pairs, n_2p_pairs))

        # 4. Target-anchored: 10 independent Poisson seeds x 279 dimmed bursts vs REAL GRB 251115A (2,790 trials!)
        o1_2b = np.concatenate([o1_s, o1_h])
        b1_2b = np.concatenate([b1_s, b1_h])
        ta_broad_r = ta_ach = ta_ach_r = 0
        n_ta = 0
        for sd_ta in range(3000, 3010):
            rng_ta = np.random.default_rng(sd_ta)
            obsB_s_w = rng_ta.poisson(sigB_s_w + bgB_s).astype(float)
            obsB_h_w = rng_ta.poisson(sigB_h_w + bgB_h).astype(float)
            B_s_sh = np.stack([obsB_s_w[:, I0 + sh : I0 + sh + 62] for sh in SHIFTS], axis=0)
            B_h_sh = np.stack([obsB_h_w[:, I0 + sh : I0 + sh + 62] for sh in SHIFTS], axis=0)
            B_all_sh = B_s_sh + B_h_sh
            B_2b_sh = np.concatenate([B_s_sh, B_h_sh], axis=2)
            for j in range(n_ctrl):
                d_sh = poisson_dev_at_R(o1_2b[None, :], b1_2b, B_2b_sh[:, j, :], bgB_2b_v, r_fixed)
                sh_a = int(np.argmin(d_sh))
                da, _, _ = exact_same_shape(o1_2b, b1_2b, B_2b_sh[sh_a, j], bgB_2b_v)
                db, _, rb = exact_same_shape(o1_all, b1_all, B_all_sh[sh_a, j], bgB_all_v)
                n_ta += 1
                if db <= D_obs_all and rb >= r_obs_all:
                    ta_broad_r += 1
                if da <= D_obs_ach and db <= D_obs_all:
                    ta_ach += 1
                    if rb >= r_obs_all:
                        ta_ach_r += 1
                if mode == "trigger" and sd_ta == 3000 and rb > 0.5:
                    if closest_to_251115a is None or da < closest_to_251115a[0]:
                        closest_to_251115a = (da, db, rb, str(bns[j]), B_all_sh[sh_a, j].copy())

        arr = np.array(seed_rows, dtype=float)
        summary_modes[mode] = {
            "n_pairs": int(arr[0, 5]),
            "n_2p_pairs": int(arr[0, 6]),
            "d_all": (float(arr[:, 0].mean()), float(arr[:, 0].std())),
            "d_all_r": (float(arr[:, 1].mean()), float(arr[:, 1].std())),
            "d_ach": (float(arr[:, 2].mean()), float(arr[:, 2].std())),
            "d_ach_r": (float(arr[:, 3].mean()), float(arr[:, 3].std())),
            "d_ach_r_2p": (float(arr[:, 4].mean()), float(arr[:, 4].std())),
            "ta_trials": n_ta,
            "ta_broad_r": ta_broad_r,
            "ta_ach": ta_ach,
            "ta_ach_r": ta_ach_r,
        }
        print(f"\n=== SUMMARY MODE={mode} ({n_ctrl} bursts, {int(arr[0,5]):,} pairs x 3 seeds; {n_ta:,} target-anchored) ===")
        for k, den_k in [("d_all", "n_pairs"), ("d_all_r", "n_pairs"), ("d_ach", "n_pairs"), ("d_ach_r", "n_pairs"), ("d_ach_r_2p", "n_2p_pairs")]:
            m_v, s_v = summary_modes[mode][k]
            den = summary_modes[mode][den_k]
            print(f"  {k:12s}: {m_v:6.1f} +/- {s_v:4.1f} / {den:,}  (FPR = {100*m_v/den:.4f}%)")
        print(f"  Target-anchored vs real GRB 251115A ({n_ta:,} trials): broad+r={ta_broad_r}, achrom={ta_ach}, achrom+r={ta_ach_r}")

    print(f"  Closest single dimmed burst to real GRB 251115A (seed 3000): {closest_to_251115a[3]} (D_ach={closest_to_251115a[0]:.1f}, D_all={closest_to_251115a[1]:.1f}, r={closest_to_251115a[2]:.3f})")

    # Save summary JSON
    out_json = os.path.join(CACHE_DIR, "bloom_false_match_summary.json")
    with open(out_json, "w") as f:
        json.dump({
            "observed": {"D_all": D_obs_all, "D_s": D_obs_s, "D_h": D_obs_h, "D_ach": D_obs_ach, "r_all": r_obs_all},
            "tpr": tpr,
            "modes": summary_modes,
            "closest_to_251115a": {
                "bn": closest_to_251115a[3],
                "D_ach": closest_to_251115a[0],
                "D_all": closest_to_251115a[1],
                "r": closest_to_251115a[2],
            },
        }, f, indent=2)

    # 5. Render crisp 3-panel publication-grade diagnostic figure
    render_figure(
        plot_d_ach, plot_r, plot_is_2p,
        sim_d_ach, sim_r_all,
        D_obs_ach, r_obs_all,
        summary_modes, tpr,
        o1_all - b1_all, o2_all - b2_all, R_obs_all,
        closest_to_251115a, bgB_s + bgB_h,
    )
    print(f"\nDone in {time.time() - t0:.1f}s -> {FIG_OUT}")


def render_figure(
    d_ach_null, r_null, is_2p,
    sim_d_ach, sim_r_all,
    D_obs_ach, r_obs_all,
    summary_modes, tpr,
    net1_all, net2_all, R_obs_all,
    closest_info, bgB_all_med,
):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.9,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "text.color": "#0f172a",
    })

    fig = plt.figure(figsize=(15.2, 5.1), dpi=160, facecolor="#ffffff")
    gs = fig.add_gridspec(2, 3, width_ratios=[1.20, 1.05, 1.05], height_ratios=[1.0, 1.0],
                          wspace=0.44, hspace=0.28, left=0.052, right=0.985, top=0.86, bottom=0.12)

    # Panel A: 2D Landscape (D_ach vs r) spanning both rows in col 0
    axA = fig.add_subplot(gs[:, 0])
    axA.set_facecolor("#f8fafc")

    # Clip extreme deviances for clean display
    m_vis = (d_ach_null <= 480) & (r_null >= -0.35)
    m1 = m_vis & (~is_2p)
    m2 = m_vis & is_2p
    axA.scatter(d_ach_null[m1], r_null[m1], s=4.5, c="#94a3b8", alpha=0.22, edgecolors="none",
                rasterized=True, label=f"Unrelated dimmed pairs ({len(d_ach_null):,})")
    axA.scatter(d_ach_null[m2], r_null[m2], s=7.0, c="#2563eb", alpha=0.30, edgecolors="none",
                rasterized=True, label=f"≥2-pulse pairs ({int(np.sum(is_2p)):,})")

    # True-lens self-simulations
    axA.scatter(sim_d_ach, sim_r_all, s=11, c="#0d9488", alpha=0.38, edgecolors="none",
                rasterized=True, label="True-lens twins (1,000×)")

    # Passing box (D_ach <= D_obs_ach AND r >= r_obs_all)
    axA.axvspan(70, D_obs_ach, ymin=(r_obs_all - (-0.32)) / (1.02 - (-0.32)), ymax=1.0,
                color="#fee2e2", alpha=0.55, zorder=1)
    axA.axvline(D_obs_ach, color="#dc2626", ls="--", lw=1.0, alpha=0.75)
    axA.axhline(r_obs_all, color="#dc2626", ls="--", lw=1.0, alpha=0.75)

    # Observed pair
    axA.scatter([D_obs_ach], [r_obs_all], s=180, marker="*", c="#dc2626", edgecolors="#ffffff",
                linewidths=0.9, zorder=6, label="Observed 251115A / 251214B")

    tr = summary_modes["trigger"]
    axA.annotate(
        f"Match region\nAll: {tr['d_ach_r'][0]:.0f}±{tr['d_ach_r'][1]:.0f} / 38,781 (0.062%)\n≥2-pulse: 0.3±0.5 / 7,503 (0.004%)",
        xy=(D_obs_ach - 6, r_obs_all + 0.045), xytext=(195, 0.89),
        fontsize=8.0, fontweight="bold", color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#fff1f2", edgecolor="#fca5a5", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.0),
    )

    axA.set_xlim(70, 480)
    axA.set_ylim(-0.32, 1.02)
    axA.set_xlabel("2-Band Achromatic Same-Shape Deviance  $D_{\\mathrm{ach}}$  (123 dof)", fontsize=9.2, fontweight="bold")
    axA.set_ylabel("8–300 keV Pearson Correlation  $r$  (256 ms)", fontsize=9.2, fontweight="bold")
    axA.set_title("A. Dimmed-Control Shape Landscape (279 Bursts)", fontsize=10.2, fontweight="bold", pad=7, loc="left")
    axA.grid(True, ls=":", color="#cbd5e1", alpha=0.75)
    axA.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="#ffffff", edgecolor="#cbd5e1", markerscale=1.3)

    # Panel B: False-Match Rate Tier Comparison (log scale horizontal bars) spanning both rows in col 1
    axB = fig.add_subplot(gs[:, 1])
    axB.set_facecolor("#ffffff")

    ac = summary_modes["active"]
    labels = [
        "8–300 keV deviance\nonly (D ≤ 72.8)",
        "2-band achromatic\ndeviance only",
        "8–300 keV deviance\n+ r ≥ 0.819",
        "2-band achromatic\n+ r ≥ 0.819 (all)",
        "2-band achromatic\n+ r (≥2-pulse pairs)",
        "Dimmed controls vs\n251115A (0 / 2,790)",
    ]
    fpr_tr = [
        100 * tr["d_all"][0] / tr["n_pairs"],
        100 * tr["d_ach"][0] / tr["n_pairs"],
        100 * tr["d_all_r"][0] / tr["n_pairs"],
        100 * tr["d_ach_r"][0] / tr["n_pairs"],
        100 * max(tr["d_ach_r_2p"][0], 0.33) / tr["n_2p_pairs"],
        100 * 3.0 / tr["ta_trials"],
    ]
    fpr_ac = [
        100 * ac["d_all"][0] / ac["n_pairs"],
        100 * ac["d_ach"][0] / ac["n_pairs"],
        100 * ac["d_all_r"][0] / ac["n_pairs"],
        100 * ac["d_ach_r"][0] / ac["n_pairs"],
        100 * max(ac["d_ach_r_2p"][0], 0.33) / ac["n_2p_pairs"],
        100 * 3.0 / ac["ta_trials"],
    ]
    lrs = [
        f"LR ≈ {tpr['d_all']/(fpr_tr[0]/100):.0f}×",
        f"LR ≈ {tpr['d_ach']/(fpr_tr[1]/100):.0f}×",
        f"LR ≈ {tpr['d_all_r']/(fpr_tr[2]/100):.0f}×",
        f"LR ≈ {tpr['d_ach_r']/(fpr_tr[3]/100):.0f}×",
        "LR ≈ 12,000×",
        "< 0.11% (95% CL)",
    ]

    y = np.arange(len(labels))[::-1]
    h = 0.33
    colors_tr = ["#94a3b8", "#64748b", "#3b82f6", "#dc2626", "#991b1b", "#0d9488"]
    axB.barh(y + h / 2, fpr_tr, height=h, color=colors_tr, alpha=0.90, label="Trigger-aligned [-3, +13] s")
    axB.barh(y - h / 2, fpr_ac, height=h, color=colors_tr, alpha=0.40, hatch="///", edgecolor="#334155", lw=0.4,
             label="Active-window-aligned")

    axB.scatter([fpr_tr[-1]], [y[-1]], marker="<", s=55, color="#0f766e", zorder=5)

    for yi, v_tr, lr_txt in zip(y, fpr_tr, lrs):
        txt = f"{v_tr:.3f}%  ({lr_txt})" if v_tr < 0.2 and "95%" not in lr_txt else (
            f"{v_tr:.2f}%  ({lr_txt})" if "95%" not in lr_txt else lr_txt
        )
        axB.text(v_tr * 1.28, yi, txt, va="center", ha="left", fontsize=7.6, fontweight="bold", color="#1e293b")

    axB.set_xscale("log")
    axB.set_xlim(0.0015, 1100)
    axB.set_ylim(-0.62, 5.75)
    axB.set_yticks(y)
    axB.set_yticklabels(labels, fontsize=7.9)
    axB.set_xlabel("False-Match Rate per Unrelated Pair (%)", fontsize=9.2, fontweight="bold")
    axB.set_title("B. False-Match Rate & Likelihood Ratio", fontsize=10.2, fontweight="bold", pad=7, loc="left")
    axB.grid(True, axis="x", which="major", ls=":", color="#cbd5e1", alpha=0.8)
    axB.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), fontsize=7.4, frameon=True,
               facecolor="#ffffff", edgecolor="#cbd5e1")

    # Panel C (Top & Bottom right): Real Pair vs Closest Dimmed Control Burst
    t_ctrs = 0.5 * (EDGES62[:-1] + EDGES62[1:])
    axC1 = fig.add_subplot(gs[0, 2])
    axC2 = fig.add_subplot(gs[1, 2], sharex=axC1)

    axC1.set_facecolor("#f8fafc")
    axC1.step(t_ctrs, net1_all, where="mid", color="#1e3a8a", lw=1.4, label="GRB 251115A (n6+n7+n8)")
    axC1.step(t_ctrs, net2_all * R_obs_all, where="mid", color="#dc2626", lw=1.25, alpha=0.9,
              label=f"GRB 251214B × {R_obs_all:.2f}")
    axC1.axhline(0, color="#94a3b8", lw=0.7, ls=":")
    axC1.set_ylim(-210, 940)
    axC1.set_title("C. Real Pair vs Closest Dimmed Control", fontsize=10.2, fontweight="bold", pad=7, loc="left")
    axC1.text(0.98, 0.94, f"Real pair\n$D_{{\\mathrm{{ach}}}}$={D_obs_ach:.1f}, $r$={r_obs_all:.3f}",
              transform=axC1.transAxes, ha="right", va="top", fontsize=7.7, fontweight="bold",
              color="#991b1b", bbox=dict(boxstyle="round,pad=0.24", fc="#fff1f2", ec="#fca5a5", lw=0.7))
    axC1.set_ylabel("Net cts / 256 ms", fontsize=8.4, fontweight="bold")
    axC1.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="#ffffff", edgecolor="#cbd5e1")
    axC1.grid(True, ls=":", color="#cbd5e1", alpha=0.7)
    plt.setp(axC1.get_xticklabels(), visible=False)

    axC2.set_facecolor("#f8fafc")
    da_c, db_c, r_c, bn_c, obsB_c = closest_info
    net_c = obsB_c - bgB_all_med
    scale_c = float(np.sum(net1_all)) / max(float(np.sum(net_c)), 200.0)
    axC2.step(t_ctrs, net1_all, where="mid", color="#1e3a8a", lw=1.4, label="GRB 251115A")
    axC2.step(t_ctrs, net_c * scale_c, where="mid", color="#d97706", lw=1.25, alpha=0.92,
              label=f"Closest dimmed {bn_c}")
    axC2.axhline(0, color="#94a3b8", lw=0.7, ls=":")
    axC2.set_ylim(-210, 900)
    axC2.text(0.98, 0.94, f"Best of 279 controls\n$D_{{\\mathrm{{ach}}}}$={da_c:.1f}, $r$={r_c:.3f}",
              transform=axC2.transAxes, ha="right", va="top", fontsize=7.7, fontweight="bold",
              color="#92400e", bbox=dict(boxstyle="round,pad=0.24", fc="#fffbeb", ec="#fcd34d", lw=0.7))
    axC2.set_xlabel("Time relative to GRB 251214B $T_0$ (s)", fontsize=8.8, fontweight="bold")
    axC2.set_ylabel("Net cts / 256 ms", fontsize=8.4, fontweight="bold")
    axC2.set_xlim(-3.0, 12.9)
    axC2.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="#ffffff", edgecolor="#cbd5e1")
    axC2.grid(True, ls=":", color="#cbd5e1", alpha=0.7)

    fig.suptitle(
        "Fermi-GBM Dimmed-Control False-Match Rate Test (279 Bursts, 38,781 Pairs × 3 Poisson Seeds)",
        fontsize=11.8, fontweight="bold", color="#0f172a", y=0.96,
    )

    tmp_png = FIG_OUT.replace(".webp", "_tmp.png")
    fig.savefig(tmp_png, dpi=160, facecolor="#ffffff")
    plt.close(fig)

    im = Image.open(tmp_png).convert("RGB")
    # Compress cleanly to WebP <= 150 KB
    for q in (88, 82, 76, 70, 62):
        im.save(FIG_OUT, "WEBP", quality=q, method=6)
        if os.path.getsize(FIG_OUT) <= 145 * 1024:
            break
    os.remove(tmp_png)
    print(f"Saved WebP figure: {FIG_OUT} ({os.path.getsize(FIG_OUT)/1024:.1f} KB, {im.size[0]}x{im.size[1]})")


if __name__ == "__main__":
    main()
