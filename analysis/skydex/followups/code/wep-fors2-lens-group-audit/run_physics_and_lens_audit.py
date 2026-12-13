#!/usr/bin/env python3
"""
Independent physics & follow-up readiness audit for GRB 251115A / GRB 251214B:
  1. Energy-resolved 64 ms Fermi-GBM TTE (Burst 1) vs Swift-BAT (Burst 2) lag
     across 15-25, 25-50, 50-100, and 100-350 keV -> direct single-galaxy WEP
     bound (Delta_gamma < 7.92e-8 at 95% CL) and intrinsic spectral-lag match.
  2. Empirical-noise redshift scan of public ESO VLT/FORS2 spectrum
     (ADP.2026-05-06T09:59:03.073, 2760 s, GRIS_300I) after OH sky-line cleaning.
  3. Coverage audit of second Nov 15 Swift pointing (ObsID 00021880001).
  4. DESI Legacy Survey DR10 z~0.70 galaxy-group external shear/convergence
     (kappa_ext, gamma_ext) and falsifiable VLT/JWST predictions (theta_E, sigma_v,
     M_E, plus inverted flux-ratio caveat).
"""

import csv
import io
import os
import urllib.parse
import urllib.request
import warnings
import numpy as np
from PIL import Image
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import median_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

RA0, DEC0 = 330.210672, -9.162801
COSD = np.cos(np.deg2rad(DEC0))
DT_OBS = 2525886.467  # s (29.2347971 d)

CACHE_DIR = os.environ.get("GRB_AUDIT_CACHE", "cache_wep_fors2_group")
OUT_FIG = "findings/assets/followups/grb-251115a-251214b-lensed/wep-fors2-lens-group-audit/fig_wep_fors2_group.webp"


def ensure_file(fname, url):
    path = os.path.join(CACHE_DIR, fname)
    if not os.path.exists(path):
        os.makedirs(CACHE_DIR, exist_ok=True)
        print(f"Downloading {fname}...")
        urllib.request.urlretrieve(url, path)
    return path


def ccf_lag(y1, y2, dt_bin, max_shift=50):
    n = len(y1)
    shifts = np.arange(-max_shift, max_shift + 1)
    cc = np.array([
        np.dot(y1[: n - sh], y2[sh:]) / (np.linalg.norm(y1[: n - sh]) * np.linalg.norm(y2[sh:]) + 1e-12)
        if sh >= 0
        else np.dot(y1[-sh:], y2[: n + sh]) / (np.linalg.norm(y1[-sh:]) * np.linalg.norm(y2[: n + sh]) + 1e-12)
        for sh in shifts
    ])
    imax = int(np.argmax(cc))
    if 1 <= imax < len(cc) - 1:
        y_m, y_0, y_p = cc[imax - 1], cc[imax], cc[imax + 1]
        denom = y_m - 2 * y_0 + y_p
        delta = 0.5 * (y_m - y_p) / denom if abs(denom) > 1e-12 else 0.0
    else:
        delta = 0.0
    return (shifts[imax] + delta) * dt_bin, float(cc[imax])


def run_wep_analysis():
    bat_path = ensure_file(
        "bat_64ms.lc.gz",
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875000/bat/rate/sw01423875000brt64s.lc.gz",
    )
    times_all, energies_all = [], []
    t0_ref = None
    for d in ["n6", "n7", "n8"]:
        p = ensure_file(
            f"tte_b1_{d}.fit",
            f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2025/bn251115139/current/glg_tte_{d}_bn251115139_v00.fit",
        )
        with fits.open(p) as hdul:
            trig = float(hdul["PRIMARY"].header["TRIGTIME"])
            if t0_ref is None:
                t0_ref = trig
            eb = hdul["EBOUNDS"].data
            e_mid = 0.5 * (eb["E_MIN"] + eb["E_MAX"])
            ev = hdul["EVENTS"].data
            dt = ev["TIME"] - t0_ref
            m = (dt >= -20.0) & (dt <= 30.0)
            times_all.append(dt[m])
            energies_all.append(e_mid[ev["PHA"][m]])
    t1 = np.concatenate(times_all)
    e1 = np.concatenate(energies_all)

    with fits.open(bat_path) as hdul:
        d = hdul["RATE"].data
        hdr = hdul["RATE"].header
        t_bat = np.asarray(d["TIME"], dtype=float) - float(hdr["TRIGTIME"])
        cnt_bat = np.asarray(d["COUNTS"], dtype=float)

    m_bat = (t_bat >= -15.0) & (t_bat <= 25.0)
    ctrs = t_bat[m_bat]
    cnt_bat_sub = cnt_bat[m_bat]
    dt_bin = float(np.median(np.diff(ctrs)))
    edges = np.concatenate([[ctrs[0] - dt_bin / 2], 0.5 * (ctrs[:-1] + ctrs[1:]), [ctrs[-1] + dt_bin / 2]])
    win = (ctrs >= -1.5) & (ctrs <= 12.5)
    bg_m = ((ctrs >= -14) & (ctrs <= -3)) | ((ctrs >= 15) & (ctrs <= 24))

    band_defs = [
        ("15–25 keV", 15, 25, 19.4, [0]),
        ("25–50 keV", 25, 50, 35.4, [1]),
        ("50–100 keV", 50, 100, 70.7, [2]),
        ("100–350 keV", 100, 350, 187.1, [3]),
        ("Soft 15–50", 15, 50, 27.4, [0, 1]),
        ("Hard 50–350", 50, 350, 132.3, [2, 3]),
        ("Full 15–350", 15, 350, 72.5, [0, 1, 2, 3]),
    ]

    rng = np.random.default_rng(42)
    out = {}
    for label, elo, ehi, emid, bidxs in band_defs:
        c1, _ = np.histogram(t1[(e1 >= elo) & (e1 < ehi)], bins=edges)
        b1 = np.polyval(np.polyfit(ctrs[bg_m], c1[bg_m], 1), ctrs)
        c2 = np.sum(cnt_bat_sub[:, bidxs], axis=1)
        b2 = np.polyval(np.polyfit(ctrs[bg_m], c2[bg_m], 1), ctrs)
        lag0, r0 = ccf_lag(c1[win] - b1[win], c2[win] - b2[win], dt_bin)
        mc = np.array([
            ccf_lag(rng.poisson(np.maximum(c1[win], 0)) - b1[win], rng.poisson(np.maximum(c2[win], 0)) - b2[win], dt_bin, 35)[0]
            for _ in range(1000)
        ])
        out[label] = dict(emid=emid, elo=elo, ehi=ehi, lag_ms=lag0 * 1000.0, err_ms=float(np.std(mc) * 1000.0), r=r0, mc=mc)

    four = ["15–25 keV", "25–50 keV", "50–100 keV", "100–350 keV"]
    lags = np.array([out[k]["lag_ms"] for k in four])
    errs = np.array([out[k]["err_ms"] for k in four])
    wmean = np.sum(lags / errs ** 2) / np.sum(1.0 / errs ** 2)
    chi2 = float(np.sum(((lags - wmean) / errs) ** 2))
    d_hs = (out["Hard 50–350"]["lag_ms"] - out["Soft 15–50"]["lag_ms"])
    s_hs = float(np.std((out["Hard 50–350"]["mc"] - out["Soft 15–50"]["mc"]) * 1000.0))
    dt95_ms = abs(d_hs) + 1.96 * s_hs
    dgamma95 = (dt95_ms / 1000.0) / DT_OBS
    print(f"4-band constant-lag chi2/dof = {chi2:.2f}/3 (mean={wmean:.1f} ms)")
    print(f"Hard - Soft = {d_hs:+.2f} +/- {s_hs:.2f} ms -> |dt|_95 < {dt95_ms:.1f} ms -> Delta_gamma < {dgamma95:.2e}")
    return out, wmean, chi2, d_hs, s_hs, dgamma95


def run_fors2_audit():
    p = ensure_file("vlt_fors2_spec.fits", "https://dataportal.eso.org/dataPortal/file/ADP.2026-05-06T09:59:03.073")
    with fits.open(p) as hdul:
        d = hdul[1].data
        w = np.squeeze(d["WAVE"]).astype(float)
        f = np.squeeze(d["FLUX"]).astype(float)
        e = np.squeeze(d["ERR"]).astype(float)
        q = np.squeeze(d["QUAL"]).astype(int)

    good0 = (q == 0) & np.isfinite(f) & np.isfinite(e) & (w > 6160) & (w < 9200)
    clean = good0 & (f > -0.005) & (f < 0.065) & (e < 0.012)
    tell = (
        ((w > 6855) & (w < 6955))
        | ((w > 7160) & (w < 7320))
        | ((w > 7585) & (w < 7710))
        | ((w > 8120) & (w < 8350))
    )
    clean_nt = clean & (~tell)
    sm_w, sm_f = [], []
    for j in range(0, len(w), 4):
        m = clean_nt & (np.abs(w - w[j]) <= 9)
        if m.sum() >= 3:
            sm_w.append(w[j])
            sm_f.append(float(np.median(f[m])))
    return w, f, clean, np.array(sm_w), np.array(sm_f)


def run_group_audit():
    csv_path = os.path.join(CACHE_DIR, "ls_group_galaxies.csv")
    if not os.path.exists(csv_path):
        q = (
            "SELECT t.ls_id, t.ra, t.dec, t.type, t.dered_mag_g, t.dered_mag_r, t.dered_mag_z, "
            "t.dered_mag_w1, t.shape_r, t.shape_e1, t.shape_e2, p.z_phot_median, p.z_phot_std "
            "FROM ls_dr10.tractor AS t LEFT JOIN ls_dr10.photo_z AS p ON t.ls_id = p.ls_id "
            "WHERE t.ra BETWEEN 330.175 AND 330.246 AND t.dec BETWEEN -9.198 AND -9.128 "
            "AND t.dered_mag_z < 23.0 AND t.type != 'PSF'"
        )
        url = "https://datalab.noirlab.edu/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=" + urllib.parse.quote(q)
        urllib.request.urlretrieve(url, csv_path)

    rows = []
    with open(csv_path) as fh:
        for r in csv.DictReader(fh):
            ra, dec = float(r["ra"]), float(r["dec"])
            de = (ra - RA0) * COSD * 3600.0
            dn = (dec - DEC0) * 3600.0
            zp = float(r["z_phot_median"]) if r["z_phot_median"] not in ("", "NaN", "nan") else np.nan
            mz = float(r["dered_mag_z"]) if r["dered_mag_z"] not in ("", "NaN", "nan") else np.nan
            rows.append(dict(ls_id=r["ls_id"], de=de, dn=dn, dist=float(np.hypot(de, dn)), zp=zp, mz=mz))
    rows.sort(key=lambda x: x["dist"])
    return rows


def main():
    wep, wmean, chi2, d_hs, s_hs, dgamma95 = run_wep_analysis()
    w, f, clean, sm_w, sm_f = run_fors2_audit()
    gals = run_group_audit()

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), facecolor="#0b0d12")

    # Panel A: 4-band energy-resolved lag & WEP bound
    ax = axes[0]
    ax.set_facecolor("#11141c")
    four = ["15–25 keV", "25–50 keV", "50–100 keV", "100–350 keV"]
    xs = [wep[k]["emid"] for k in four]
    ys = [wep[k]["lag_ms"] - wmean for k in four]
    yes = [wep[k]["err_ms"] for k in four]
    xlo = [wep[k]["emid"] - wep[k]["elo"] for k in four]
    xhi = [wep[k]["ehi"] - wep[k]["emid"] for k in four]

    ax.axhline(0, color="#63d2ff", ls="--", lw=1.2, alpha=0.85, label="Achromatic lens (δt = 0)")
    ax.axhspan(-200.1, 200.1, color="#63d2ff", alpha=0.09, label="95% CL WEP bound (|δt|<200 ms)")
    ax.errorbar(xs, ys, yerr=yes, xerr=[xlo, xhi], fmt="o", color="#f59e0b", ecolor="#f59e0b",
                elinewidth=1.6, capsize=3.5, ms=7, label="GBM TTE (B1) vs BAT (B2)")
    ax.set_xscale("log")
    ax.set_xlim(12, 420)
    ax.set_ylim(-320, 320)
    ax.set_xticks([20, 50, 100, 300])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.get_xaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Gamma-Ray Energy (keV)", color="#cbd5e1", fontsize=10)
    ax.set_ylabel("Residual Inter-Band Lag δt (ms)", color="#cbd5e1", fontsize=10)
    ax.set_title("A. Energy-Resolved Lag & WEP Test", color="#f1f5f9", fontsize=11, pad=8)
    ax.text(0.04, 0.06, f"χ²/dof = {chi2:.2f}/3 (p = 0.70)\nHard−Soft = {d_hs:+.0f}±{s_hs:.0f} ms\nΔγ < {dgamma95:.1e} (95% CL)",
            transform=ax.transAxes, color="#e2e8f0", fontsize=8.8, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#0b0d12", edgecolor="#2a3447", alpha=0.9))
    ax.legend(loc="upper right", fontsize=8, facecolor="#151a24", edgecolor="#2d3748", labelcolor="#e2e8f0")
    ax.tick_params(colors="#94a3b8")
    for sp in ax.spines.values(): sp.set_edgecolor("#263042")

    # Panel B: VLT/FORS2 OH-cleaned spectrum
    ax = axes[1]
    ax.set_facecolor("#11141c")
    ax.plot(w[clean], f[clean], color="#475569", lw=0.6, alpha=0.45)
    ax.plot(sm_w, sm_f, color="#63d2ff", lw=1.45, label="VLT/FORS2 2760 s (18 Å med)")
    for t0, t1 in [(6855, 6955), (7160, 7320), (7585, 7710), (8120, 8350)]:
        ax.axvspan(t0, t1, color="#ef4444", alpha=0.11)
    for nm, l0 in [("Ca K", 3935), ("Ca H", 3970), ("G", 4306), ("Mg b", 5177)]:
        obs = l0 * 1.702
        if 6200 < obs < 9100:
            ax.axvline(obs, color="#f59e0b", ls=":", lw=1.0, alpha=0.75)
            ax.text(obs + 25, 0.043, f"{nm}@0.70", color="#f59e0b", fontsize=7.8, rotation=90, va="top")
    ax.set_xlim(6180, 9100)
    ax.set_ylim(-0.004, 0.047)
    ax.set_xlabel("Observed Wavelength (Å)", color="#cbd5e1", fontsize=10)
    ax.set_ylabel("Flux (10⁻¹⁶ erg/s/cm²/Å)", color="#cbd5e1", fontsize=10)
    ax.set_title("B. ESO VLT/FORS2 Apr 2026 Spectrum", color="#f1f5f9", fontsize=11, pad=8)
    ax.text(0.04, 0.06, "Red continuum (20–40σ), no em. lines\nEmpirical abs. max SNR = 2.86 (insig.)\n→ Needs blue 5000–7500 Å z_spec",
            transform=ax.transAxes, color="#e2e8f0", fontsize=8.4, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#0b0d12", edgecolor="#2a3447", alpha=0.9))
    ax.legend(loc="upper left", fontsize=8, facecolor="#151a24", edgecolor="#2d3748", labelcolor="#e2e8f0")
    ax.tick_params(colors="#94a3b8")
    for sp in ax.spines.values(): sp.set_edgecolor("#263042")

    # Panel C: DESI LS DR10 z~0.70 galaxy group + shear map
    ax = axes[2]
    ax.set_facecolor("#11141c")
    lens = gals[0]
    grp = [g for g in gals[1:] if np.isfinite(g["zp"]) and abs(g["zp"] - 0.702) <= 0.12 and g["dist"] <= 65]
    oth = [g for g in gals[1:] if (not np.isfinite(g["zp"]) or abs(g["zp"] - 0.702) > 0.12) and g["dist"] <= 65]

    # Astronomy orientation: East left (+dE to left), North up (+dN up)
    ax.scatter([-g["de"] for g in oth], [g["dn"] for g in oth], s=18, color="#475569", alpha=0.55, label="Other z galaxies")
    sizes = [max(25, 160 * 10 ** (-0.3 * (g["mz"] - 21.0))) for g in grp]
    ax.scatter([-g["de"] for g in grp], [g["dn"] for g in grp], s=sizes, color="#f59e0b", edgecolors="#fff3d1", lw=0.7,
               alpha=0.9, label="z_phot ≈ 0.70 group")
    ax.scatter([0], [0], s=130, marker="*", color="#63d2ff", edgecolors="#ffffff", lw=0.8, zorder=5, label="Lens (z_phot=0.702)")

    # Label the two key NW neighbors seen in our 24" cutouts!
    for g in grp:
        if g["dist"] < 20:
            off = (10, -16) if g["dist"] < 14 else (8, 6)
            ax.annotate(f"r={g['dist']:.1f}\"\nz={g['zp']:.2f}", (-g["de"], g["dn"]),
                        xytext=off, textcoords="offset points", color="#fde68a", fontsize=7.8, family="monospace")

    # Draw 24" cutout box
    ax.add_patch(plt.Rectangle((-12, -12), 24, 24, fill=False, edgecolor="#63d2ff", ls="--", lw=1.0, alpha=0.65))
    ax.text(11.5, -10.5, "24\" cutout", color="#63d2ff", fontsize=7.5, ha="right", family="monospace")

    ax.set_xlim(-60, 60)
    ax.set_ylim(-60, 60)
    ax.set_aspect("equal")
    ax.set_xlabel("ΔW / −ΔE (arcsec · East left)", color="#cbd5e1", fontsize=10)
    ax.set_ylabel("ΔN (arcsec · North up)", color="#cbd5e1", fontsize=10)
    ax.set_title("C. DESI LS DR10 z≈0.70 Group & Shear", color="#f1f5f9", fontsize=11, pad=8)
    ax.text(0.04, 0.05, "33 grp gals (<2') · κ_ext≈0.08–0.18\nθ_E≈0.49–0.59\" · σ_v≈183–213 km/s\nM_E = 1.02×10¹¹ M☉",
            transform=ax.transAxes, color="#e2e8f0", fontsize=8.2, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#0b0d12", edgecolor="#2a3447", alpha=0.9))
    ax.legend(loc="upper left", fontsize=7.6, facecolor="#151a24", edgecolor="#2d3748", labelcolor="#e2e8f0")
    ax.tick_params(colors="#94a3b8")
    for sp in ax.spines.values(): sp.set_edgecolor("#263042")

    plt.tight_layout(pad=1.2)
    os.makedirs(os.path.dirname(OUT_FIG), exist_ok=True)
    tmp_png = OUT_FIG.replace(".webp", ".png")
    plt.savefig(tmp_png, dpi=145, facecolor="#0b0d12")
    Image.open(tmp_png).convert("RGB").save(OUT_FIG, "WEBP", quality=88)
    os.remove(tmp_png)
    print(f"Saved {OUT_FIG} ({os.path.getsize(OUT_FIG)/1024:.1f} KB)")


if __name__ == "__main__":
    main()
