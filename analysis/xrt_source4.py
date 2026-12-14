"""XRT Source 4 of GCN 42733 against the X-ray afterglow of GRB 251214B, in one instrument.

The original analysis divided the flux of Source 4 reported in GCN 42733 by a flux of
GRB 251214B interpolated from the UKSSDC light curve. This script instead compares count
rates measured the same way in the public XRT photon-counting event files.

1. Source 4 (ObsID 00021874001, the November 15 tile). The script lists every event near the
   GCN 42733 position with its offset and energy, and counts events in apertures of 10-30
   arcsec, centered on the GCN position and on the afterglow of GRB 251214B, in 0.3-10 keV
   and 0.5-3 keV. The background comes from an annulus of 60-150 arcsec. The archived
   exposure maps do not include vignetting, so each event is weighted by the inverse of the
   XRT vignetting at its energy and off-axis angle (CALDB swxvign20010101v001.fits).
2. GRB 251214B (ObsIDs 01423875000-002). The same aperture and band give net rates in time
   bins of about 500 s. A power law in time since the trigger is fit by Poisson likelihood to
   the bins after 10 ks and evaluated at the mid-time of the Source 4 exposure after
   GRB 251115A.

The ratio of the two rates is the magnification ratio that the X-rays imply if Source 4 is the
afterglow of GRB 251115A. The photon-counting PSF in the CALDB (swxpsf20010101v006.fits) has
no off-axis or energy terms, so the encircled-energy fraction of the aperture cancels in the
ratio. Count rates stand in for fluxes, which assumes that the two spectra are alike.

    uv run python analysis/xrt_source4.py

Inputs: data/raw/swift-xrt-*/ (HEASARC, downloaded 2026-12-12). Writes
analysis/output/xrt_source4.txt and analysis/output/xrt_source4.json.
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy import optimize, stats

warnings.simplefilter("ignore", FITSFixedWarning)

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

SRC4 = SkyCoord(330.2127 * u.deg, -9.1608 * u.deg)        # GCN 42733, Source 4
AFTERGLOW = SkyCoord(330.21095 * u.deg, -9.16335 * u.deg)  # GCN 43089, XRT enhanced position
T0_1 = Time("2025-11-15T03:20:02.67", scale="utc")       # GBM trigger, GCN 42692
T0_2 = Time("2025-12-14T09:02:17", scale="utc")          # BAT trigger, GCN 43089
RADII = [10, 15, 20, 25, 30]  # arcsec
R_MAIN = 25.0                 # the aperture of the original analysis
BG_ANNULUS = (60.0, 150.0)    # arcsec
BANDS = {"0.3-10 keV": (30, 1000), "0.5-3 keV": (50, 300)}  # PI channels of 10 eV
T_FIT_MIN = 10e3              # s; fit the decay after the early steep phase
T_LATE = 80e3                 # s; the last December visit, for the steady-source test
PILEUP_RATE = 0.5            # ct/s; PC-mode bins above this are left out
GAMMA_RATIO = (2.64, 0.23)    # finding; analysis/output/verify_lensing_stats.txt

_vg = fits.open(RAW / "swift-xrt-caldb" / "swxvign20010101v001.fits")["VIG_COEF"].data[0]
VIGN_PAR = (float(_vg["PAR0"]), float(_vg["PAR1"]), float(_vg["PAR2"]))


def vignetting(energy_kev, offaxis_arcmin):
    """CALDB formula: 1 - coeff(E) * theta^2, coeff(E) = PAR0 * PAR1**E + PAR2."""
    p0, p1, p2 = VIGN_PAR
    return 1.0 - (p0 * p1 ** np.asarray(energy_kev) + p2) * np.asarray(offaxis_arcmin) ** 2


def load(obsid: str):
    d = RAW / f"swift-xrt-{obsid}"
    hdul = fits.open(next(d.glob("*xpcw3po_cl.evt.gz")))
    ev = hdul["EVENTS"]
    h = ev.header
    cols = ev.columns.names
    ix, iy = cols.index("X") + 1, cols.index("Y") + 1
    w = WCS(naxis=2)
    w.wcs.ctype = [h[f"TCTYP{ix}"], h[f"TCTYP{iy}"]]
    w.wcs.crval = [h[f"TCRVL{ix}"], h[f"TCRVL{iy}"]]
    w.wcs.crpix = [h[f"TCRPX{ix}"], h[f"TCRPX{iy}"]]
    w.wcs.cdelt = [h[f"TCDLT{ix}"], h[f"TCDLT{iy}"]]
    ra, dec = w.wcs_pix2world(ev.data["X"], ev.data["Y"], 1)
    sky = SkyCoord(ra * u.deg, dec * u.deg)
    point = SkyCoord(h["RA_PNT"] * u.deg, h["DEC_PNT"] * u.deg)
    gti = np.array([(r["START"], r["STOP"]) for r in hdul["GTI"].data])
    expo = fits.open(next(d.glob("*xpc_ex.img.gz")))[0]
    return dict(t=ev.data["TIME"], pi=ev.data["PI"].astype(float), sky=sky, gti=gti, h=h,
                expo=expo, point=point, mjdref=h["MJDREFI"] + h["MJDREFF"])


def met_to_time(met, mjdref) -> Time:
    # Swift MET counts TT seconds from MJDREF. The UTCF clock term (tens of seconds) is
    # ignored, which is negligible next to tens of kiloseconds.
    return Time(mjdref + np.asarray(met) / 86400.0, format="mjd", scale="tt")


def exposure_at(expo_hdu, coord: SkyCoord) -> float:
    w = WCS(expo_hdu.header)
    x, y = w.world_to_pixel(coord)
    return float(expo_hdu.data[int(round(float(y))), int(round(float(x)))])


def aperture(d, coord, r, band, tsel=None):
    """Counts in the aperture, their vignetting-weighted sum, and the expected background."""
    sel = (d["pi"] >= band[0]) & (d["pi"] <= band[1])
    if tsel is not None:
        sel &= tsel
    sky = d["sky"][sel]
    sep = sky.separation(coord).arcsec
    insrc = sep < r
    inbg = (sep > BG_ANNULUS[0]) & (sep < BG_ANNULUS[1])
    off = sky.separation(d["point"]).arcmin
    vig = vignetting(d["pi"][sel] / 100.0, off)
    n = int(insrc.sum())
    nw = float(np.sum(1.0 / vig[insrc]))
    scale = r ** 2 / (BG_ANNULUS[1] ** 2 - BG_ANNULUS[0] ** 2)
    bg = float(inbg.sum()) * scale
    bgw = float(np.sum(1.0 / vig[inbg])) * scale
    return n, nw, bg, bgw


def main() -> None:
    lines: list[str] = []

    def say(s: str = "") -> None:
        print(s)
        lines.append(s)

    res: dict = {}

    # ---- Source 4 ---------------------------------------------------------------------
    d1 = load("00021874001")
    tmid1 = (met_to_time(d1["gti"].mean(), d1["mjdref"]) - T0_1.tt).to(u.s).value
    expo1 = exposure_at(d1["expo"], SRC4)
    off1 = d1["point"].separation(SRC4).arcmin
    say(f"Source 4: mid-exposure T0+{tmid1/1e3:.2f} ks after GRB 251115A; {off1:.1f} arcmin off-axis")
    say(f"  exposure-map value at Source 4: {expo1:.1f} s (no vignetting in the map); "
        f"CALDB vignetting there: {vignetting(1.0, off1):.3f} at 1 keV, {vignetting(2.0, off1):.3f} at 2 keV")
    sep = d1["sky"].separation(SRC4).arcsec
    say("  events within 40\": offset from Source 4 (arcsec), offset from the afterglow, energy (keV)")
    for i in np.argsort(sep):
        if sep[i] > 40:
            break
        say(f"    {sep[i]:5.1f}  {d1['sky'][i].separation(AFTERGLOW).arcsec:5.1f}  {d1['pi'][i]/100:5.2f}")
    res["source4"] = {"t_mid_s": tmid1, "offaxis_arcmin": off1, "exposure_s": expo1, "apertures": {}}
    for center_name, center in [("GCN position", SRC4), ("afterglow", AFTERGLOW)]:
        for name, band in BANDS.items():
            for r in RADII:
                n, nw, bg, bgw = aperture(d1, center, r, band)
                p = stats.poisson.sf(n - 1, bg)
                res["source4"]["apertures"][f"{center_name}, {name}, r={r}"] = {
                    "n": n, "n_vigcorr": nw, "bg": bg, "bg_vigcorr": bgw, "p_bg": p}
                say(f"  {center_name:12s} {name:10s} r = {r:2d}\": {n} events, background {bg:.2f}, "
                    f"P(>= n | bg) = {p:.1e}")

    # ---- GRB 251214B ------------------------------------------------------------------
    band = BANDS["0.3-10 keV"]
    pts = []
    for obsid in ["01423875000", "01423875001", "01423875002"]:
        d = load(obsid)
        frac = exposure_at(d["expo"], AFTERGLOW) / d["h"]["EXPOSURE"]
        for start, stop in d["gti"]:
            edges = np.linspace(start, stop, max(1, int((stop - start) // 500)) + 1)
            for a, b in zip(edges[:-1], edges[1:], strict=True):
                tsel = (d["t"] >= a) & (d["t"] < b)
                n, nw, bg, bgw = aperture(d, AFTERGLOW, R_MAIN, band, tsel)
                tm = (met_to_time(0.5 * (a + b), d["mjdref"]) - T0_2.tt).to(u.s).value
                pts.append(dict(t=tm, n=n, nw=nw, bg=bg, bgw=bgw, dt=(b - a) * frac, obsid=obsid))
    tm = np.array([p["t"] for p in pts])
    n = np.array([p["n"] for p in pts])
    # The afterglow is within a few arcmin of the aim point; apply the mean vignetting of its
    # events to the exposure so that the Poisson likelihood still sees integer counts.
    vfac = np.array([p["n"] / p["nw"] if p["n"] else 1.0 for p in pts])
    bg = np.array([p["bg"] for p in pts])
    dt = np.array([p["dt"] for p in pts]) * vfac
    rate = (n - bg) / dt
    use = (rate < PILEUP_RATE) & (tm > T_FIT_MIN)
    say()
    say(f"GRB 251214B afterglow, r = {R_MAIN:.0f}\", 0.3-10 keV:")
    for p, r_, k in zip(pts, rate, use, strict=True):
        why = "" if k else ("  (piled up)" if r_ >= PILEUP_RATE else "  (before 10 ks, not fit)")
        say(f"  T0+{p['t']/1e3:7.2f} ks  {p['n']:4d} events  {p['dt']:6.0f} s  {r_:.4f} ct/s{why}")

    tref = tmid1

    def nll(theta):
        ln_a, alpha = theta
        model = np.exp(ln_a) * (tm[use] / tref) ** (-alpha) * dt[use] + bg[use]
        return float(np.sum(model - n[use] * np.log(model)))

    fit = optimize.minimize(nll, x0=[np.log(5e-3), 1.2], method="Nelder-Mead",
                            options={"xatol": 1e-8, "fatol": 1e-10})
    ln_a, alpha = fit.x
    eps = 1e-3
    hess = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            def f(di, dj, i=i, j=j):
                th = fit.x.copy()
                th[i] += di
                th[j] += dj
                return nll(th)
            hess[i, j] = (f(eps, eps) - f(eps, -eps) - f(-eps, eps) + f(-eps, -eps)) / (4 * eps ** 2)
    cov = np.linalg.inv(hess)
    r2 = float(np.exp(ln_a))
    dlnr2 = float(np.sqrt(cov[0, 0]))
    say(f"  power law after 10 ks: alpha = {alpha:.2f} +/- {np.sqrt(cov[1, 1]):.2f}; "
        f"rate at T0+{tref/1e3:.2f} ks = {r2:.2e} ct/s (+/- {100*dlnr2:.0f} per cent)")
    say(f"  ({int(use.sum())} bins, {int(n[use].sum())} events)")

    # ---- ratios -----------------------------------------------------------------------
    say()
    say("Ratio of Source 4 to GRB 251214B at equal times after each burst (0.3-10 keV):")
    rng = np.random.default_rng(1)
    res["ratios"] = {}
    for center_name in ["GCN position", "afterglow"]:
        for r in [20, 25, 30]:
            c = res["source4"]["apertures"][f"{center_name}, 0.3-10 keV, r={r}"]
            wmean = c["n_vigcorr"] / c["n"] if c["n"] else 1.0  # mean 1/vignetting of the events
            r1 = (c["n_vigcorr"] - c["bg_vigcorr"]) / expo1
            lam = rng.gamma(c["n"] + 0.5, size=40000)  # Jeffreys posterior on source + background
            r1s = (lam - c["bg"]) * wmean / expo1
            ratio_s = r1s / (r2 * np.exp(rng.normal(0.0, dlnr2, size=lam.size)))
            q = np.percentile(ratio_s, [16, 50, 84])
            gam = rng.normal(GAMMA_RATIO[0], GAMMA_RATIO[1], size=lam.size)
            # Doubled smaller tail of the draws, not a null-calibrated p-value.
            tail_two = 2 * min(np.mean(ratio_s >= gam), np.mean(ratio_s <= gam))
            key = f"{center_name}, r={r}"
            res["ratios"][key] = {"n": c["n"], "rate_src4": r1, "ratio": r1 / r2,
                                  "q16": q[0], "q50": q[1], "q84": q[2], "double_tail_vs_gamma": tail_two,
                                  "p_ratio_ge_1": float(np.mean(ratio_s >= 1.0))}
            say(f"  {center_name:12s} r = {r}\": {c['n']} events, rate {r1:.2e} ct/s, ratio {r1/r2:.2f} "
                f"(68%: {q[0]:.2f}-{q[2]:.2f}); doubled tail against the gamma-ray "
                f"{GAMMA_RATIO[0]} +/- {GAMMA_RATIO[1]}: {tail_two:.2f}")
    # ---- steady source ----------------------------------------------------------------
    # If Source 4 were a steady unrelated source, the late December exposures of the same
    # position would contain it at its November rate. Compare the counts after T_LATE with
    # that rate alone (ignoring the afterglow, which only adds counts), in the same aperture
    # centered on the afterglow. The December data are near on-axis, where the PSF puts more
    # of the flux inside 25", so the test is conservative.
    say()
    late = tm > T_LATE
    n_late, bg_late, dt_late = int(n[late].sum()), float(bg[late].sum()), float(dt[late].sum())
    res["steady"] = {"t_min": T_LATE, "n": n_late, "bg": bg_late, "exposure": dt_late}
    say(f"Steady-source test, GRB 251214B position after T0+{T_LATE/1e3:.0f} ks: {n_late} events in "
        f"{dt_late:.0f} s, background {bg_late:.2f}")
    for r in [20, 25]:
        c = res["source4"]["apertures"][f"afterglow, 0.3-10 keV, r={r}"]
        r1 = (c["n_vigcorr"] - c["bg_vigcorr"]) / expo1
        mu = r1 * dt_late + bg_late
        p = float(stats.poisson.cdf(n_late, mu))
        # Average over the Poisson uncertainty of the November rate (Jeffreys posterior).
        wmean = c["n_vigcorr"] / c["n"]
        lam = rng.gamma(c["n"] + 0.5, size=40000)
        r1s = np.clip((lam - c["bg"]) * wmean / expo1, 0.0, None)
        p_marg = float(np.mean(stats.poisson.cdf(n_late, r1s * dt_late + bg_late)))
        res["steady"][f"r={r}"] = {"rate_src4": r1, "expected": mu, "p_le_n": p, "p_le_n_marg": p_marg}
        say(f"  Source 4 (afterglow-centered, r = {r}\") at {r1:.2e} ct/s predicts {mu:.1f} events; "
            f"P(<= {n_late}) = {p:.1e}, or {p_marg:.1e} over the uncertainty of the November rate")
    res["grb251214b"] = {"rate_at_tmid": r2, "rate_err_frac": dlnr2, "alpha": float(alpha),
                         "alpha_err": float(np.sqrt(cov[1, 1])), "n_bins": int(use.sum())}

    out = ROOT / "analysis" / "output"
    out.mkdir(parents=True, exist_ok=True)
    (out / "xrt_source4.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "xrt_source4.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
