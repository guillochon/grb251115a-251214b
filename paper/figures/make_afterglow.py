"""Afterglow of GRB 251214B (Image 2), the lensing prediction for GRB 251115A (Image 1), and the
November constraints. Writes paper/figures/afterglow.pdf.

    uv run python paper/figures/make_afterglow.py

Times are since each burst's own trigger: the Swift-BAT trigger of GRB 251214B (2025-12-14
09:02:17 UT, GCN 43089) and the Fermi-GBM trigger of GRB 251115A (GCN 42692). The lensing
prediction is MU x Image 2, with MU = 2.64 and the band 2.41-2.87 (the prompt flux ratio).

(a) X-ray, 0.3-10 keV. The light curve of GRB 251214B is extracted from the public XRT
    photon-counting event files (data/raw/swift-xrt-01423875000..002, ~40 MB, not in git) with
    the 25 arcsec aperture, background annulus, vignetting weights and exposure-map factor of
    analysis/xrt_source4.py, binned to at least N_MIN events. Bins above 0.5 count/s are piled up
    and shown as lower limits. The orange line is the power law fit after 10 ks in
    analysis/output/xrt_source4.json; the blue band is MU times it. The November point is Source 4
    of GCN 42733 in the same aperture at T0 + 36.2 ks (xrt_source4.json), centered on the
    afterglow (filled) and on the GCN position (open), with 68 per cent intervals from a Jeffreys
    posterior on the source-plus-background counts.
(b) Ultraviolet to near-infrared flux density. Image 2 photometry is from the GCN Circulars in
    data/gcn_afterglow_251214b.csv, converted to AB with the UVOT AB-Vega offsets of the Swift
    UVOT zero-point page (Breeveld et al. 2011): white +0.80, u +1.02; Cousins R AB-Vega = +0.18
    (SVO Filter Profile Service, Vega zero point 3073 Jy); unfiltered MASTER magnitudes are taken
    as AB with no colour term. F_nu = 10^((23.9 - m_AB)/2.5) uJy. No Galactic extinction
    correction (E(B-V) = 0.039, the same for both images). Only u, the broad red bands (white,
    clear, r, R) and z are plotted; g, i, b, v and the UVOT UV limits are in the CSV.
    November constraints: the UVOT u excess (u_AB = 21.66 +/- 0.27 at T0 + 10.05 h, Section 4),
    the MASTER-OAFA limits of GCN 42694 (unfiltered, 18.6 and 19.0 at 80 and 101 s; the position
    may lie off the frames), and the SPHEREx excesses of analysis/spherex_image1.py (2 sigma upper
    limits where the excess is below 1 sigma) with the predicted Image 1 ranges of Table
    tab:spherex. The u-band wedge is MU times the UVOT u point of GCN 43105 extrapolated as
    t^-alpha with alpha = 0.85-1.75 (the decay range of analysis/spherex_image1.py).
    The dashed line is MU times the Mephisto u limit of GCN 43134, faded as t^-0.85 to the
    epoch of the UVOT u excess: the most a smoothly fading Image 1 could be there.
"""

import csv
import json
import sys

import matplotlib.pyplot as plt
import numpy as np
import style
from astropy import units as u
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = style.ROOT
sys.path.insert(0, str(ROOT / "analysis"))
import spherex_image1 as sx  # noqa: E402
import xrt_source4 as xs  # noqa: E402

MU, MU_LO, MU_HI = 2.64, 2.41, 2.87
N_MIN = 12                # events per X-ray bin
AB_MINUS_VEGA = {("UVOT", "white"): 0.80, ("UVOT", "u"): 1.02, ("UVOT", "b"): -0.13,
                 ("UVOT", "v"): -0.01, ("UVOT", "uvw1"): 1.51, ("UVOT", "uvm2"): 1.69,
                 ("UVOT", "uvw2"): 1.73, ("Vega", "R"): 0.18}
GROUP = {"u": "o", "white": "s", "clear": "s", "r": "s", "R": "s", "z": "D"}  # band -> marker
ALPHAS = sx.ALPHAS
U_NOV = (21.66, 0.27, 10.05 * 3600)        # UVOT u excess, AB, Section 4
MASTER_OAFA = [(80, 18.6), (101, 19.0)]    # GCN 42694, unfiltered
C1, C2 = style.PALETTE[0], style.PALETTE[1]  # Image 1, Image 2 (as in astrometry.pdf)
EB = dict(capsize=0, elinewidth=0.6, linestyle="none")


def ujy(m):
    return 10 ** ((23.9 - np.asarray(m, float)) / 2.5)


# ---- X-ray light curve of GRB 251214B ----------------------------------------------------
def xrt_curve():
    band = xs.BANDS["0.3-10 keV"]
    chunks = []  # (t_mid, n, n_vigcorr, bg, exposure) in pieces of <= 100 s
    for obsid in ["01423875000", "01423875001", "01423875002"]:
        d = xs.load(obsid)
        frac = xs.exposure_at(d["expo"], xs.AFTERGLOW) / d["h"]["EXPOSURE"]
        for start, stop in d["gti"]:
            edges = np.linspace(start, stop, max(1, int(np.ceil((stop - start) / 100))) + 1)
            for a, b in zip(edges[:-1], edges[1:], strict=True):
                n, nw, bg, _ = xs.aperture(d, xs.AFTERGLOW, xs.R_MAIN, band, (d["t"] >= a) & (d["t"] < b))
                tm = (xs.met_to_time(0.5 * (a + b), d["mjdref"]) - xs.T0_2.tt).to(u.s).value
                chunks.append((tm, n, nw, bg, (b - a) * frac))
    chunks.sort()
    bins, cur, group_start = [], [], 0
    for i, c in enumerate(chunks):
        cur.append(c)
        nxt = chunks[i + 1][0] if i + 1 < len(chunks) else np.inf
        gap = nxt > 2.0 * c[0]  # the next data are more than a factor of two later in time
        if sum(x[1] for x in cur) >= N_MIN or gap:
            if sum(x[1] for x in cur) < N_MIN and len(bins) > group_start:
                bins[-1].extend(cur)  # a short remainder joins the previous bin of its group
            else:
                bins.append(cur)
            cur = []
            if gap:
                group_start = len(bins)
    out = []
    for b in bins:
        t, n, nw, bg, ex = (np.array(x) for x in zip(*b, strict=True))
        N, NW, BG, EX = n.sum(), nw.sum(), bg.sum(), ex.sum()
        vf = NW / N if N else 1.0
        rate = (N - BG) * vf / EX
        err = np.sqrt(max(N, 1)) * vf / EX
        tw = np.sum(t * ex) / EX
        out.append((tw, t.min() - 50, t.max() + 50, N, rate, err))
    return np.array(out)


def source4():
    """Source 4 rate (ct/s) and 68 per cent interval at both centers, as in xrt_source4.py."""
    res = json.loads((ROOT / "analysis" / "output" / "xrt_source4.json").read_text())
    s4 = res["source4"]
    rng = np.random.default_rng(1)
    pts = {}
    for key in ["afterglow", "GCN position"]:
        c = s4["apertures"][f"{key}, 0.3-10 keV, r=25"]
        w = c["n_vigcorr"] / c["n"]
        r = (c["n_vigcorr"] - c["bg_vigcorr"]) / s4["exposure_s"]
        s = (rng.gamma(c["n"] + 0.5, size=40000) - c["bg"]) * w / s4["exposure_s"]
        pts[key] = (r, *np.percentile(s, [16, 84]))
    return s4["t_mid_s"], pts, res["grb251214b"]


# ---- SPHEREx excesses, as in spherex_image1.compare() ------------------------------------
def spherex():
    rows = []
    with (ROOT / "analysis" / "output" / "spherex_image1.csv").open() as fh:
        for r in csv.DictReader(fh):
            rows.append({k: float(v) if k in ("dt_h", "wave_um", "flux_ujy", "err_ujy") else v
                         for k, v in r.items()})
    out = []
    for det in sorted({r["detector"] for r in rows}):
        rs = [r for r in rows if r["detector"] == det]
        before = [r for r in rs if r["dt_h"] < 0]
        for lo, hi in ((0, 6), (6, 24), (24, 200)):
            after = [r for r in rs if lo < r["dt_h"] < hi]
            if not after or not before:
                continue
            fa, ea = sx.wmean(after)
            fb, eb = sx.wmean(before)
            chi2 = sum((r["flux_ujy"] - fb) ** 2 / r["err_ujy"] ** 2 for r in before)
            infl = max(1.0, float(np.sqrt(chi2 / (len(before) - 1))))
            lam_b = float(np.mean([r["wave_um"] for r in before]))
            t_h = float(np.mean([r["dt_h"] for r in after]))
            lam = float(np.mean([r["wave_um"] for r in after]))
            g = sx.galaxy(lam) / sx.galaxy(lam_b)
            exc, err = fa - fb * g, float(np.hypot(ea * infl, eb * infl * g))
            out.append((t_h * 3600, lam, exc, err, *sx.predict(lam, t_h)))
    return out


def main() -> None:
    style.apply()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(style.PAGE, 0.6 * style.PAGE))
    tt = np.logspace(1.4, 5.7, 300)

    # (a) X-ray ---------------------------------------------------------------------------
    lc = xrt_curve()
    t_s4, s4, fit = source4()
    piled = lc[:, 4] >= xs.PILEUP_RATE
    ok = ~piled
    ax1.errorbar(lc[ok, 0], lc[ok, 4], xerr=[lc[ok, 0] - lc[ok, 1], lc[ok, 2] - lc[ok, 0]],
                 yerr=lc[ok, 5], fmt="o", color=C2, ms=2.5, **EB)
    ax1.errorbar(lc[piled, 0], lc[piled, 4], yerr=0.35 * lc[piled, 4], lolims=True, fmt="o",
                 mfc="white", color=C2, ms=2.5, **EB)
    model = fit["rate_at_tmid"] * (tt / t_s4) ** -fit["alpha"]
    sel = tt > 1e4
    ax1.plot(tt[sel], model[sel], color=C2, lw=0.8)
    ax1.plot(tt[~sel], model[~sel], color=C2, lw=0.8, ls=":")
    ax1.fill_between(tt[sel], MU_LO * model[sel], MU_HI * model[sel], color=C1, alpha=0.3, lw=0)
    ax1.fill_between(tt[~sel], MU_LO * model[~sel], MU_HI * model[~sel], color=C1, alpha=0.12, lw=0)
    for key, mfc, f in [("afterglow", C1, 0.96), ("GCN position", "white", 1.04)]:
        r, lo, hi = s4[key]
        ax1.errorbar([t_s4 * f], [r], yerr=[[r - lo], [hi - r]], fmt="o", mfc=mfc, color=C1, ms=3.5,
                     zorder=5, **EB)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(30, 1.5e6)
    ax1.set_ylim(3e-4, 30)
    ax1.set_xlabel("Time since trigger (s)")
    ax1.set_ylabel(r"XRT count rate, 0.3–10 keV (counts s$^{-1}$)")
    ax1.text(0.04, 0.05, "(a) X-ray", transform=ax1.transAxes, bbox=style.LABEL_BOX)
    h1 = [Line2D([], [], marker="o", color=C2, ls="none", ms=2.5, label="Image 2 (GRB 251214B), $25''$"),
          Line2D([], [], marker="o", mfc="white", color=C2, ls="none", ms=2.5, label="Image 2, piled up"),
          Line2D([], [], color=C2, lw=0.8, label="Image 2, power law after 10 ks"),
          Patch(color=C1, alpha=0.3, lw=0, label=r"Lensing: Image 2 $\times$ 2.41–2.87"),
          Line2D([], [], marker="o", color=C1, ls="none", ms=3.5, label="Source 4, afterglow center"),
          Line2D([], [], marker="o", mfc="white", color=C1, ls="none", ms=3.5, label="Source 4, GCN position")]
    ax1.legend(handles=h1, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, columnspacing=0.8,
               handletextpad=0.4, **style.LEGEND)

    # (b) UV, optical, near-infrared -------------------------------------------------------
    with (ROOT / "data" / "gcn_afterglow_251214b.csv").open() as fh:
        gcn = [r for r in csv.DictReader(fh) if r["band"] in GROUP]
    for r in gcn:
        m = float(r["mag"]) + AB_MINUS_VEGA.get((r["system"], r["band"]), 0.0)
        t = float(r["t_mid_s"])
        f = float(ujy(m))
        mk = GROUP[r["band"]]
        blend = r["facility"].startswith("VLT")
        if r["upper_limit"] == "1":
            ax2.errorbar([t], [f], yerr=0.3 * f, uplims=True, fmt=mk, mfc="white", color=C2, ms=3, **EB)
            ax2.errorbar([t], [MU * f], yerr=0.3 * MU * f, uplims=True, fmt=mk, mfc="white", color=C1,
                         ms=3, **EB)
            continue
        e = float(r["mag_err"]) if r["mag_err"] else 0.0
        yerr = [[f - float(ujy(m + e))], [float(ujy(m - e)) - f]]
        ax2.errorbar([t], [f], yerr=yerr, fmt=mk, mfc="white" if blend else C2, color=C2, ms=3, **EB)
        if not blend:  # the galaxy is not part of the lensed afterglow
            ax2.errorbar([t], [MU * f], yerr=[[(MU - MU_LO) * f], [(MU_HI - MU) * f]], fmt=mk,
                         mfc="white", color=C1, ms=3, **EB)
    # u-band wedge from the UVOT u point of GCN 43105
    ru = next(r for r in gcn if r["facility"] == "Swift/UVOT" and r["band"] == "u")
    tu, fu = float(ru["t_mid_s"]), float(ujy(float(ru["mag"]) + 1.02))
    tw = tt[tt > tu]
    ax2.fill_between(tw, MU * fu * (tw / tu) ** -ALPHAS[1], MU * fu * (tw / tu) ** -ALPHAS[0],
                     color=C1, alpha=0.15, lw=0)
    # Mephisto u limit on Image 2 (GCN 43134) times MU, faded to the UVOT epoch with the shallowest
    # decay index: a smoothly fading Image 1 must lie below this line at T0 + 10.05 h.
    rm = next(r for r in gcn if r["facility"].startswith("Mephisto") and r["band"] == "u")
    tm, fm = float(rm["t_mid_s"]), MU * float(ujy(float(rm["mag"])))
    tl = np.geomspace(tm, U_NOV[2] * 1.25, 50)
    cap = fm * (tl / tm) ** -ALPHAS[0]
    ax2.plot(tl, cap, color=C1, lw=1.1, ls="--", zorder=5)
    cap_nov = fm * (U_NOV[2] / tm) ** -ALPHAS[0]
    ax2.errorbar([U_NOV[2]], [cap_nov], yerr=0.35 * cap_nov, uplims=True, fmt="none", color=C1, zorder=5,
                 **EB)
    ax2.annotate(f"Mephisto $u$ limit $\\times$ {MU}\nfaded with $\\alpha \\geq$ {ALPHAS[0]}: "
                 f"$\\leq${cap_nov:.1f} $\\mu$Jy", xy=(U_NOV[2], cap_nov), xytext=(2.2e3, 0.22),
                 fontsize=6.5, color=C1, ha="center",
                 arrowprops=dict(arrowstyle="-", color=C1, lw=0.5))
    # November constraints
    m, e, t = U_NOV
    f = float(ujy(m))
    ax2.errorbar([t], [f], yerr=[[f - float(ujy(m + e))], [float(ujy(m - e)) - f]], fmt="o",
                 color=C1, mec="k", mew=0.5, ms=4.5, zorder=6, **EB)
    ax2.annotate("UVOT $u$ excess\n(Nov. 15)", xy=(t, f), xytext=(1.6e5, 22), fontsize=6.5,
                 color=style.INK, ha="center", arrowprops=dict(arrowstyle="-", color=style.INK, lw=0.5))
    for t, m in MASTER_OAFA:
        f = float(ujy(m))
        ax2.errorbar([t], [f], yerr=0.3 * f, uplims=True, fmt="s", color=C1, ms=3.5, **EB)
    for t, lam, exc, err, p_lo, p_hi in spherex():
        dx = 0.9 if lam < 2 else 1.11
        ax2.plot([t * dx] * 2, [p_lo, p_hi], color=C1, lw=2.2, alpha=0.35, solid_capstyle="butt")
        if exc > err:
            ax2.errorbar([t * dx], [exc], yerr=err, fmt="^", color=C1, ms=3.5, **EB)
        else:
            lim = max(exc, 0.0) + 2 * err
            ax2.errorbar([t * dx], [lim], yerr=0.3 * lim, uplims=True, fmt="^", mfc="white", color=C1,
                         ms=3.5, **EB)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(30, 1.5e6)
    ax2.set_ylim(0.05, 5e3)
    ax2.set_xlabel("Time since trigger (s)")
    ax2.set_ylabel(r"Flux density ($\mu$Jy)")
    ax2.text(0.04, 0.05, "(b) UV, optical, near-IR", transform=ax2.transAxes, bbox=style.LABEL_BOX)
    k = dict(ls="none", ms=3)
    h2 = [Line2D([], [], marker="o", color=style.INK, label="$u$", **k),
          Line2D([], [], marker="s", color=style.INK, label="white, clear, $r$, $R$", **k),
          Line2D([], [], marker="D", color=style.INK, label="$z$", **k),
          Line2D([], [], marker="^", color=style.INK, label=r"SPHEREx 1.0–4.3 $\mu$m", **k),
          Line2D([], [], marker="s", color=C2, label="Image 2 (GCN)", **k),
          Line2D([], [], marker="s", mfc="white", color=C2, label="Image 2 + galaxy", **k),
          Line2D([], [], marker="s", mfc="white", color=C1, label=r"Image 2 $\times$ 2.64", **k),
          Patch(color=C1, alpha=0.15, lw=0, label=r"$u$: $\times$ 2.64, $\alpha$ = 0.85–1.75"),
          Line2D([], [], color=C1, lw=2.2, alpha=0.35, label="SPHEREx prediction"),
          Line2D([], [], marker="s", color=C1, label="Image 1 (Nov.)", **k)]
    ax2.legend(handles=h2, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, columnspacing=0.8,
               handletextpad=0.4, **style.LEGEND)
    fig.tight_layout(w_pad=1.2)
    style.save(fig, "afterglow")
    for row in lc:
        print(f"  T0+{row[0]:9.0f} s  {int(row[3]):4d} ev  {row[4]:.2e} +- {row[5]:.1e} ct/s")
    print("  Source 4:", {k: tuple(f"{x:.2e}" for x in v) for k, v in s4.items()},
          f"prediction at {t_s4:.0f} s: {MU * fit['rate_at_tmid']:.2e}")
    for row in spherex():
        print("  SPHEREx t = {:.2f} h, {:.2f} um: {:+.0f} +- {:.0f} uJy, predicted {:.0f}-{:.0f}".format(
            row[0] / 3600, *row[1:]))
    print("  u prediction at 10.05 h:", [f"{MU * fu * (U_NOV[2] / tu) ** -a:.2f}" for a in ALPHAS],
          "uJy; excess", f"{float(ujy(U_NOV[0])):.2f}")


if __name__ == "__main__":
    main()
