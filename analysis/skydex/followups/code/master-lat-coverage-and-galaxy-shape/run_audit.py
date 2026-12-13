#!/usr/bin/env python3
"""Run the coverage checks and the galaxy-shape fits, then draw the summary figure.

  uv run --with astropy --with numpy --with scipy --with matplotlib --with pillow \
      python3 run_audit.py [--cache DIR] [--fig OUT.webp] [--n-null 400] [--figure-only]

Downloads about 30 MB of public data into the cache directory (default: a folder in the
system temp directory) and takes roughly 15 minutes, most of it the blank-sky injection test.
"""
import argparse, io, json, os, sys, tempfile
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coverage_checks, galaxy_shape                                # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#dddddd"
C_GBLUE, C_RED, C_AG, C_IM1 = "#257de0", "#f47230", "#00b894", "#f2a600"     # g-band light, red-light centre, GRB 251214B, GRB 251115A


def ellipse(c, a, q, pa, n=200):
    t = np.linspace(0, 2 * np.pi, n); p = np.radians(pa)
    return (c[0] + a * np.cos(t) * np.sin(p) + a * q * np.sin(t) * np.cos(p),
            c[1] + a * np.cos(t) * np.cos(p) - a * q * np.sin(t) * np.sin(p))


def figure(gal, cov, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from PIL import Image
    from scipy import ndimage as ndi
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "text.color": INK, "axes.linewidth": 0.7, "font.family": "DejaVu Sans"})
    halo = [pe.withStroke(linewidth=2.6, foreground="white")]
    ls, f2, geo = gal["ls"], gal["fors2"], gal["geometry"]
    ag = ls["afterglow"]; im1 = galaxy_shape.tangent(*galaxy_shape.IMAGE1); im1e = galaxy_shape.IMAGE1_ERR
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.6))

    def cutout(ax, im, pix, cx, cy, title, smooth, centre, centre_label):
        im = np.array(im, float); n = im.shape[0]
        sig = 1.4826 * np.median(np.abs(im[:8].ravel() - np.median(im[:8])))
        d = ndi.gaussian_filter(im, smooth) if smooth else im
        ext = [(cx + 0.5) * pix, -(n - 0.5 - cx) * pix, -(cy + 0.5) * pix, (n - 0.5 - cy) * pix]
        ax.imshow(d, origin="lower", cmap="gray_r", extent=ext, interpolation="nearest", vmin=-3 * sig / (1 + 2.5 * smooth), vmax=d.max() * 1.05)
        ax.set_xlim(3.2, -3.2); ax.set_ylim(-3.2, 3.2); ax.set_aspect("equal")
        ax.set_title(title, loc="left", fontsize=10.5, color=INK)
        ax.set_xlabel("offset east (arcsec)"); ax.set_ylabel("offset north (arcsec)")
        ax.errorbar([im1[0]], [im1[1]], xerr=[im1e[0]], yerr=[im1e[1]], fmt="s", ms=7, color=C_IM1, mec="white", mew=0.8, elinewidth=1.4, capsize=0, zorder=5, path_effects=halo)
        ax.plot(*centre, "P", ms=10, color=C_RED, mec="white", mew=0.9, zorder=6)
        ax.plot(*ag, "X", ms=10, color=C_AG, mec="white", mew=0.9, zorder=7)
        ax.plot([2.9, 1.9], [-2.85, -2.85], color=INK, lw=2); ax.text(2.4, -2.7, '1"', ha="center", va="bottom", fontsize=9, path_effects=halo)
        ax.text(-2.95, -2.6, "N up, E left", ha="right", va="center", fontsize=8.5, color=INK, path_effects=halo)
        return centre_label

    cz = ls["cen"]["z"][:2]; cg = ls["cen"]["g"]
    cx, cy = ls["stamp_centre"]
    cutout(axs[0, 0], ls["stamps"]["g"], galaxy_shape.PIX, cx, cy, "a  Legacy Survey g (before either burst)", 1.0, cz, "z")
    axs[0, 0].errorbar([cg[0]], [cg[1]], xerr=[ls["null"]["rms"][0]], yerr=[ls["null"]["rms"][1]], fmt="o", ms=9, color=C_GBLUE, mec="white", mew=0.9,
                       elinewidth=1.6, zorder=8, path_effects=halo)
    cutout(axs[0, 1], ls["stamps"]["z"], galaxy_shape.PIX, cx, cy, "b  Legacy Survey z (before either burst)", 0.0, cz, "z")
    axs[0, 1].plot(*ellipse(ls["m0"]["centre"], ls["m0"]["re"], ls["m0"]["q"], ls["m0"]["pa"]), color=C_RED, lw=1.6, path_effects=halo)
    axs[0, 1].text(3.0, 2.95, f"ellipse: fitted half-light shape, b/a = {ls['m0']['q']:.2f}", color=INK, fontsize=9, ha="left", va="top", path_effects=halo)
    cutout(axs[0, 2], f2["stamp"], f2["step"], 20, 20, "c  VLT/FORS2 I, 2026-04-23 (afterglow gone)", 0.0, f2["centre"], "I")
    axs[0, 2].plot(*ellipse(f2["centre"], f2["re"], f2["q"], f2["pa"]), color=C_RED, lw=1.6, path_effects=halo)
    axs[0, 2].plot(*ellipse(f2["centre"], f2["re"], galaxy_shape.PARENT_Q, galaxy_shape.PARENT_PA), color=INK, lw=1.2, ls=(0, (4, 3)), path_effects=halo)
    axs[0, 2].text(3.0, 2.95, f"solid: fitted shape, b/a = {f2['q']:.2f}\ndashed: parent's b/a = {galaxy_shape.PARENT_Q}", color=INK, fontsize=9, ha="left", va="top", path_effects=halo)
    h = [plt.Line2D([], [], marker="P", ls="", ms=9, color=C_RED, mec="white", label="red-light centre (z or I band)"),
         plt.Line2D([], [], marker="o", ls="", ms=8, color=C_GBLUE, mec="white", label="g-band centroid (error bar: blank-sky rms)"),
         plt.Line2D([], [], marker="X", ls="", ms=9, color=C_AG, mec="white", label="GRB 251214B afterglow (UVOT)"),
         plt.Line2D([], [], marker="s", ls="", ms=7, color=C_IM1, mec="white", label="parent's Nov 15 UVOT source (\"Image 1\")")]
    axs[0, 0].legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 1.09), ncol=4, frameon=False, fontsize=9.5, handletextpad=0.3, columnspacing=1.6)

    # d: centroid-shift null
    ax = axs[1, 0]
    sh = np.array(ls["null"]["shifts"]); dE, dN = ls["shift"]
    ax.scatter(sh[:, 0], sh[:, 1], s=9, color="#9c9c9c", lw=0, label=f"model injected at {len(sh)} blank-sky positions")
    ax.plot([dE], [dN], "o", ms=10, color=C_GBLUE, mec="white", mew=1.0, zorder=5)
    ax.text(dE - 0.05, dN, f"observed g − z shift\n{np.hypot(dE, dN):.2f}\" ({ls['null']['sigma']:.1f}σ)", fontsize=9.5, ha="left", va="center")
    u = np.array(ag) - np.array(cz); u = u / np.hypot(*u)
    ax.annotate("", xy=tuple(0.42 * u), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=C_AG, lw=1.6))
    ax.text(0.42 * u[0], 0.42 * u[1] - 0.04, "towards the afterglow", color=INK, fontsize=9, ha="center", va="top")
    ax.axhline(0, color=GRID, lw=0.8, zorder=0); ax.axvline(0, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(0.62, -0.62); ax.set_ylim(-0.62, 0.62); ax.set_aspect("equal")
    ax.set_xlabel("g − z centroid shift east (arcsec)"); ax.set_ylabel("g − z centroid shift north (arcsec)")
    ax.set_title("d  Is the g-band offset real?", loc="left", fontsize=10.5)
    ax.legend(loc="lower left", frameon=False, fontsize=9, handletextpad=0.2, borderaxespad=0.6)

    # e: MASTER footprint
    ax = axs[1, 1]
    ax.set_title("e  MASTER frame 80–101 s after GRB 251115A", loc="left", fontsize=10.5)
    if cov.get("master"):
        m = cov["master"]; c = np.array(m["corners_first"] + [m["corners_first"][0]])
        ax.fill(c[:, 0], c[:, 1], color="#efefef", zorder=0); ax.plot(c[:, 0], c[:, 1], color=INK, lw=1.4)
        t = np.linspace(0, 2 * np.pi, 200)
        ax.plot(330.18 + 0.36 * np.cos(t) / np.cos(np.radians(9.18)), -9.18 + 0.36 * np.sin(t), color=C_IM1, lw=1.6)
        ax.text(330.18, -9.60, "Fermi-LAT 90% region\nof GRB 251115A", ha="center", va="top", fontsize=9)
        ax.text(331.15, -9.27, "drawn frame edge", fontsize=9, ha="left", va="top")
        ax.plot([coverage_checks.RA0], [coverage_checks.DEC0], "X", ms=11, color=C_AG, mec="white", mew=0.9, zorder=6)
        ax.annotate(f"GRB 251214B position:\n{m['gap_arcmin']:.1f}′ outside the drawn edge", (coverage_checks.RA0, coverage_checks.DEC0),
                    xytext=(330.2, -8.52), fontsize=9.5, ha="left", va="top", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8, shrinkB=7))
        ax.text(331.15, -8.27, "inside the frame (limits 18.6, 19.0 mag)", fontsize=9, ha="left", va="top", color=INK)
        ax.set_xlim(331.2, 329.2); ax.set_ylim(-10.15, -8.2); ax.set_aspect(1 / np.cos(np.radians(9.2)))
        ax.set_xticks([331.0, 330.5, 330.0, 329.5]); ax.set_yticks([-10.0, -9.5, -9.0, -8.5])
    else:
        ax.text(0.5, 0.5, "MASTER map not available", transform=ax.transAxes, ha="center")
    ax.set_xlabel("RA (deg)"); ax.set_ylabel("Dec (deg)"); ax.grid(color=GRID, lw=0.6)

    # f: LAT off-axis angle
    ax = axs[1, 2]
    ax.set_title("f  Angle of the target from the Fermi-LAT axis", loc="left", fontsize=10.5)
    if cov.get("lat"):
        for name, col in (("GRB 251115A", C_IM1), ("GRB 251214B", C_AG)):
            d = cov["lat"][name]; t = np.array(d["t"]); th = np.array(d["theta"])
            ax.plot(t, th, color=col, lw=2)
            if d["photons"]:
                pt = np.array([p[0] for p in d["photons"]])
                ax.plot(pt, np.interp(pt, t, th), "o", ms=7, color=col, mec="white", mew=0.9, zorder=5)
        ax.axhline(70, color=INK2, lw=0.9, ls=(0, (4, 3)))
        ax.text(1500, 72, "approximate edge of the LAT field of view", fontsize=8.5, color=INK, ha="center", va="bottom")
        ax.text(-240, 5, "GRB 251115A\ndots: LAT photons\n>100 MeV within 2°", fontsize=9, ha="left", va="bottom")
        ax.text(2960, 158, "GRB 251214B\nnever in view;\nno LAT photons\nwithin 8°", fontsize=9, ha="right", va="top")
        ax.set_xlim(-300, 3000); ax.set_ylim(0, 170)
    ax.set_xlabel("time since burst onset (s)"); ax.set_ylabel("off-axis angle (deg)"); ax.grid(color=GRID, lw=0.6)
    for ax in axs.ravel():
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(rect=(0, 0, 1, 0.965), w_pad=1.6, h_pad=1.8)
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=100, facecolor="white"); plt.close(fig)
    im = Image.open(buf).convert("RGB")
    for quality in (88, 82, 76, 70, 62, 54):
        im.save(path, "WEBP", quality=quality, method=6)
        if os.path.getsize(path) <= 145_000:
            break
    print(f"figure written: {path} ({os.path.getsize(path)/1e3:.0f} kB, {im.size[0]}x{im.size[1]})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default=os.path.join(tempfile.gettempdir(), "skydex_grb251115a_audit"))
    ap.add_argument("--fig", default=None)
    ap.add_argument("--n-null", type=int, default=400)
    ap.add_argument("--figure-only", action="store_true", help="redraw the figure from results already in the cache")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    if a.figure_only:
        cov = json.load(open(f"{a.cache}/coverage_results.json")); gal = json.load(open(f"{a.cache}/galaxy_results.json"))
    else:
        print("##### coverage checks"); cov = coverage_checks.run(a.cache)
        print("\n##### galaxy shape and colour geometry"); gal = galaxy_shape.run(a.cache, a.n_null)
        cov = json.loads(json.dumps(cov, default=float)); gal = json.loads(json.dumps(gal, default=float))
    figure(gal, cov, a.fig or f"{a.cache}/coverage_and_galaxy_shape.webp")


if __name__ == "__main__":
    main()
