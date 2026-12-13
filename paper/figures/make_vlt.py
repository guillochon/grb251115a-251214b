"""VLT images and spectra of GRB 251214B and the galaxy. Writes paper/figures/vlt.pdf.

    uv run python analysis/fetch_vlt.py      # once: ESO archive and Gaia, to data/raw/
    uv run python analysis/vlt_images.py     # registered cutouts and binned spectra
    uv run python paper/figures/make_vlt.py

Reads analysis/output/vlt_cutouts.fits and analysis/output/vlt_spectra.csv. All data are
public in the ESO archive, from the programmes 114.27PZ.015 (X-shooter) and 114.27PZ.016
(FORS2).

Top: X-shooter acquisition camera z' (2025 Dec 15, 3 x 20 s, median of the three frames) and
FORS2 I_BESS (2026 Apr 23, 2 x 60 s, mean of the two frames), each registered to Gaia DR4 and
resampled onto 0.1 arcsec cells, north up and east left, as offsets from the galaxy center
(LS DR10) at (R.A., Decl.) = (330.210672, -9.162801) deg. Each image is smoothed for display
with a Gaussian of sigma SMOOTH (FWHM 0.24 arcsec, well below the PSF), divided by its own
sky noise sigma (after smoothing, measured more than 3 arcsec from the center) and shown with an asinh stretch softened at SOFT sigma, from -2 sigma (white)
to the panel's HI (black). Marks, as in make_cutouts.py: the UVOT afterglow of GRB 251214B
(GCN 43105; orange ticks from the west and south), the candidate Image 1 excess at 0.379, 0.969
arcsec east and north of the afterglow (blue ticks from the north and east) and the galaxy
center (green ticks from the east and south). The ticks stop short of the positions. The FORS2
panel shows the nominal 1.01 arcsec slit of the FORS2 spectrum (PA -50 deg, center from the
FITS header keywords INS SLIT RA/DEC; grey dashed lines).

Bottom: the pipeline-reduced, flux-calibrated 1D spectra of the ESO archive in
inverse-variance weighted bins (X-shooter UVB and VIS 20 A, NIR 50 A; FORS2 14 A). X-shooter:
2025 Dec 15, 2 x 600 s per arm, 15.7 hr after GRB 251214B (afterglow and galaxy in the slit).
FORS2: 2026 Apr 23, 2,760 s, grism 300I with OG590. The grey band is the 1 sigma error of the
bins. Shaded columns: strong telluric absorption (the bands masked in
analysis/xshooter_absorption.py). Dotted lines on the FORS2 spectrum: Ca II K and H, the G
band, H beta and Mg b at z = 0.70, the photometric redshift of the galaxy.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import style
from astropy.io import fits
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MultipleLocator
from scipy.ndimage import gaussian_filter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/output"

RA0, DEC0 = 330.210672, -9.162801  # galaxy center (LS DR10); the cutouts are centered here
COSD = np.cos(np.deg2rad(DEC0))
AG = (330.21053, -9.16290)  # UVOT afterglow of GRB 251214B, GCN 43105
IMG1_FROM_AG = (0.379, 0.969)  # arcsec east, north of AG: Image 1 (as in make_cutouts.py)
SLIT = (330.2107, -9.162692, -50.0, 1.01)  # FORS2 slit: RA, Dec, PA (deg), width (arcsec), FITS header


def offsets(ra, dec):
    return (ra - RA0) * COSD * 3600.0, (dec - DEC0) * 3600.0


AG_XY = offsets(*AG)
IMG1_XY = (AG_XY[0] + IMG1_FROM_AG[0], AG_XY[1] + IMG1_FROM_AG[1])
SHOW = 3.5  # arcsec: half-width of the image panels
LO, SOFT = -3.0, 5.0
HI = 10.0  # sigma (black)
SMOOTH = 0.1  # arcsec: Gaussian sigma of the display smoothing (FWHM 0.24", well below the PSF)

# Strong telluric absorption bands (observed A), as in analysis/xshooter_absorption.py
TELLURIC = [(6860, 6960), (7160, 7340), (7590, 7710), (8120, 8350), (8940, 9850),
            (11000, 11600), (13000, 15000), (17800, 19800)]
Z_LINES = 0.70
LINES = [("K", 3933.66), ("H", 3968.47), ("G", 4304.4), (r"H$\beta$", 4861.33), ("Mg$\\,b$", 5175.0)]  # air, A

style.apply()
C1, C2, CG = style.PALETTE[0], style.PALETTE[1], style.PALETTE[2]


def tick(ax, xy, direction, color, gap=0.45, length=0.9):
    ex, ny = direction
    ax.plot([xy[0] + ex * gap, xy[0] + ex * (gap + length)], [xy[1] + ny * gap, xy[1] + ny * (gap + length)],
            color=color, lw=1.0, solid_capstyle="butt")


def image_panel(ax, hdu, label, hi):
    img, h = hdu.data.astype(float), hdu.header
    half, step = h["HALF"], h["STEP"]
    rr = np.hypot(*np.meshgrid(np.arange(img.shape[1]) * step - half, np.arange(img.shape[0]) * step - half))
    sm = gaussian_filter(np.nan_to_num(img), SMOOTH / step)
    far = sm[rr > 3.0]
    z = sm / (1.4826 * np.median(np.abs(far - np.median(far))))
    ext = [half + step / 2, -half - step / 2, -half - step / 2, half + step / 2]
    ax.imshow(np.arcsinh(np.clip(z, LO, None) / SOFT), origin="lower", extent=ext, cmap="gray_r",
              vmin=np.arcsinh(LO / SOFT), vmax=np.arcsinh(hi / SOFT), interpolation="nearest", rasterized=True)
    ax.set_xlim(SHOW, -SHOW)
    ax.set_ylim(-SHOW, SHOW)
    ax.set_aspect("equal")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MultipleLocator(1))
        axis.set_minor_locator(MultipleLocator(0.5))
    ax.text(0.03, 0.97, label, transform=ax.transAxes, ha="left", va="top", fontsize=style.LABEL_SIZE,
            bbox=style.LABEL_BOX)
    ax.text(0.97, 0.03, f"PSF FWHM {h['PSFFWHM']:.2f}$^{{\\prime\\prime}}$", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=style.LABEL_SIZE, bbox=style.LABEL_BOX)
    tick(ax, AG_XY, (-1, 0), C2)
    tick(ax, AG_XY, (0, -1), C2)
    tick(ax, IMG1_XY, (0, 1), C1)
    tick(ax, IMG1_XY, (1, 0), C1)
    tick(ax, (0.0, 0.0), (1, 0), CG)
    tick(ax, (0.0, 0.0), (0, -1), CG)
    ax.set_xlabel(r"$\Delta\alpha\,\cos\delta$ (arcsec)")
    print(f"{label.splitlines()[0]:24s} peak within 1.5\" = {np.nanmax(z[rr < 1.5]):.1f} sigma (smoothed)")


def slit(ax):
    ra, dec, pa, width = SLIT
    c = np.array(offsets(ra, dec))
    along = np.array([np.sin(np.radians(pa)), np.cos(np.radians(pa))])  # (east, north)
    perp = np.array([along[1], -along[0]])
    for s in (-0.5, 0.5):
        p0, p1 = c + s * width * perp - 10 * along, c + s * width * perp + 10 * along
        ax.plot([p0[0], p1[0]], [p0[1], p1[1]], color=style.MUTED, lw=0.7, ls=(0, (3, 2)))
    ax.text(0.03, 0.03, "FORS2 slit", transform=ax.transAxes, ha="left", va="bottom",
            fontsize=style.LABEL_SIZE, color=style.MUTED, bbox=style.LABEL_BOX)


def read_spectra():
    rows = list(csv.DictReader((OUT / "vlt_spectra.csv").open()))
    out = {}
    for r in rows:
        out.setdefault((r["instrument"], r["arm"]), []).append(
            (float(r["wave_A"]), float(r["flux_1e-17cgs"]), float(r["err_1e-17cgs"])))
    return {k: np.array(v) for k, v in out.items()}


def shade_telluric(ax, lo, hi):
    for a, b in TELLURIC:
        if b > lo and a < hi:
            ax.axvspan(a, b, color=style.MUTED, alpha=0.15, lw=0, zorder=0)


def spectrum(ax, s, color=style.INK):
    w, f, e = s.T
    ax.fill_between(w, f - e, f + e, step="mid", color=style.MUTED, alpha=0.35, lw=0)
    ax.step(w, f, where="mid", color=color, lw=0.6)


fig = plt.figure(figsize=(style.PAGE, 0.8 * style.PAGE))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 0.62], hspace=0.28, wspace=0.18)

cut = fits.open(OUT / "vlt_cutouts.fits")
ax_x = fig.add_subplot(gs[0, 0])
hx = cut["XSHOOTER_ZPRIME"].header
image_panel(ax_x, cut["XSHOOTER_ZPRIME"],
            f"X-shooter $z'$, 2025 Dec 15\n{hx['NFRAMES']} $\\times$ {hx['TEXP'] / hx['NFRAMES']:.0f} s", hi=HI)
ax_x.set_ylabel(r"$\Delta\delta$ (arcsec)")
ax_f = fig.add_subplot(gs[0, 1])
hf = cut["FORS2_I"].header
image_panel(ax_f, cut["FORS2_I"],
            f"FORS2 $I$, 2026 Apr 23\n{hf['NFRAMES']} $\\times$ {hf['TEXP'] / hf['NFRAMES']:.0f} s", hi=HI)
slit(ax_f)
ax_f.set_ylabel(r"$\Delta\delta$ (arcsec)")

sp = read_spectra()
# X-shooter, three arms
ax = fig.add_subplot(gs[1, 0])
for arm, (lo, hi) in {"UVB": (3200, 5560), "VIS": (5560, 10100), "NIR": (10100, 20500)}.items():
    s = sp[("XSHOOTER", arm)]
    s = s[(s[:, 0] > lo) & (s[:, 0] < hi)]
    spectrum(ax, s)
ax.set_xscale("log")
ax.set_xlim(3200, 20500)
ax.set_xticks([4000, 6000, 8000, 10000, 15000, 20000])
ax.set_xticklabels(["4000", "6000", "8000", "10000", "15000", "20000"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())
shade_telluric(ax, 3200, 20500)
ax.set_ylim(-0.25, 0.85)
ax.axhline(0, color=style.MUTED, lw=0.5)
ax.set_xlabel("Observed wavelength (Å)")
ax.set_ylabel(r"$f_\lambda$ ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
ax.set_title(r"X-shooter, 2025 Dec 15, 2 $\times$ 600 s: afterglow + galaxy", fontsize=style.LABEL_SIZE)

# FORS2
ax = fig.add_subplot(gs[1, 1])
s = sp[("FORS2", "300I")]
s = s[(s[:, 0] > 6100) & (s[:, 0] < 9950)]
spectrum(ax, s)
ax.set_xlim(6100, 9950)
shade_telluric(ax, 6100, 9950)
ax.set_ylim(-0.2, 0.75)
ax.axhline(0, color=style.MUTED, lw=0.5)
for name, lam in LINES:
    x = lam * (1 + Z_LINES)
    ax.axvline(x, color=C1, lw=0.6, ls=":")
    ax.text(x + (-15 if name == "K" else 15), 0.70, name, ha="right" if name == "K" else "left", va="top",
            fontsize=style.LABEL_SIZE - 1, color=C1)
ax.xaxis.set_major_locator(MultipleLocator(1000))
ax.xaxis.set_minor_locator(MultipleLocator(200))
ax.set_xlabel("Observed wavelength (Å)")
ax.set_title("FORS2, 2026 Apr 23, 2,760 s: galaxy (dotted: lines at $z = 0.70$)", fontsize=style.LABEL_SIZE)

print(f"afterglow at {AG_XY[0]:+.2f}, {AG_XY[1]:+.2f}; Image 1 at {IMG1_XY[0]:+.2f}, {IMG1_XY[1]:+.2f} arcsec")
style.save(fig, "vlt")
