"""Six-epoch images of the field, each in its own pixels. Writes paper/figures/cutouts.pdf.

    uv run python analysis/fetch_cutout_images.py     # once: downloads to data/raw/cutout-images/
    uv run python paper/figures/make_cutouts.py

Every panel shows one instrument's own image, in its native pixels, with nothing added from
another survey:

  1. Legacy Survey DR10 r (pre-burst stack), 0.262 arcsec/px.
  2. Swift-UVOT u, ObsID 00021874001 extension 1 (2025 Nov 15, T0 + 9.9 to 10.2 hr after
     GRB 251115A, 1,039 s), 2x2 binned, 1.004 arcsec/px. The frame with the Image 1 excess.
  3. ZTF r, 2025 Dec 13 science image ztf_20251213085162_000391_zr_c10_o_q3 (30 s),
     1.01 arcsec/px.
  4. Swift-UVOT white, ObsID 01423875000 extension 1 (+64 to +214 s after the BAT trigger of
     GRB 251214B, 147 s), 0.502 arcsec/px.
  5. Swift-UVOT white, same ObsID, extension 5 (+14.6 to +17.1 min, 147 s), 0.502 arcsec/px.
  6. Swift-UVOT u, ObsID 01423875002 extensions 1-3 co-added (2025 Dec 15, +27.6 to +27.9 hr,
     885 s), 1.004 arcsec/px. Extensions 2 and 3 are resampled bilinearly onto the pixel grid
     of extension 1 (shifts of up to two pixels), then summed.

Times are from TSTART, TSTOP and TRIGTIME in the UVOT headers. Pixels are drawn where their
WCS puts them, as offsets from the galaxy center (LS DR10) at (R.A., Decl.) = (330.210672,
-9.162801) deg, north up and east left. There is no smoothing. The UVOT and ZTF frames keep their
pipeline astrometry (UVOT aspect-corrected, not tied to Gaia), good to about 0.5 arcsec, so the
marks below can sit up to one UVOT pixel off the corresponding source in those frames.

Stretch: each image is divided by its own sky noise sigma (sigma-clipped standard deviation of
the pixels within 30 arcsec of the center, outside 6 arcsec; the clipped median is the sky) and
shown with the same asinh stretch, softened at 3 sigma (nearly linear below that), from -2 sigma
(white) to +25 sigma (black). Noise therefore looks the same in every panel, and a 3 sigma pixel
has the same grey everywhere.

Marks: the UVOT afterglow of GRB 251214B (GCN 43105; orange ticks, south and west of it) and the
candidate Image 1 UVOT excess at 0.379, 0.969 arcsec east and north of that afterglow (primary
Gaia-tied solution of the skydex audit, as in make_astrometry.py; blue ticks, north and east of
it). The ticks point at the positions but stop short of them.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import style
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.wcs import WCS, FITSFixedWarning
from matplotlib.ticker import MultipleLocator
from scipy.ndimage import map_coordinates

warnings.simplefilter("ignore", FITSFixedWarning)

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/cutout-images"

RA0, DEC0 = 330.210672, -9.162801  # galaxy center (LS DR10)
COSD = np.cos(np.deg2rad(DEC0))
AG = (330.21053, -9.16290)  # UVOT afterglow of GRB 251214B, GCN 43105
IMG1_FROM_AG = (0.379, 0.969)  # arcsec east, north of AG: Image 1, primary solution (make_astrometry.py)


def offsets(ra, dec):
    """Tangent-plane offsets (arcsec east, arcsec north) from the galaxy center."""
    return (ra - RA0) * COSD * 3600.0, (dec - DEC0) * 3600.0


AG_XY = offsets(*AG)
IMG1_XY = (AG_XY[0] + IMG1_FROM_AG[0], AG_XY[1] + IMG1_FROM_AG[1])

FOV = 24.0  # arcsec
HALF = FOV / 2
SKY_IN, SKY_OUT = 6.0, 30.0  # arcsec: annulus for the sky level and noise

# Stretch, in units of each image's sky sigma.
LO, HI, SOFT = -2.0, 25.0, 3.0

# Scale bar: 5 arcsec at the galaxy's photometric redshift (Section 1).
BAR = 5.0
Z_GAL = 0.70
COSMO = FlatLambdaCDM(H0=70, Om0=0.3)
KPC_PER_ARCSEC = (COSMO.kpc_proper_per_arcmin(Z_GAL).to(u.kpc / u.arcsec)).value
BAR_KPC = BAR * KPC_PER_ARCSEC


def read(name, ext, plane=None):
    with fits.open(RAW / name) as hdul:
        hdu = hdul[ext]
        data = np.asarray(hdu.data, dtype=float)
        if plane is not None:
            data = data[plane]
        return data, WCS(hdu.header).celestial, hdu.header


def coadd(name, exts):
    """Sum UVOT extensions on the pixel grid of the first (bilinear resampling of the others)."""
    ref, wref, href = read(name, exts[0])
    total, texp = ref.copy(), href["EXPOSURE"]
    yy, xx = np.mgrid[: ref.shape[0], : ref.shape[1]]
    ra, dec = wref.pixel_to_world_values(xx, yy)
    for ext in exts[1:]:
        img, w, h = read(name, ext)
        px, py = w.world_to_pixel_values(ra, dec)
        total += map_coordinates(img, [py, px], order=1, mode="constant", cval=np.nan)
        texp += h["EXPOSURE"]
    return total, wref, texp


def pixel_offsets(data, w):
    """Cut the image to the field and return pixel-corner offsets and the values."""
    ny, nx = data.shape
    x0, y0 = w.world_to_pixel_values(RA0, DEC0)
    scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.0
    r = int(np.ceil((SKY_OUT + 2) / scale))
    i0, i1 = max(int(round(float(y0))) - r, 0), min(int(round(float(y0))) + r + 1, ny)
    j0, j1 = max(int(round(float(x0))) - r, 0), min(int(round(float(x0))) + r + 1, nx)
    sub = data[i0:i1, j0:j1]
    # Pixel centers and corners as sky offsets.
    yc, xc = np.mgrid[i0:i1, j0:j1]
    dx_c, dy_c = offsets(*w.pixel_to_world_values(xc, yc))
    yk, xk = np.mgrid[i0 - 0.5 : i1, j0 - 0.5 : j1]
    dx_k, dy_k = offsets(*w.pixel_to_world_values(xk, yk))
    return sub, (dx_c, dy_c), (dx_k, dy_k), scale


def sky_stats(sub, centers):
    rr = np.hypot(*centers)
    vals = sub[(rr > SKY_IN) & (rr < SKY_OUT) & np.isfinite(sub)]
    _, med, std = sigma_clipped_stats(vals, sigma=3.0, maxiters=10)
    return med, std


def asinh_sigma(z):
    return np.arcsinh(z / SOFT)


def uvot_times(name, exts):
    hs = [read(name, e)[2] for e in exts]
    trig = hs[0]["TRIGTIME"]
    return min(h["TSTART"] for h in hs) - trig, max(h["TSTOP"] for h in hs) - trig


# ---- the six panels -------------------------------------------------------------------------
panels = []

d, w, _ = read("ls_dr10_grz.fits", 0, plane=1)
panels.append(dict(data=d, wcs=w, label="LS DR10 $r$\npre-burst stack"))

nm = "sw00021874001uuu_sk.img.gz"
d, w, h = read(nm, 1)
t0, t1 = uvot_times(nm, [1])
panels.append(dict(data=d, wcs=w, label=(f"UVOT $u$, 2025 Nov 15\n"
                                         f"$T_0$+{t0 / 3600:.1f}–{t1 / 3600:.1f} hr, {h['EXPOSURE']:,.0f} s")))

d, w, h = read("ztf_20251213085162_zr_cutout.fits", 0)
panels.append(dict(data=d, wcs=w, label=f"ZTF $r$, 2025 Dec 13\n{h['EXPOSURE']:.0f} s"))

nm = "sw01423875000uwh_sk.img.gz"
for ext in (1, 5):
    d, w, h = read(nm, ext)
    t0, t1 = uvot_times(nm, [ext])
    when = f"+{t0:.0f}–{t1:.0f} s" if t1 < 600 else f"+{t0 / 60:.1f}–{t1 / 60:.1f} min"
    panels.append(dict(data=d, wcs=w, label=f"UVOT white, 2025 Dec 14\n$T_0${when}, {h['EXPOSURE']:.0f} s"))

nm = "sw01423875002uuu_sk.img.gz"
d, w, texp = coadd(nm, [1, 2, 3])
t0, t1 = uvot_times(nm, [1, 2, 3])
panels.append(dict(data=d, wcs=w, label=f"UVOT $u$, 2025 Dec 15\n$T_0$+{t0 / 3600:.1f}–{t1 / 3600:.1f} hr, {texp:.0f} s"))


# ---- figure ---------------------------------------------------------------------------------
def tick(ax, xy, direction, color, gap=0.55, length=1.3):
    """A short line pointing at xy from the given (east, north) unit direction."""
    ex, ny = direction
    ax.plot([xy[0] + ex * gap, xy[0] + ex * (gap + length)], [xy[1] + ny * gap, xy[1] + ny * (gap + length)],
            color=color, lw=0.8, solid_capstyle="butt")


style.apply()
fig, axes = plt.subplots(2, 3, figsize=(style.PAGE, 0.73 * style.PAGE), sharex=True, sharey=True)
C1, C2 = style.PALETTE[0], style.PALETTE[1]  # Image 1 blue, Image 2 orange, as in the astrometry figure

for ax, p in zip(axes.flat, panels, strict=True):
    sub, centers, corners, scale = pixel_offsets(p["data"], p["wcs"])
    sky, sig = sky_stats(sub, centers)
    z = (sub - sky) / sig
    ax.pcolormesh(corners[0], corners[1], asinh_sigma(np.clip(z, LO, None)), cmap="gray_r",
                  vmin=asinh_sigma(LO), vmax=asinh_sigma(HI), shading="flat", rasterized=True)
    ax.set_xlim(HALF, -HALF)
    ax.set_ylim(-HALF, HALF)
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(1))

    ax.text(0.03, 0.97, p["label"], transform=ax.transAxes, ha="left", va="top",
            fontsize=style.LABEL_SIZE, bbox=style.LABEL_BOX)
    ax.text(0.97, 0.97, f'{scale:.2f}$^{{\\prime\\prime}}$ px', transform=ax.transAxes, ha="right",
            va="top", fontsize=style.LABEL_SIZE, bbox=style.LABEL_BOX)

    # Afterglow (Image 2): ticks from the west and south. Image 1: ticks from the north and east.
    tick(ax, AG_XY, (-1, 0), C2)
    tick(ax, AG_XY, (0, -1), C2)
    tick(ax, IMG1_XY, (0, 1), C1)
    tick(ax, IMG1_XY, (1, 0), C1)

    # Scale bar in the lower right (west) corner.
    x0, y0 = -HALF + 1.2, -HALF + 1.6
    ax.plot([x0 + BAR, x0], [y0, y0], color=style.INK, lw=1.4, solid_capstyle="butt")
    ax.text(x0 + BAR / 2, y0 + 0.6, f'{BAR:.0f}$^{{\\prime\\prime}}$ = {BAR_KPC:.0f} kpc',
            ha="center", va="bottom", fontsize=style.LABEL_SIZE, bbox=style.LABEL_BOX)

    zc = z[np.hypot(*centers) < 3.0]
    print(f"{p['label'].splitlines()[0]:28s} {scale:.3f}\"/px  sky {sky:.4g}  sigma {sig:.4g}  "
          f"max within 3\" = {np.nanmax(zc):.1f} sigma")

for ax in axes[-1]:
    ax.set_xlabel(r"$\Delta\alpha\,\cos\delta$ (arcsec)")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$\Delta\delta$ (arcsec)")

fig.subplots_adjust(wspace=0.05, hspace=0.08)
print(f"afterglow at {AG_XY[0]:+.2f}, {AG_XY[1]:+.2f}; Image 1 at {IMG1_XY[0]:+.2f}, {IMG1_XY[1]:+.2f} arcsec")
print(f"scale: {KPC_PER_ARCSEC:.3f} kpc/arcsec at z = {Z_GAL}; {BAR:.0f}\" = {BAR_KPC:.1f} kpc")
style.save(fig, "cutouts")
