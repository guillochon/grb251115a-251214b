"""Six-epoch image cutouts of the field. Writes paper/figures/cutouts.pdf.

    uv run python paper/figures/make_cutouts.py

Lays out the six composite cutouts displayed on the skydex finding page
(analysis/skydex/assets/finding/cutout_comp_*.webp, built afterward by J. Wolk with
analysis/skydex/finding/make_composite_cutouts.py from Legacy Survey DR10, Swift-UVOT and
ZTF images). Each is 480 px at 0.05 arcsec/px (24 arcsec on a side), north up, east left,
centered on the galaxy at (R.A., Decl.) = (330.210672, -9.162801) deg. The panel titles are
the finding's labels. This script does not redo the imaging; it only arranges the published
frames, labels the axes with offsets from the center, and draws a scale bar.
"""

from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import style
from astropy.cosmology import FlatLambdaCDM
from matplotlib.ticker import MultipleLocator
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "analysis/skydex/assets/finding"
PANELS = [
    ("cutout_comp_1_preburst_ls.webp", "Before, LS DR10"),
    ("cutout_comp_2_burst1_nov15.webp", "Nov 15, UVOT $u$"),
    ("cutout_comp_3_quiet_dec13_ztf.webp", "Dec 13, ZTF $r$"),
    ("cutout_comp_4_burst2_dec14_peak.webp", "Dec 14 +63 s, UVOT"),
    ("cutout_comp_5_burst2_dec14_15m.webp", "Dec 14 +15 min, UVOT"),
    ("cutout_comp_6_postburst_dec15.webp", "Dec 15, UVOT $u$"),
]

# Grid of make_composite_cutouts.py: 480 px of 0.05", column 0 east, row 0 north.
FOV = 24.0  # arcsec
HALF = FOV / 2
EXTENT = (HALF, -HALF, -HALF, HALF)  # (left, right, bottom, top) in (Delta alpha cos delta, Delta delta)

# Scale bar: 5" and its projected length at the galaxy's photometric redshift (Section 1).
BAR = 5.0  # arcsec
Z_GAL = 0.70
COSMO = FlatLambdaCDM(H0=70, Om0=0.3)
KPC_PER_ARCSEC = (COSMO.kpc_proper_per_arcmin(Z_GAL).to(u.kpc / u.arcsec)).value
BAR_KPC = BAR * KPC_PER_ARCSEC

style.apply()
fig, axes = plt.subplots(2, 3, figsize=(style.PAGE, 0.73 * style.PAGE), sharex=True, sharey=True)
for ax, (fn, title) in zip(axes.flat, PANELS, strict=True):
    img = np.asarray(Image.open(SRC / fn).convert("RGB"))
    assert img.shape[:2] == (480, 480), fn
    ax.imshow(img, extent=EXTENT, origin="upper", interpolation="nearest", rasterized=True)
    ax.set_xlim(HALF, -HALF)
    ax.set_ylim(-HALF, HALF)
    ax.set_title(title)
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(1))
    ax.tick_params(which="both", color="white")

    # Scale bar in the lower right (west) corner.
    x0, y0 = -HALF + 1.2, -HALF + 1.6
    ax.plot([x0 + BAR, x0], [y0, y0], color="white", lw=1.4, solid_capstyle="butt")
    ax.text(x0 + BAR / 2, y0 + 0.6, f'{BAR:.0f}$^{{\\prime\\prime}}$ = {BAR_KPC:.0f} kpc',
            color="white", ha="center", va="bottom", fontsize=style.LABEL_SIZE)

for ax in axes[-1]:
    ax.set_xlabel(r"$\Delta\alpha\,\cos\delta$ (arcsec)")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$\Delta\delta$ (arcsec)")

fig.subplots_adjust(wspace=0.05, hspace=0.14)
print(f"scale: {KPC_PER_ARCSEC:.3f} kpc/arcsec at z = {Z_GAL}; {BAR:.0f}\" = {BAR_KPC:.1f} kpc")
style.save(fig, "cutouts")
