"""Positions of the two optical images and the galaxy. Writes paper/figures/astrometry.pdf.

    uv run python paper/figures/make_astrometry.py

Offsets (xi east, eta north, arcsec) from RA 330.21053, Dec -9.16290 (the UVOT position of
GCN 43105). Every value is quoted from a skydex page:
  finding   grb-251115a-251214b-lensed.md, Table 2, and results_summary.json (C. Buccellato)
  audit     vlt-uvot-astrometry-sie-audit.md (J. Wolk)
  shape     master-lat-coverage-and-galaxy-shape.md (J. Wolk)
Filled symbols: finding. Open symbols: audit. Ellipses: half-light shapes of the galaxy,
r_e = 0.70 arcsec, with the finding's b/a = 0.848 (dashed) and the shape audit's b/a = 0.44
(solid), both at position angle 47 deg east of north.
"""

import matplotlib.pyplot as plt
import style
from matplotlib.patches import Ellipse

style.apply()
fig, ax = plt.subplots(figsize=(style.COLUMN, 1.35 * style.COLUMN))

C1, C2, CL, CG = style.PALETTE[0], style.PALETTE[1], style.PALETTE[2], style.PALETTE[3]

# Image 2 (GRB 251214B afterglow)
ax.errorbar([0.170], [-0.106], xerr=0.049, yerr=0.049, fmt="o", color=C2, capsize=0, elinewidth=0.6,
            label="Image 2, UVOT")
ax.plot([0.170], [-0.181], "D", color=C2, label="Image 2, X-shooter")
ax.plot([0.134], [-0.110], "o", mfc="none", color=C2)
ax.plot([0.217], [-0.097], "D", mfc="none", color=C2)
# Image 1 (claimed counterpart of GRB 251115A)
ax.errorbar([0.379], [0.969], xerr=0.365, yerr=0.443, fmt="o", color=C1, capsize=0, elinewidth=0.6,
            label="Image 1, UVOT (primary)")
ax.errorbar([0.451], [0.794], xerr=0.331, yerr=0.407, fmt="o", mfc="none", color=C1, capsize=0,
            elinewidth=0.6, linestyle="none", label="Image 1, UVOT (check)")
# Galaxy centers
ax.plot([0.454], [0.293], "D", color=CL, label="Galaxy, X-shooter")
ax.plot([0.503], [0.355], "s", color=CL, label="Galaxy, FORS2 (primary)")
ax.plot([0.395], [0.118], "s", mfc="none", color=CL, label="Galaxy, FORS2 (check)")
ax.plot([0.505], [0.307], "^", color=CL, label="Galaxy, LS DR10")
ax.errorbar([0.661], [0.630], xerr=0.079, yerr=0.079, fmt="v", mfc="none", color=CG, capsize=0,
            elinewidth=0.6, label="LS $g$-band centroid")

# Half-light ellipses; matplotlib angle is counterclockwise from +x. On the sky with east to
# the left, PA east of north maps to angle = 90 - PA in (xi, eta) plotted with xi inverted.
for q, ls in [(0.848, "--"), (0.44, "-")]:
    a = 0.70
    ax.add_patch(Ellipse((0.505, 0.307), 2 * a, 2 * a * q, angle=90 - 47, fill=False, linestyle=ls,
                         color=CL, linewidth=0.7))

ax.set_xlim(1.6, -0.9)  # east to the left
ax.set_ylim(-0.9, 1.6)
ax.set_aspect("equal")
ax.set_xlabel(r"$\xi$ (arcsec, east)")
ax.set_ylabel(r"$\eta$ (arcsec, north)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, **{**style.LEGEND, "fontsize": 6})
style.save(fig, "astrometry")
