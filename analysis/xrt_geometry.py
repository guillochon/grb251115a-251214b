"""Conditional XRT area and aperture tests. No assumption of independent apertures.

GCN 42733 provides six disjoint disks. The angular test rotates the December
position at fixed LAT offset. The empirical count test uses the one saved
November event file and exposure map. No catalog-wide XRT correction.
"""
import json
import math

import numpy as np
import xrt_source4 as x
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

# GCN 42733, sources 1, 2, 3, 4, 6 and 7. Exclude the previously catalogued source.
SOURCES = SkyCoord([330.1753, 330.0683, 330.0530, 330.2127, 329.7737, 329.8892],
                   [-9.3644, -9.4681, -9.1976, -9.1608, -8.8965, -8.9944], unit="deg")
RADII = np.array([8.5, 8.6, 5.8, 14.1, 5.6, 6.6])
LAT = SkyCoord(330.18, -9.18, unit="deg")
SCALE = 180 * 3600 / np.pi


def intersection(a, b, d):
    """Area of intersection of circles on a local tangent plane."""
    if d >= a+b:
        return 0.0
    if d <= abs(a-b):
        return math.pi * min(a, b)**2
    u = (d*d + a*a - b*b)/(2*d)
    return a*a*math.acos(u/a) + b*b*math.acos((d-u)/b) - d*math.sqrt(a*a-u*u)


def conditional(center):
    distances = center.separation(SOURCES).arcsec
    rho = center.separation(x.AFTERGLOW).arcsec
    # Spherical cosine rule in haversines gives allowed azimuth on the ring.
    z = (np.sin(RADII/(2*SCALE))**2 - np.sin((distances-rho)/(2*SCALE))**2) / (
        np.sin(distances/SCALE)*np.sin(rho/SCALE))
    angle = 2*np.arcsin(np.sqrt(np.clip(z, 0, 1)))/np.pi
    out = dict(offset_arcsec=float(rho), ring_hit=float(angle.sum()))
    for label, radius in [("LAT90", 1296), ("overlap", (0.36+0.00053)*math.sqrt(2)*3600), ("central", rho)]:
        a = sum(intersection(radius, r, d) for r, d in zip(RADII, distances, strict=True))
        out[label] = float(a/(math.pi*radius**2))
    return out


def frame(sky):
    return np.ascontiguousarray(sky.cartesian.xyz.value.T)


def tile(d, sub):
    """Deterministic subpixel quadrature over centers of comparable exposure."""
    expo = d["expo"]
    w = x.WCS(expo.header)
    selected = (d["pi"] >= 30) & (d["pi"] <= 1000)
    photons = cKDTree(frame(d["sky"][selected]))
    cut = x.aperture(d, x.AFTERGLOW, 25, x.BANDS["0.3-10 keV"])[0]
    ys, xs = np.where(expo.data >= 0.9 * x.exposure_at(expo, x.AFTERGLOW))
    offaxis = d["point"].separation(x.AFTERGLOW).arcsec
    results = {}
    hit_radius = x.AFTERGLOW.separation(LAT).arcsec
    for dy in (np.arange(sub)+0.5)/sub-0.5:
        for dx in (np.arange(sub)+0.5)/sub-0.5:
            coords = w.pixel_to_world(xs+dx, ys+dy)
            pts = frame(coords)
            dist = coords.separation(LAT).arcsec
            near = coords.separation(x.AFTERGLOW).arcsec < 60
            off = np.abs(coords.separation(d["point"]).arcsec - offaxis)
            in_source = np.zeros(len(pts), bool)
            for source, r in zip(SOURCES, RADII, strict=True):
                in_source |= np.sum((pts-frame(source))**2, axis=1) <= (2*np.sin(r/(2*SCALE)))**2
            counts = photons.query_ball_point(pts, 2*np.sin(25/(2*SCALE)), return_length=True)
            for label, mask in [("tile", dist <= 1296), ("offaxis", (dist <= 1296) & (off <= 120)),
                                ("central", dist <= hit_radius)]:
                val = results.setdefault(label, np.zeros(5, dtype=int))
                val += [mask.sum(), (mask & in_source).sum(), (mask & (counts >= cut)).sum(),
                        (mask & ~near).sum(), (mask & ~near & (counts >= cut)).sum()]
    return {k: dict(area_arcmin2=float(n*(abs(w.wcs.cdelt[0])*60/sub)**2), disk_fraction=float(a/n),
                    count_fraction=float(b/n), count_fraction_outside_60=float(c/m))
            for k, (n, a, b, m, c) in results.items()}


if __name__ == "__main__":
    d = x.load("00021874001")
    data = {"LAT": conditional(LAT),
            "alternate_center": conditional(SkyCoord(330.175, -9.181, unit="deg")),
            "pixel": tile(d, 1), "quarter_pixel": tile(d, 4)}
    s = json.dumps(data, indent=2)
    (x.ROOT / "analysis/output/xrt_geometry.json").write_text(s+"\n")
    print(s)
