"""Small VLT image cutouts and binned spectra of GRB 251214B for paper/figures/make_vlt.py.

Inputs (analysis/fetch_vlt.py downloads them from the ESO archive):
  X-shooter acquisition camera, 2025 Dec 15, z', 3 x 20 s   (114.27PZ.015)
  FORS2 I_BESS, 2026 Apr 23, 2 x 60 s, CHIP1                 (114.27PZ.016)
  FORS2 reduced 1D spectrum ADP.2026-05-06T09:59:03.073, 2,760 s, 300I+OG590, 1.0" slit
  X-shooter reduced 1D spectra ADP.2026-01-19T10:49:15.*, 2 x 600 s, UVB/VIS/NIR
  Gaia stars (data/raw/gaia-vlt-field/gaia.csv), proper motions applied to each epoch

Images. The frames are used as they come from the archive, without bias or flat-field
correction: the cutouts are a few arcsec across and only for display. In each frame the script
subtracts a smooth background (median filter), centroids the Gaia stars it can find, fits a
linear map from pixels to the tangent plane about the galaxy center (a similarity transform
for the small X-shooter field, a six-parameter affine map for FORS2, both with iterative
clipping), and resamples the frame onto a north-up, east-left grid of STEP arcsec. The
X-shooter frames are median-combined; the two FORS2 frames are averaged, taking the lower of
the two where they disagree by more than 6 sigma (cosmic rays). Each stack is scaled to
counts per second per grid cell and its sky noise is measured away from the target.
The PSF FWHM is the median of circular-Gaussian fits to the registration stars in the
individual frames.

Spectra. Inverse-variance weighted bins of the pipeline-reduced, flux-calibrated spectra
(pixels flagged by QUAL or with non-finite flux are dropped).

    uv run python analysis/vlt_images.py

Writes analysis/output/vlt_cutouts.fits (one image extension per instrument),
analysis/output/vlt_spectra.csv and analysis/output/vlt_images.txt.
"""

from __future__ import annotations

import csv
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.utils.exceptions import AstropyWarning
from astropy.wcs import WCS
from scipy import ndimage
from scipy.optimize import least_squares

warnings.simplefilter("ignore", category=AstropyWarning)

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
OUT = ROOT / "analysis/output"

RA_G, DEC_G = 330.210672, -9.162801  # galaxy center (LS DR10, as in make_cutouts.py)
COSD = np.cos(np.radians(DEC_G))
STEP = 0.1  # arcsec per grid cell
HALF = 5.0  # cutout half-width (arcsec)

XSH = dict(name="XSHOOTER_ZPRIME", dir=RAW / "eso-xshooter-acq-114.27PZ.015", glob="XSHOO.*.fits", epoch=2025.954,
           trim=0, search=30, model="similarity")
FORS = dict(name="FORS2_I", dir=RAW / "eso-fors2-114.27PZ.016", glob="FORS2.*.fits", epoch=2026.309,
            trim=5, search=20, model="affine")
FORS2_SPEC = RAW / "eso-fors2-114.27PZ.016/ADP.2026-05-06T09_59_03.073.fits"
XSH_SPEC = sorted((RAW / "eso-xshooter-114.27PZ.015").glob("ADP.*.fits"))
BIN_A = {"UVB": 20.0, "VIS": 20.0, "NIR": 50.0, "FORS2": 14.0}  # bin widths (A)


def tangent(ra, dec):
    """Offsets (east, north) in arcsec from the galaxy center."""
    return (np.asarray(ra) - RA_G) * COSD * 3600.0, (np.asarray(dec) - DEC_G) * 3600.0


def gaia(epoch: float):
    rows = list(csv.DictReader(line for line in (RAW / "gaia-vlt-field/gaia.csv").open() if not line.startswith("#")))
    out = []
    for r in rows:
        pmra = float(r["pmra"]) if r["pmra"] else 0.0
        pmdec = float(r["pmdec"]) if r["pmdec"] else 0.0
        dt = epoch - float(r["ref_epoch"])
        dec = float(r["dec"]) + pmdec * dt / 3.6e6
        ra = float(r["ra"]) + pmra * dt / 3.6e6 / np.cos(np.radians(dec))
        out.append((ra, dec, float(r["phot_g_mean_mag"])))
    return out


def centroid(img, x, y, sig=2.0, r=7):
    for _ in range(8):
        ix, iy = int(round(x)), int(round(y))
        s = img[iy - r:iy + r + 1, ix - r:ix + r + 1]
        if s.shape != (2 * r + 1, 2 * r + 1):
            return None
        yy, xx = np.mgrid[iy - r:iy + r + 1, ix - r:ix + r + 1]
        w = s * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sig ** 2))
        if w.sum() <= 0:
            return None
        x, y = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
    return x, y


def gauss_fwhm(img, x, y, r=8):
    ix, iy = int(round(x)), int(round(y))
    s = img[iy - r:iy + r + 1, ix - r:ix + r + 1]
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    res = least_squares(lambda p: (p[0] * np.exp(-((xx - p[1]) ** 2 + (yy - p[2]) ** 2) / (2 * p[3] ** 2)) + p[4] - s).ravel(),
                        [s.max(), x - ix, y - iy, 2.0, 0.0], bounds=([0, -3, -3, 0.5, -1e6], [1e9, 3, 3, 10, 1e6]))
    return 2.3548 * res.x[3]


def register(path: Path, cfg: dict, stars):
    with fits.open(path) as h:
        hd = h[0].header.copy()
        a = h[0].data.astype(float)
    t = cfg["trim"]
    if t:  # FORS2: drop the pre- and overscan rows
        a = a[t:-t, :]
        hd["CRPIX2"] -= t
    bkg = ndimage.median_filter(a, size=41)
    a = a - bkg
    noise = 1.4826 * np.median(np.abs(a - np.median(a)))
    wcs = WCS(hd).celestial
    sm = ndimage.gaussian_filter(a, 1.5)
    ny, nx = a.shape
    cand = []
    for ra, dec, g in stars:
        x, y = (float(v) for v in wcs.all_world2pix(ra, dec, 0))
        if 40 < x < nx - 40 and 40 < y < ny - 40:
            cand.append((ra, dec, g, x, y))
    # bulk offset of the header WCS: vote with the brighter stars
    R = cfg["search"]
    votes = []
    for _ra, _dec, g, x, y in cand:
        if g > 20.0:
            continue
        xi, yi = int(round(x)), int(round(y))
        s = sm[yi - R:yi + R + 1, xi - R:xi + R + 1]
        if s.shape == (2 * R + 1, 2 * R + 1) and s.max() > 10 * noise:
            j, i = np.unravel_index(np.argmax(s), s.shape)
            votes.append((i - R, j - R))
    votes = np.array(votes)
    dx, dy = np.median(votes, axis=0)
    good = np.hypot(votes[:, 0] - dx, votes[:, 1] - dy) < 3
    dx, dy = np.median(votes[good], axis=0)
    pts, fwhm = [], []
    for ra, dec, g, x, y in cand:
        c = centroid(a, x + dx, y + dy)
        if c is None or np.hypot(c[0] - x - dx, c[1] - y - dy) > 3:
            continue
        if sm[int(round(c[1])), int(round(c[0]))] < 5 * noise:
            continue
        e, n = tangent(ra, dec)
        pts.append((c[0], c[1], float(e), float(n)))
        if g < 20.5 and np.hypot(e, n) > 3:
            fwhm.append(gauss_fwhm(a, *c))
    pts = np.array(pts)
    keep = np.ones(len(pts), bool)
    for _ in range(5):
        P = pts[keep]
        if cfg["model"] == "similarity":
            # xi = a x + b y + tx with eta = (b x - a y) + ty (reflected) or (-b x + a y) + ty
            # (proper rotation); keep whichever handedness fits the stars better
            b = np.empty(2 * len(P))
            b[0::2], b[1::2] = P[:, 2], P[:, 3]
            best = None
            for sgn in (1, -1):
                A = np.zeros((2 * len(P), 4))
                A[0::2] = np.c_[P[:, 0], P[:, 1], np.ones(len(P)), np.zeros(len(P))]
                A[1::2] = np.c_[-sgn * P[:, 1], sgn * P[:, 0], np.zeros(len(P)), np.ones(len(P))]
                sol, *_ = np.linalg.lstsq(A, b, rcond=None)
                Mt = np.array([[sol[0], sol[1]], [sgn * sol[1], -sgn * sol[0]]])
                r = np.hypot(*(pts[:, :2] @ Mt.T + sol[2:] - pts[:, 2:]).T)
                if best is None or np.mean(r[keep] ** 2) < np.mean(best[2][keep] ** 2):
                    best = (Mt, sol[2:], r)
            M, T, res = best
        else:
            A = np.c_[P[:, 0], P[:, 1], np.ones(len(P))]
            sx, *_ = np.linalg.lstsq(A, P[:, 2], rcond=None)
            sy, *_ = np.linalg.lstsq(A, P[:, 3], rcond=None)
            M = np.array([sx[:2], sy[:2]])
            T = np.array([sx[2], sy[2]])
            res = np.hypot(*(pts[:, :2] @ M.T + T - pts[:, 2:]).T)
        rms = float(np.sqrt(np.mean(res[keep] ** 2)))
        keep = res < max(2.5 * rms, 0.10)
    scale = float(np.sqrt(abs(np.linalg.det(M))))
    g = np.arange(-HALF, HALF + STEP / 2, STEP)
    E, N = np.meshgrid(-g, g)  # column 0 is east (+HALF): east left, north up
    Mi = np.linalg.inv(M)
    px = Mi[0, 0] * (E - T[0]) + Mi[0, 1] * (N - T[1])
    py = Mi[1, 0] * (E - T[0]) + Mi[1, 1] * (N - T[1])
    rs = ndimage.map_coordinates(a, [py, px], order=3, mode="constant", cval=np.nan)
    rs *= (STEP / scale) ** 2 / hd["EXPTIME"]  # counts per second per grid cell
    info = dict(file=path.name, dp_id=hd.get("ARCFILE", path.name).removesuffix(".fits"), date=hd["DATE-OBS"], exptime=float(hd["EXPTIME"]),
                filt=hd.get("HIERARCH ESO INS FILT1 NAME"), airmass=hd.get("HIERARCH ESO TEL AIRM START"),
                nstar=int(keep.sum()), rms=rms, scale=scale, fwhm=float(np.median(fwhm)) * scale if fwhm else np.nan,
                nfwhm=len(fwhm), noise=noise * (STEP / scale) ** 2 / hd["EXPTIME"])
    return rs, info


def stack(cfg: dict):
    stars = gaia(cfg["epoch"])
    frames, infos = [], []
    for p in sorted(cfg["dir"].glob(cfg["glob"])):
        rs, info = register(p, cfg, stars)
        frames.append(rs)
        infos.append(info)
    cube = np.array(frames)
    if len(cube) >= 3:
        img = np.nanmedian(cube, axis=0)
    else:
        img = np.nanmean(cube, axis=0)
        d = cube[0] - cube[1]
        s = 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d)))
        bad = np.abs(d - np.nanmedian(d)) > 6 * s
        img[bad] = np.nanmin(cube, axis=0)[bad]
    img -= np.nanmedian(img)
    n = img.shape[0]
    yy, xx = np.mgrid[:n, :n]
    far = np.hypot(xx - n // 2, yy - n // 2) * STEP > 3.0
    sky = 1.4826 * np.nanmedian(np.abs(img[far] - np.nanmedian(img[far])))
    return img, sky, infos


def binned(w, f, e, width):
    edges = np.arange(np.floor(w.min() / width) * width, w.max() + width, width)
    idx = np.digitize(w, edges)
    rows = []
    for k in np.unique(idx):
        s = idx == k
        if s.sum() < 3:
            continue
        iv = 1 / e[s] ** 2
        rows.append((float(np.sum(w[s] * iv) / iv.sum()), float(np.sum(f[s] * iv) / iv.sum()), float(1 / np.sqrt(iv.sum()))))
    return rows


def spectra():
    out = []
    for p in XSH_SPEC:
        with fits.open(p) as h:
            arm = h[0].header["HIERARCH ESO SEQ ARM"]
            t = h[1].data
            w, f, e, q = t["WAVE"][0] * 10.0, t["FLUX"][0].astype(float), t["ERR"][0].astype(float), t["QUAL"][0]
        ok = (q == 0) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        out += [("XSHOOTER", arm, *r) for r in binned(w[ok], f[ok] * 1e17, e[ok] * 1e17, BIN_A[arm])]
    with fits.open(FORS2_SPEC) as h:
        t = h[1].data
        w, f, e, q = t["WAVE"][0], t["FLUX"][0].astype(float), t["ERR"][0].astype(float), t["QUAL"][0]
    ok = (q == 0) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    out += [("FORS2", "300I", *r) for r in binned(w[ok], f[ok] * 10.0, e[ok] * 10.0, BIN_A["FORS2"])]
    return out


def main() -> None:
    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    hdus = [fits.PrimaryHDU()]
    for cfg in (XSH, FORS):
        img, sky, infos = stack(cfg)
        say(f"{cfg['name']}: {len(infos)} frames, total {sum(i['exptime'] for i in infos):.0f} s")
        for i in infos:
            say(f"  {i['dp_id']} {i['date']} {i['filt']} {i['exptime']:.1f} s airmass {i['airmass']}: "
                f"{i['nstar']} Gaia stars, rms {i['rms'] * 1e3:.0f} mas, {i['scale']:.4f}\"/px, "
                f"PSF FWHM {i['fwhm']:.2f}\" ({i['nfwhm']} stars)")
        fw = np.nanmedian([i["fwhm"] for i in infos])
        say(f"  median PSF FWHM {fw:.2f}\"; stack sky noise {sky:.3g} counts/s per {STEP}\" cell")
        h = fits.ImageHDU(img.astype(np.float32), name=cfg["name"])
        h.header["STEP"] = (STEP, "arcsec per pixel")
        h.header["CRA"], h.header["CDEC"] = (RA_G, "center RA (deg), galaxy"), (DEC_G, "center Dec (deg)")
        h.header["ORIENT"] = "north up, east left; pixel [i,j] at east=(HALF-j*STEP), north=(i*STEP-HALF)"
        h.header["HALF"] = (HALF, "half-width (arcsec)")
        h.header["SKYSIG"] = (sky, "sky noise per pixel (counts/s)")
        h.header["PSFFWHM"] = (fw, "median PSF FWHM (arcsec)")
        h.header["NFRAMES"] = len(infos)
        h.header["TEXP"] = sum(i["exptime"] for i in infos)
        h.header["DATEOBS"] = infos[0]["date"]
        for k, i in enumerate(infos):
            h.header[f"FRAME{k}"] = i["dp_id"]
        hdus.append(h)
    OUT.mkdir(exist_ok=True)
    fits.HDUList(hdus).writeto(OUT / "vlt_cutouts.fits", overwrite=True)

    rows = spectra()
    with (OUT / "vlt_spectra.csv").open("w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["instrument", "arm", "wave_A", "flux_1e-17cgs", "err_1e-17cgs"])
        for r in rows:
            wr.writerow([r[0], r[1], f"{r[2]:.1f}", f"{r[3]:.4g}", f"{r[4]:.3g}"])
    with fits.open(FORS2_SPEC) as h:
        hd = h[0].header
        say(f"FORS2 spectrum {hd.get('ARCFILE', FORS2_SPEC.name).removesuffix('.fits')}: {hd['OBJECT']}, "
            f"{hd['TEXPTIME']:.0f} s from {hd['NCOMBINE']} exposures, slit {hd['HIERARCH ESO INS SLIT WID']}\" at "
            f"PA {hd['HIERARCH ESO INS SLIT POSANG']} deg centered on RA {hd['HIERARCH ESO INS SLIT RA']}, "
            f"Dec {hd['HIERARCH ESO INS SLIT DEC']}, R = {hd['SPEC_RES']:.0f}")
    say(f"binned spectra: {len(rows)} rows (flux in 1e-17 erg s^-1 cm^-2 A^-1); bins {BIN_A} A")
    (OUT / "vlt_images.txt").write_text("\n".join(lines) + "\n")
    print("wrote analysis/output/vlt_cutouts.fits, vlt_spectra.csv, vlt_images.txt")


if __name__ == "__main__":
    main()
