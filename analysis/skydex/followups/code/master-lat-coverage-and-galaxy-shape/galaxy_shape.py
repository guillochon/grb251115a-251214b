#!/usr/bin/env python3
"""Shape and colour geometry of the galaxy under GRB 251214B (the claimed lens of GRB 251115A).

Pre-burst DESI Legacy Survey DR10 griz coadds and the afterglow-free VLT/FORS2 I-band
acquisition frames (2026-04-23) are fitted with PSF-convolved exponential models to answer:

  * how flattened is the galaxy, and is the parent's "red elliptical, q = 0.848" shape allowed?
  * where does the afterglow sit relative to the galaxy's centre and major axis?
  * how significant is the g-band centroid shift once it is calibrated on blank sky
    (the galaxy model is injected at source-free positions of the same coadd and refitted)?

All positions are tangent-plane offsets (arcsec, +E, +N) from the LS DR10 Tractor centre.
Everything is downloaded from public servers at run time (legacysurvey.org, ESO archive).

Run on its own:  python3 galaxy_shape.py [cache_dir] [n_null]
"""
import json, os, subprocess, sys, warnings
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from coverage_checks import fetch                                   # noqa: E402

warnings.simplefilter("ignore")
TARGET = (330.210672, -9.162828)        # LS DR10 Tractor centre, ls_id 10995408402646741
AFTERGLOW = (330.210578, -9.162929)     # Swift-UVOT White position of GRB 251214B used by the parent entry
IMAGE1 = (330.210637, -9.162631)        # parent's 2025-11-15 UVOT U-band "Image 1"
IMAGE1_ERR = (0.365, 0.443)             # its quoted 1-sigma errors (arcsec, E and N)
PARENT_Q, PARENT_PA = 0.848, 47.3       # parent's "Blob 1 red elliptical" axis ratio and position angle
LS_CUTOUT = ("https://www.legacysurvey.org/viewer/fits-cutout?ra=330.21067&dec=-9.16280&layer=ls-dr10"
             "&pixscale=0.262&bands=griz&size=700&invvar")
LS_CATALOGUE = "https://www.legacysurvey.org/viewer/ls-dr10/cat.fits?ralo=330.1797&rahi=330.2417&declo=-9.1934&dechi=-9.1322"
CAT_RADIUS = 0.0305                     # deg; Tractor sources kept around the target
FORS2_FRAMES = ("FORS2.2026-04-23T08:37:56.039", "FORS2.2026-04-23T08:40:10.234")   # I_BESS acquisition, chip with the target
PIX = 0.262          # arcsec per LS coadd pixel
OS = 5               # model oversampling
HALF = 20            # stamp half-size in pixels (41 x 41)
N = 2 * HALF + 1
BANDS = "griz"


# ------------------------------------------------------------------------------------------
# models (stamps are north-up, east-left: +x = west)
# ------------------------------------------------------------------------------------------
def _grid(n):
    c = (np.arange(n * OS) + 0.5) / OS - 0.5
    return np.meshgrid(c, c)


def moffat(n, xc, yc, fwhm, beta):
    X, Y = _grid(n)
    alpha = fwhm / (2 * np.sqrt(2 ** (1 / beta) - 1))
    p = (1 + ((X - xc) ** 2 + (Y - yc) ** 2) / alpha ** 2) ** (-beta)
    return p / p.sum()


def rebin(a):
    n = a.shape[0] // OS
    return a.reshape(n, OS, n, OS).sum(axis=(1, 3))


def psf_image(n, xc, yc, fwhm, beta):
    return rebin(moffat(n, xc, yc, fwhm, beta))


def exp_image(n, xc, yc, re, e1, e2, fwhm, beta):
    """Unit-flux elliptical exponential (Tractor e1/e2 convention; PA east of north) convolved with a Moffat PSF."""
    X, Y = _grid(n)
    e = min(np.hypot(e1, e2), 0.95)
    q = (1 - e) / (1 + e)
    pa = 0.5 * np.arctan2(e2, e1)
    dx, dy = -(X - xc), (Y - yc)                       # east, north
    u = dx * np.sin(pa) + dy * np.cos(pa)
    v = dx * np.cos(pa) - dy * np.sin(pa)
    g = np.exp(-1.67835 * np.sqrt(u ** 2 + (v / q) ** 2) / max(re, 0.05))
    g /= g.sum()
    k = moffat(n, (n - 1) / 2, (n - 1) / 2, fwhm, beta)
    return rebin(np.real(np.fft.ifft2(np.fft.fft2(g) * np.fft.fft2(np.fft.ifftshift(k)))))


def linfit(components, im, iv):
    """Weighted linear least squares for component amplitudes plus a constant sky."""
    A = np.array([c.ravel() for c in components] + [np.ones(im.size)]).T
    w = np.clip(iv.ravel(), 0, None)
    cov = np.linalg.pinv(A.T @ (A * w[:, None]))
    amp = cov @ (A.T @ (im.ravel() * w))
    return amp, cov, float((w * (im.ravel() - A @ amp) ** 2).sum())


def stamp(img, ivar, x, y, half=HALF):
    xi, yi = int(round(float(x))), int(round(float(y)))
    sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
    return img[sl], ivar[sl], xi - half, yi - half


def fit_star(im, iv, guess_fwhm=5.0):
    n = im.shape[0]; c = (n - 1) / 2; w = np.sqrt(np.clip(iv, 0, None))
    res = lambda p: ((p[2] * psf_image(n, p[0], p[1], p[4], p[5]) + p[3] - im) * w).ravel()
    s = least_squares(res, [c, c, max(im.sum(), 1e-3), 0.0, guess_fwhm, 3.0],
                      bounds=([c - 4, c - 4, 0, -np.inf, 2.0, 1.3], [c + 4, c + 4, np.inf, np.inf, 12.0, 12.0]))
    return dict(x=s.x[0], y=s.x[1], flux=s.x[2], fwhm=s.x[4], beta=s.x[5], chi2=float((s.fun ** 2).sum()), dof=im.size - 6)


def shape_of(e1, e2):
    e = min(np.hypot(e1, e2), 0.95)                    # same cap as the model
    return (1 - e) / (1 + e), (0.5 * np.degrees(np.arctan2(e2, e1))) % 180


def e_from(q, pa):
    e = (1 - q) / (1 + q)
    return e * np.cos(2 * np.radians(pa)), e * np.sin(2 * np.radians(pa))


def q_err(e1, e2, cov2):
    """1-sigma error of b/a from the covariance of (e1, e2)."""
    e = np.hypot(e1, e2); g = np.array([e1, e2]) / e
    return float(2 / (1 + e) ** 2 * np.sqrt(g @ cov2 @ g))


def tangent(ra, dec, ra0=TARGET[0], dec0=TARGET[1]):
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    return (np.degrees(np.cos(d) * np.sin(r - r0) / c) * 3600,
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c) * 3600)


def read_tractor(path):
    """LS DR10 Tractor catalogue (FITS from the legacysurvey.org viewer) -> list of dicts."""
    from astropy.io import fits
    with fits.open(path) as h:
        t = h[1].data
    r = np.radians
    c = np.sin(r(t["dec"])) * np.sin(r(-9.16280)) + np.cos(r(t["dec"])) * np.cos(r(-9.16280)) * np.cos(r(t["ra"] - 330.21067))
    keep = (np.degrees(np.arccos(np.clip(c, -1, 1))) <= CAT_RADIUS) & t["brick_primary"]
    cols = ["ra", "dec", "shape_r", "shape_e1", "shape_e2", "maskbits", "pmra", "pmdec", "fracflux_g", "fracflux_r", "fracflux_z"] + \
           [f"{k}_{b}" for k in ("flux", "flux_ivar") for b in BANDS]
    out = []
    for row in t[keep]:
        d = {k: float(row[k]) for k in cols}
        d["type"] = str(row["type"]).strip()
        for b in BANDS:
            d["mag_" + b] = float(22.5 - 2.5 * np.log10(d["flux_" + b])) if d["flux_" + b] > 0 else float("nan")
        out.append(d)
    return out


def num(v):
    return v if isinstance(v, float) and np.isfinite(v) else 0.0


# ------------------------------------------------------------------------------------------
# Legacy Survey DR10
# ------------------------------------------------------------------------------------------
def ls_analysis(cache, n_null=400, seed=20261212):
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(fetch(LS_CUTOUT, f"{cache}/ls_dr10_griz_invvar.fits")) as h:
        img, ivar, wcs = np.array(h[0].data, float), np.array(h[1].data, float), WCS(h[0].header).celestial
    cat = read_tractor(fetch(LS_CATALOGUE, f"{cache}/ls_dr10_tractor.fits"))
    me = min(cat, key=lambda r: np.hypot(*tangent(r["ra"], r["dec"])))
    q_cat, pa_cat = shape_of(me["shape_e1"], me["shape_e2"])
    print(f"LS DR10 Tractor: type {me['type']}, r_e = {me['shape_r']:.3f}\", b/a = {q_cat:.3f}, PA = {pa_cat:.1f} deg; "
          f"g {me['mag_g']:.2f} r {me['mag_r']:.2f} i {me['mag_i']:.2f} z {me['mag_z']:.2f}")

    # --- PSF and per-band frame offsets from catalogue stars
    psf, frame = {}, {}
    for bi, b in enumerate(BANDS):
        fw, be, dx, dy = [], [], [], []
        for r in cat:
            if r["type"] != "PSF" or not (16.6 < num(r["mag_r"]) < 21.5) or r["maskbits"] != 0 or r["fracflux_r"] >= 0.05:
                continue
            x, y = map(float, wcs.all_world2pix(r["ra"], r["dec"], 0))
            if not (25 < x < 675 and 25 < y < 675):
                continue
            im, iv, sx, sy = stamp(img[bi], ivar[bi], x, y, half=12)
            if not np.all(np.isfinite(im)) or np.any(iv <= 0):
                continue
            f = fit_star(im, iv)
            snr = r["flux_" + b] * np.sqrt(max(r["flux_ivar_" + b], 0))
            if snr > 60:
                fw.append(f["fwhm"]); be.append(f["beta"])
            if snr >= 40 and r["mag_r"] < 21.0 and np.hypot(num(r["pmra"]), num(r["pmdec"])) <= 8:
                dx.append(f["x"] + sx - x); dy.append(f["y"] + sy - y)
        psf[b] = (float(np.median(fw)), float(np.median(be)))
        frame[b] = (float(np.median(dx)), float(np.median(dy)))
        print(f"   {b}: PSF from {len(fw)} stars, Moffat FWHM {psf[b][0]*PIX:.3f}\" beta {psf[b][1]:.2f}; frame offset from {len(dx)} low-PM stars "
              f"({frame[b][0]*PIX*1e3:+.0f}, {frame[b][1]*PIX*1e3:+.0f}) mas")

    tx, ty = map(float, wcs.all_world2pix(TARGET[0], TARGET[1], 0))
    st = [stamp(img[bi], ivar[bi], tx, ty) for bi in range(4)]
    x0, y0 = st[0][2], st[0][3]
    W = [np.sqrt(np.clip(s[1], 0, None)) for s in st]
    en = lambda x, y: (-(x + x0 - tx) * PIX, (y + y0 - ty) * PIX)                 # stamp px -> (E, N) arcsec
    xy = lambda e, n: (tx - e / PIX - x0, ty + n / PIX - y0)

    def resid(p, fixed_shape=None, extra_ps=None):
        re, e1, e2, xc, yc = (p[0], fixed_shape[0], fixed_shape[1], p[1], p[2]) if fixed_shape else p
        out = []
        for bi, b in enumerate(BANDS):
            comps = [exp_image(N, xc, yc, re, e1, e2, *psf[b])]
            if extra_ps:
                comps.append(psf_image(N, extra_ps[0], extra_ps[1], *psf[b]))
            amp, _, _ = linfit(comps, st[bi][0], st[bi][1])
            out.append(((sum(a * c for a, c in zip(amp, comps)) + amp[-1] - st[bi][0]) * W[bi]).ravel())
        return np.concatenate(out)

    # --- single exponential, shared shape and centre, free amplitudes per band
    s0 = least_squares(resid, [0.70 / PIX, -0.025, 0.340, tx - x0, ty - y0], x_scale=[1, 0.1, 0.1, 0.3, 0.3])
    chi0 = float((s0.fun ** 2).sum()); cov0 = np.linalg.pinv(s0.jac.T @ s0.jac)
    q0, pa0 = shape_of(s0.x[1], s0.x[2]); q0e = q_err(s0.x[1], s0.x[2], cov0[1:3, 1:3])
    c0 = en(s0.x[3], s0.x[4])
    flux = []
    for bi, b in enumerate(BANDS):
        m = exp_image(N, s0.x[3], s0.x[4], s0.x[0], s0.x[1], s0.x[2], *psf[b]); amp, cv, _ = linfit([m], st[bi][0], st[bi][1])
        flux.append((float(amp[0]), float(np.sqrt(cv[0, 0]))))
    print(f"LS single exponential: chi2 = {chi0:.1f} for {4*N*N} px; r_e = {s0.x[0]*PIX:.3f}\", b/a = {q0:.3f} +/- {q0e:.3f}, PA = {pa0:.1f} deg; "
          f"centre (E,N) = ({c0[0]:+.3f}, {c0[1]:+.3f})\"; mags " + " ".join(f"{b} {22.5-2.5*np.log10(f[0]):.2f}" for b, f in zip(BANDS, flux)))
    # --- same model with the parent's shape (q = 0.848, PA = 47.3 deg) imposed
    ep = e_from(PARENT_Q, PARENT_PA)
    sp = least_squares(resid, [s0.x[0], s0.x[3], s0.x[4]], kwargs=dict(fixed_shape=ep), x_scale=[1, 0.3, 0.3])
    chip = float((sp.fun ** 2).sum())
    print(f"   with b/a = {PARENT_Q}, PA = {PARENT_PA} imposed: chi2 = {chip:.1f} -> delta chi2 = {chip-chi0:+.1f} (2 fewer parameters), r_e = {sp.x[0]*PIX:.3f}\"")
    # --- point source forced at the afterglow position on top of a free exponential
    ae, an = tangent(*AFTERGLOW); ax, ay = xy(ae, an)
    s3 = least_squares(resid, s0.x, kwargs=dict(extra_ps=(ax, ay)), x_scale=[1, 0.1, 0.1, 0.3, 0.3])
    m = [exp_image(N, s3.x[3], s3.x[4], s3.x[0], s3.x[1], s3.x[2], *psf["g"]), psf_image(N, ax, ay, *psf["g"])]
    amp, cv, _ = linfit(m, st[0][0], st[0][1])
    ps_g = (float(amp[1]), float(np.sqrt(cv[1, 1])))
    print(f"   point source forced at the afterglow position ({ae:+.3f}, {an:+.3f}): g flux = {ps_g[0]:+.3f} +/- {ps_g[1]:.3f} nmgy "
          f"(delta chi2 = {chi0-float((s3.fun**2).sum()):.1f} for 4 amplitudes)")

    # --- per-band centroids (shape fixed) and the blank-sky injection null
    shape = s0.x[:3]

    def centre(im, iv, b, start):
        w = np.sqrt(np.clip(iv, 0, None))

        def res(p):
            mm = exp_image(N, p[0], p[1], *shape, *psf[b]); a, _, _ = linfit([mm], im, iv)
            return ((a[0] * mm + a[1] - im) * w).ravel()
        s = least_squares(res, start, x_scale=[0.3, 0.3], bounds=([start[0] - 6, start[1] - 6], [start[0] + 6, start[1] + 6]))
        return s.x, np.linalg.pinv(s.jac.T @ s.jac)

    cen = {}
    for bi, b in enumerate(BANDS):
        p, cv = centre(st[bi][0], st[bi][1], b, [s0.x[3], s0.x[4]])
        e, n = en(p[0] - frame[b][0], p[1] - frame[b][1])
        cen[b] = (float(e), float(n), float(np.sqrt(cv[0, 0]) * PIX), float(np.sqrt(cv[1, 1]) * PIX))
        print(f"   centroid {b}: (E,N) = ({e:+.3f} +/- {cen[b][2]:.3f}, {n:+.3f} +/- {cen[b][3]:.3f})\"")
    dE, dN = cen["g"][0] - cen["z"][0], cen["g"][1] - cen["z"][1]
    src = np.array([list(map(float, wcs.all_world2pix(r["ra"], r["dec"], 0))) for r in cat])
    models = [exp_image(N, s0.x[3], s0.x[4], *shape, *psf[b]) for b in BANDS]
    rng = np.random.default_rng(seed)
    shifts, tries = [], 0
    while len(shifts) < n_null and tries < 50 * n_null:
        tries += 1
        cx, cy = rng.uniform(40, 660, 2)
        if np.min(np.hypot(src[:, 0] - cx, src[:, 1] - cy)) < 9.0 / PIX:                  # keep 9 arcsec from any catalogued source
            continue
        xi, yi = int(cx) - HALF, int(cy) - HALF
        c, ok = {}, True
        for bi, b in enumerate(BANDS):
            im, iv = img[bi][yi:yi + N, xi:xi + N], ivar[bi][yi:yi + N, xi:xi + N]
            if im.shape != (N, N) or np.any(iv <= 0) or abs(np.median(im)) > 8 * 5 / np.sqrt(np.median(iv)) / np.sqrt(im.size):
                ok = False; break
            c[b], _ = centre(im + flux[bi][0] * models[bi], iv, b, [s0.x[3], s0.x[4]])
        if ok:
            shifts.append([-(c["g"][0] - c["z"][0]) * PIX, (c["g"][1] - c["z"][1]) * PIX])
    shifts = np.array(shifts)
    C = np.cov(shifts.T); v = np.array([dE, dN]); chi2 = float(v @ np.linalg.inv(C) @ v)
    exceed = int((np.hypot(*shifts.T) >= np.hypot(dE, dN)).sum())
    from scipy.stats import norm
    p = float(np.exp(-chi2 / 2)); zsig = float(norm.isf(p / 2))
    print(f"g - z centroid shift: dE = {dE:+.3f}\", dN = {dN:+.3f}\" -> {np.hypot(dE, dN):.3f}\" at PA {np.degrees(np.arctan2(dE, dN))%360:.0f} deg "
          f"(formal errors {np.hypot(cen['g'][2], cen['z'][2]):.3f}, {np.hypot(cen['g'][3], cen['z'][3]):.3f})")
    print(f"   blank-sky injection null ({len(shifts)} positions): rms ({shifts[:,0].std():.3f}, {shifts[:,1].std():.3f})\" (E,N); "
          f"chi2 = {chi2:.1f} (2 dof) -> p = {p:.1e} ({zsig:.1f} sigma); |shift| >= observed in {exceed}/{len(shifts)}")
    return dict(cat=cat, tractor=dict(type=me["type"], re=me["shape_r"], q=float(q_cat), pa=float(pa_cat), mags=[me["mag_" + b] for b in BANDS]),
                psf=psf, frame=frame, m0=dict(chi2=chi0, npix=4 * N * N, re=float(s0.x[0] * PIX), q=float(q0), q_err=q0e, pa=float(pa0), centre=[float(c0[0]), float(c0[1])],
                                              flux=flux, e1=float(s0.x[1]), e2=float(s0.x[2])),
                parent_shape=dict(chi2=chip, dchi2=chip - chi0), ps_at_afterglow_g=ps_g, cen=cen, shift=[float(dE), float(dN)],
                null=dict(n=len(shifts), rms=[float(shifts[:, 0].std()), float(shifts[:, 1].std())], chi2=chi2, p=p, sigma=zsig, exceed=exceed, shifts=shifts.round(3).tolist()),
                stamps={b: st[bi][0].tolist() for bi, b in enumerate(BANDS)}, stamp_centre=[float(tx - x0), float(ty - y0)],
                afterglow=[float(ae), float(an)])


# ------------------------------------------------------------------------------------------
# VLT/FORS2 I band, 2026-04-23 (afterglow gone)
# ------------------------------------------------------------------------------------------
def fors2_analysis(cache, cat, step=0.25, half_arcsec=60.0, epoch=2026.31, ref_epoch=2016.0):
    from astropy.io import fits
    from astropy.wcs import WCS
    stacks, ties = [], []
    for dp in FORS2_FRAMES:
        z = fetch("https://dataportal.eso.org/dataPortal/file/" + dp, f"{cache}/{dp.replace(':', '_')}.fits.Z")
        f = z[:-2]
        if not os.path.exists(f):
            with open(f, "wb") as out:                                         # ESO serves Unix-compress (.Z) files
                subprocess.run(["gzip", "-dc", z], stdout=out, check=True)
        with fits.open(f) as h:
            hd = h[0].header.copy(); a = h[0].data.astype(float)[5:-5, :]         # strip the 5 pre/overscan rows
        hd["CRPIX2"] = hd["CRPIX2"] - 5
        bkg = ndi.zoom(ndi.median_filter(a[::4, ::4], size=31), 4, order=1)
        bb = np.full(a.shape, np.median(a)); bb[:min(a.shape[0], bkg.shape[0]), :min(a.shape[1], bkg.shape[1])] = bkg[:a.shape[0], :a.shape[1]]
        a = a - bb
        wcs = WCS(hd).celestial
        # reference stars: compact LS sources, Gaia proper motions applied
        ref = []
        for r in cat:
            if not (0 < num(r["mag_r"]) < 21.8) or not (r["type"] == "PSF" or (r["type"] == "REX" and r["shape_r"] <= 0.5)):
                continue
            if np.hypot(num(r["pmra"]), num(r["pmdec"])) > 12 or np.hypot(*tangent(r["ra"], r["dec"])) < 1.5:
                continue
            dt = epoch - ref_epoch
            ra = r["ra"] + num(r["pmra"]) * dt / 3.6e6 / np.cos(np.radians(r["dec"])); dec = r["dec"] + num(r["pmdec"]) * dt / 3.6e6
            x, y = map(float, wcs.all_world2pix(ra, dec, 0))
            if 12 < x < a.shape[1] - 12 and 12 < y < a.shape[0] - 12:
                ref.append((ra, dec, x, y, r["mag_r"]))
        sm = ndi.gaussian_filter(a, 1.5); noise = 1.4826 * np.median(np.abs(a - np.median(a)))
        votes = []
        for ra, dec, x, y, m in ref:                                              # bulk header-WCS shift
            if m > 20.3:
                continue
            xi, yi = int(round(x)), int(round(y)); s = sm[yi - 14:yi + 15, xi - 14:xi + 15]
            if s.shape == (29, 29):
                j, i = np.unravel_index(np.argmax(s), s.shape); votes.append((i - 14, j - 14))
        dx0, dy0 = np.median(np.array(votes), axis=0)
        pts = []
        for ra, dec, x, y, m in ref:
            cx, cy, ok = x + dx0, y + dy0, True
            for _ in range(6):                                                    # Gaussian-weighted centroid
                xi, yi = int(round(cx)), int(round(cy))
                s = a[yi - 7:yi + 8, xi - 7:xi + 8]
                if s.shape != (15, 15):
                    ok = False; break
                Y, X = np.mgrid[yi - 7:yi + 8, xi - 7:xi + 8]
                w = np.exp(-((X - cx) ** 2 + (Y - cy) ** 2) / (2 * 1.8 ** 2)); fsum = (s * w).sum()
                if fsum <= 0:
                    ok = False; break
                cx, cy = (s * w * X).sum() / fsum, (s * w * Y).sum() / fsum
            if ok and abs(cx - x - dx0) < 4 and abs(cy - y - dy0) < 4 and sm[int(round(cy)), int(round(cx))] > 2.4 * noise:
                pts.append((cx, cy, *tangent(ra, dec)))
        pts = np.array(pts); keep = np.ones(len(pts), bool)
        for _ in range(4):                                                        # 6-parameter affine, iterative clipping
            A = np.c_[pts[keep, 0], pts[keep, 1], np.ones(keep.sum())]
            ax_, *_ = np.linalg.lstsq(A, pts[keep, 2], rcond=None); ay_, *_ = np.linalg.lstsq(A, pts[keep, 3], rcond=None)
            Aall = np.c_[pts[:, 0], pts[:, 1], np.ones(len(pts))]
            res = np.hypot(Aall @ ax_ - pts[:, 2], Aall @ ay_ - pts[:, 3]); rms = float(np.sqrt(np.mean(res[keep] ** 2)))
            keep = res < max(2.5 * rms, 0.12)
        M = np.array([[ax_[0], ax_[1]], [ay_[0], ay_[1]]]); t = np.array([ax_[2], ay_[2]]); Mi = np.linalg.inv(M)
        scale = float(np.sqrt(abs(np.linalg.det(M))))
        g = np.arange(-half_arcsec, half_arcsec + step / 2, step)
        XI, ETA = np.meshgrid(-g, g)                                              # north up, east left
        px = Mi[0, 0] * (XI - t[0]) + Mi[0, 1] * (ETA - t[1]); py = Mi[1, 0] * (XI - t[0]) + Mi[1, 1] * (ETA - t[1])
        rs = ndi.map_coordinates(a, [py, px], order=3, mode="constant", cval=np.nan)
        stacks.append(rs * hd.get("HIERARCH ESO DET OUT1 CONAD", 1.0) / hd["EXPTIME"] * (step / scale) ** 2)
        ties.append((int(keep.sum()), rms))
        print(f"FORS2 {dp}: {hd['HIERARCH ESO INS FILT1 NAME']} {hd['EXPTIME']:.0f} s, tie {int(keep.sum())} stars rms {rms*1e3:.0f} mas, {scale:.4f}\"/px")
    cube = np.array(stacks); a = np.nanmean(cube, axis=0)
    d = cube[0] - cube[1]; sg = 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d))); bad = np.abs(d - np.nanmedian(d)) > 6 * sg
    a[bad] = np.nanmin(cube, axis=0)[bad]                                        # cosmic rays in a 2-frame stack
    c0 = int(round(half_arcsec / step))
    a = a - np.nanmedian(a)
    yy, xx = np.mgrid[:a.shape[0], :a.shape[1]]
    far = (np.hypot(xx - c0, yy - c0) * step > 6) & np.isfinite(a)
    sig = 1.4826 * np.nanmedian(np.abs(a[far] - np.nanmedian(a[far])))
    # PSF from stars in the stack
    fw, be = [], []
    for r in cat:
        if r["type"] != "PSF" or not (0 < num(r["mag_r"]) < 22.0):
            continue
        dt = epoch - ref_epoch
        e, n = tangent(r["ra"] + num(r["pmra"]) * dt / 3.6e6 / np.cos(np.radians(r["dec"])), r["dec"] + num(r["pmdec"]) * dt / 3.6e6)
        x, y = c0 - e / step, c0 + n / step
        if not (14 < x < a.shape[1] - 14 and 14 < y < a.shape[0] - 14):
            continue
        im, iv, _, _ = stamp(a, np.full(a.shape, 1 / sig ** 2), x, y, half=12)
        if not np.all(np.isfinite(im)):
            continue
        f = fit_star(im, iv, guess_fwhm=0.8 / step)
        snr = f["flux"] / (sig * np.sqrt(4 * np.pi * (f["fwhm"] / 2.355) ** 2))
        if snr > 25 and f["chi2"] / f["dof"] < 6:
            fw.append(f["fwhm"]); be.append(f["beta"])
    psf = (float(np.median(fw)), float(np.median(be)))
    im = a[c0 - HALF:c0 + HALF + 1, c0 - HALF:c0 + HALF + 1].copy(); iv = np.full(im.shape, 1 / sig ** 2); iv[~np.isfinite(im)] = 0; im = np.nan_to_num(im)
    W = np.sqrt(iv)
    en = lambda x, y: ((HALF - x) * step, (y - HALF) * step)

    def resid(p, kind, fixed_shape=None):
        if kind == "ps":
            comps = [psf_image(N, p[0], p[1], *psf)]
        else:
            re, e1, e2, xc, yc = (p[0], fixed_shape[0], fixed_shape[1], p[1], p[2]) if fixed_shape else p[:5]
            comps = [exp_image(N, xc, yc, re, e1, e2, *psf)]
            if kind == "exp+ps":
                comps.append(psf_image(N, p[5], p[6], *psf))
        amp, _, _ = linfit(comps, im, iv)
        return ((sum(x * c for x, c in zip(amp, comps)) + amp[-1] - im) * W).ravel()

    s = least_squares(resid, [0.75 / step, -0.03, 0.34, HALF, HALF], args=("exp",), x_scale=[1, 0.1, 0.1, 0.3, 0.3])
    chi = float((s.fun ** 2).sum()); cov = np.linalg.pinv(s.jac.T @ s.jac) * max(chi / (im.size - 7), 1.0)
    q, pa = shape_of(s.x[1], s.x[2]); qe = q_err(s.x[1], s.x[2], cov[1:3, 1:3]); ce = en(s.x[3], s.x[4])
    sps = least_squares(resid, [HALF, HALF], args=("ps",), x_scale=[0.3, 0.3]); chi_ps = float((sps.fun ** 2).sum())
    spar = least_squares(resid, [s.x[0], s.x[3], s.x[4]], args=("exp",), kwargs=dict(fixed_shape=e_from(PARENT_Q, PARENT_PA)), x_scale=[1, 0.3, 0.3])
    chi_par = float((spar.fun ** 2).sum())
    best = None
    for de, dn in ((0.5, 0.6), (-0.35, -0.4), (0.8, 0.9), (-0.6, -0.7)):           # does a second compact component change the shape?
        s2 = least_squares(resid, list(s.x) + [s.x[3] - de / step, s.x[4] + dn / step], args=("exp+ps",), x_scale=[1, 0.1, 0.1, 0.3, 0.3, 0.5, 0.5])
        c2 = float((s2.fun ** 2).sum())
        if best is None or c2 < best[0]:
            best = (c2, s2)
    q2, pa2 = shape_of(best[1].x[1], best[1].x[2]); pe = en(best[1].x[5], best[1].x[6]); c2e = en(best[1].x[3], best[1].x[4])
    print(f"FORS2 I stack: PSF FWHM {psf[0]*step:.2f}\" from {len(fw)} stars; exponential chi2 = {chi:.1f} / {im.size} px; "
          f"centre (E,N) = ({ce[0]:+.3f} +/- {np.sqrt(cov[3,3])*step:.3f}, {ce[1]:+.3f} +/- {np.sqrt(cov[4,4])*step:.3f})\"; "
          f"r_e = {s.x[0]*step:.3f}\", b/a = {q:.3f} +/- {qe:.3f}, PA = {pa:.1f} deg")
    print(f"   point source only: delta chi2 = {chi_ps-chi:+.1f};  parent shape (b/a {PARENT_Q}, PA {PARENT_PA}) imposed: delta chi2 = {chi_par-chi:+.1f} (2 fewer parameters)")
    print(f"   exponential + free point source: delta chi2 = {chi-best[0]:.1f} for 3 extra parameters (not significant); point source at ({pe[0]:+.2f}, {pe[1]:+.2f})\", "
          f"exponential then has b/a = {q2:.3f} (0.026 is the model's floor), PA = {pa2:.1f} deg, centre ({c2e[0]:+.3f}, {c2e[1]:+.3f})\"")
    return dict(ties=ties, psf_fwhm=psf[0] * step, chi2=chi, npix=int(im.size), centre=[float(ce[0]), float(ce[1])],
                centre_err=[float(np.sqrt(cov[3, 3]) * step), float(np.sqrt(cov[4, 4]) * step)], re=float(s.x[0] * step), q=float(q), q_err=qe, pa=float(pa),
                dchi2_ps=chi_ps - chi, dchi2_parent=chi_par - chi, two=dict(dchi2=chi - best[0], q=float(q2), pa=float(pa2), ps=[float(pe[0]), float(pe[1])], centre=[float(c2e[0]), float(c2e[1])]),
                stamp=im.tolist(), step=step, sigma=float(sig))


def geometry(ls, f2):
    """Afterglow position relative to the galaxy centre and major axis, and a chance-coincidence estimate."""
    out = {}
    ae, an = ls["afterglow"]
    for name, c, pa, re in (("LS DR10", ls["m0"]["centre"], ls["m0"]["pa"], ls["m0"]["re"]), ("FORS2 I", f2["centre"], f2["pa"], f2["re"])):
        de, dn = ae - c[0], an - c[1]; r = float(np.hypot(de, dn)); th = float(np.degrees(np.arctan2(de, dn)) % 180)
        dpa = abs((th - pa + 90) % 180 - 90)
        out[name] = dict(offset=r, pa=float(np.degrees(np.arctan2(de, dn)) % 360), from_major_axis=float(dpa), in_re=r / re, kpc=r * 7.154)
        print(f"afterglow vs {name} centre: {r:.3f}\" at PA {out[name]['pa']:.0f} deg = {dpa:.0f} deg from the major axis (PA {pa:.0f}), "
              f"{r/re:.2f} r_e, {r*7.154:.1f} kpc at z = 0.70")
    # Bloom, Kulkarni & Djorgovski (2002) chance-coincidence probability for a galaxy this bright this close
    m_r, r_h = ls["tractor"]["mags"][1], ls["tractor"]["re"]
    sigma = 10 ** (0.334 * (m_r - 22.963) + 4.320) / (3600 ** 2 * 0.334 * np.log(10))
    r_eff = np.sqrt(out["LS DR10"]["offset"] ** 2 + 4 * r_h ** 2)
    out["p_chance"] = float(1 - np.exp(-np.pi * r_eff ** 2 * sigma))
    print(f"chance-coincidence probability of an r = {m_r:.2f} galaxy at this offset (Bloom et al. 2002): {out['p_chance']:.4f}")
    return out


def run(cache, n_null=400):
    os.makedirs(cache, exist_ok=True)
    ls = ls_analysis(cache, n_null)
    f2 = fors2_analysis(cache, ls["cat"])
    geo = geometry(ls, f2)
    ls = {k: v for k, v in ls.items() if k != "cat"}
    out = dict(ls=ls, fors2=f2, geometry=geo)
    json.dump(out, open(f"{cache}/galaxy_results.json", "w"), default=float)
    return out


if __name__ == "__main__":
    import tempfile
    run(sys.argv[1] if len(sys.argv) > 1 else os.path.join(tempfile.gettempdir(), "skydex_grb251115a_audit"),
        int(sys.argv[2]) if len(sys.argv) > 2 else 400)
