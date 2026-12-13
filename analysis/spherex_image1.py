"""SPHEREx at the position of the afterglow of GRB 251214B, before and after GRB 251115A.

If the two bursts are images of one lensed burst, GRB 251115A had its own afterglow at
the position of GRB 251214B (within about 1 arcsec, a fraction of a SPHEREx pixel), brighter by
the magnification ratio at equal times after each burst. SPHEREx DR1 imaged the position
3.56 h after GRB 251115A, and also two days before and up to four days after.

The script
1. queries IRSA for SPHEREx DR1 level-2 images that cover the position between 2.5 d before
   and 5 d after GRB 251115A, and downloads 5 arcmin cutouts to data/raw/spherex-dr1/ (kept
   out of git; rerunning fetches them again);
2. in each image, finds the wavelength and bandwidth at the position from the WCS-WAVE table,
   takes the empirical PSF (EPSF) of the zone of the detector that holds the position, and
   measures the flux density at the fixed position by a PSF-weighted fit with a constant local
   background, using the VARIANCE plane for the weights and the FLAGS plane to drop bad pixels;
3. prints the photometry against wavelength and time;
4. compares the flux at the position after GRB 251115A with the weighted mean of the earlier
   frames from the same detector (the galaxy), and with the flux that lensing predicts.

The prediction is MU_RATIO times the afterglow of GRB 251214B at the same time after the burst.
The afterglow is anchored at 15.74 h, the X-shooter spectrum (GCN 43131): the acquisition
photometry gives z = 20.76 for afterglow plus galaxy, and the one-dimensional spectrum gives the
ratio of the slit flux near 1.58 um to the slit flux in z. The galaxy (Legacy Survey DR10, from
the finding: z = 21.12, W1 = 19.54 AB) is interpolated as a power law between z and W1 and
subtracted. From that anchor the afterglow is scaled in time as t^-alpha and in wavelength as
lambda^beta, over the ranges ALPHAS and BETAS_IR below; at shorter wavelengths it is interpolated
between z and 1.58 um. The prediction is a range, not a fit.

    uv run python analysis/spherex_image1.py

Writes analysis/output/spherex_image1.csv and analysis/output/spherex_image1.txt.
"""

from __future__ import annotations

import csv
import io
import itertools
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.io.votable import parse
from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning
from astropy.wcs import WCS
from scipy import ndimage

warnings.simplefilter("ignore", AstropyWarning)

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "spherex-dr1"
OUT = ROOT / "analysis" / "output"

RA, DEC = 330.21053, -9.16290                 # UVOT afterglow position, GCN 43105
T0 = Time("2025-11-15T03:20:02.67", scale="utc")  # GRB 251115A, GCN 42692
WINDOW_D = (-2.5, 5.0)
CUTOUT = "300arcsec"
MU_RATIO = 2.64          # flux ratio GRB 251115A / GRB 251214B, paper Section 4
T_XSH = 15.74            # h after GRB 251214B, X-shooter acquisition (GCN 43131)
Z_BLEND, Z_GAL, W1_GAL = 20.76, 21.12, 19.54   # AB
LAM_Z, LAM_W1 = 0.913, 3.37                    # um
NIR_WINDOW = (1.50, 1.65)                      # um, slit flux of the spectrum
Z_WINDOW = (0.85, 0.93)
ALPHAS = (0.85, 1.75)    # decay index, galaxy subtracted: 0.86 in r from 1.53 to 6.56 h (GCN 43097, 43124), 1.73 in z from 2.54 to 15.74 h (GCN 43134, 43131)
BETAS_IR = (0.7, 1.2)    # F_nu ~ lambda^beta beyond 1.58 um: synchrotron, little dust
GAL_SCALES = (0.8, 1.3)  # the galaxy at 1.58 um relative to the z-W1 power law
XSH_NIR = ROOT / "data" / "raw" / "eso-xshooter-114.27PZ.015" / "ADP.2026-01-19T10_49_15.070.fits"
XSH_VIS = ROOT / "data" / "raw" / "eso-xshooter-114.27PZ.015" / "ADP.2026-01-19T10_49_15.199.fits"
FIT_HALF = 4  # native pixels: fit a 9 x 9 box
# Bits of the FLAGS plane that mark a pixel as unusable (IRSA SPHEREx tutorial, section 9, from
# the MSKN keywords of the full-frame FLAGS header): TRANSIENT 0, OVERFLOW 1, SUR_ERROR 2,
# NONFUNC 6, DICHROIC 7, MISSING_DATA 9, HOT 10, COLD 11, NONLINEAR 15, PERSIST 17, OUTLIER 19,
# GHOST 22, GHOST_FPA 23, GHOST_EXT 24, STREAK 25, BLOOM 26, SNOWBALL 27, HALO 28. SOURCE (21),
# set on pixels mapped to a catalogued source, and FULLSAMPLE (12), PHANMISS (14) and
# CROSSTALK (20) are kept.
BAD_BITS = sum(1 << b for b in (0, 1, 2, 6, 7, 9, 10, 11, 15, 17, 19, 22, 23, 24, 25, 26, 27, 28))


def query():
    url = "https://irsa.ipac.caltech.edu/SIA?" + urllib.parse.urlencode(
        {"POS": f"circle {RA} {DEC} 0.01", "COLLECTION": "spherex_dr1",
         "RESPONSEFORMAT": "VOTABLE", "MAXREC": "20000"})
    tab = parse(io.BytesIO(urllib.request.urlopen(url, timeout=300).read())).get_first_table()
    t = tab.to_table()
    t.rename_columns(t.colnames, [f.name for f in tab.fields])
    t = t[np.array([str(x) for x in t["dataproduct_subtype"]]) == "science"]
    dt = (np.array(t["t_min"], float) - T0.mjd)
    return t[(dt > WINDOW_D[0]) & (dt < WINDOW_D[1])]


def fetch(url: str) -> Path:
    RAW.mkdir(parents=True, exist_ok=True)
    fn = RAW / url.split("/")[-1].replace(".fits", "_cut.fits")
    if not fn.exists():
        q = urllib.parse.urlencode({"center": f"{RA},{DEC}", "size": CUTOUT, "gzip": "false"})
        fn.write_bytes(urllib.request.urlopen(f"{url}?{q}", timeout=600).read())
    return fn


def native_psf(epsf: np.ndarray, oversample: int, dx: float, dy: float, half: int) -> np.ndarray:
    """Integrate the oversampled PSF onto native pixels for a source offset (dx, dy) from a pixel
    center; returns a (2 half + 1) square normalized to unit sum over the full PSF."""
    n = epsf.shape[0]
    c = (n - 1) / 2
    shifted = ndimage.shift(epsf, (dy * oversample, dx * oversample), order=3, mode="constant")
    size = 2 * half + 1
    out = np.zeros((size, size))
    for j in range(size):
        for i in range(size):
            y0 = c + (j - half) * oversample
            x0 = c + (i - half) * oversample
            ys = slice(int(round(y0 - (oversample - 1) / 2)), int(round(y0 + (oversample - 1) / 2)) + 1)
            xs = slice(int(round(x0 - (oversample - 1) / 2)), int(round(x0 + (oversample - 1) / 2)) + 1)
            if ys.start < 0 or xs.start < 0 or ys.stop > n or xs.stop > n:
                continue
            out[j, i] = shifted[ys, xs].sum()
    return out / shifted.sum()


def measure(fn: Path) -> dict:
    h = fits.open(fn)
    img = h["IMAGE"].data.astype(float)
    var = h["VARIANCE"].data.astype(float)
    flags = h["FLAGS"].data
    hdr = h["IMAGE"].header
    w = WCS(hdr)
    x, y = (float(v) for v in w.world_to_pixel_values(RA, DEC))
    ww = WCS(hdr, fobj=h, key="W")
    wave, band = (float(v) for v in ww.pixel_to_world_values(x, y))
    # detector coordinates of the position (alternate WCS "A": cutout pixel -> detector pixel)
    wa = WCS(hdr, key="A")
    xd, yd = (float(v) for v in wa.pixel_to_world_values(x, y))
    ep = h["EPSF"]
    k = int(np.argmin((ep.data["XCENTER"] - xd) ** 2 + (ep.data["YCENTER"] - yd) ** 2))
    psf_os = np.array(ep.data["EPSF"][k], float)
    over = int(ep.header["OVSMPX"])
    xi, yi = int(round(x)), int(round(y))
    psf = native_psf(psf_os, over, x - xi, y - yi, FIT_HALF)
    sl = (slice(yi - FIT_HALF, yi + FIT_HALF + 1), slice(xi - FIT_HALF, xi + FIT_HALF + 1))
    d, v, f = img[sl], var[sl], flags[sl]
    good = np.isfinite(d) & np.isfinite(v) & (v > 0) & ((f.astype(np.int64) & BAD_BITS) == 0)
    # Weighted least squares for flux and constant background: d = F * psf + B
    A = np.vstack([psf[good], np.ones(good.sum())]).T
    wts = 1 / v[good]
    cov = np.linalg.inv(A.T @ (A * wts[:, None]))
    coef = cov @ (A.T @ (d[good] * wts))
    chi2 = float(np.sum((d[good] - A @ coef) ** 2 * wts))
    # MJy/sr x pixel solid angle -> uJy
    pix_sr = u.Quantity(w.proj_plane_pixel_area(), u.deg ** 2).to(u.sr).value
    to_ujy = 1e12 * pix_sr
    t_mid = Time(hdr["MJD-AVG"], format="mjd")
    return dict(file=fn.name, obsid=hdr["OBSID"], detector=hdr["DETECTOR"], mjd=t_mid.mjd,
                dt_h=(t_mid - T0).to(u.h).value, wave_um=wave, band_um=band,
                flux_ujy=coef[0] * to_ujy, err_ujy=np.sqrt(cov[0, 0]) * to_ujy,
                bkg_mjysr=coef[1], chi2=chi2, npix=int(good.sum()), psf_fwhm=hdr.get("PSF_FWHM"),
                epsf_zone=k)


def ujy(m: float) -> float:
    return 10 ** (-0.4 * (m - 23.9))


def slit_ujy(fn: Path, lo: float, hi: float) -> float:
    d = fits.open(fn)[1].data
    lam = d["WAVE"][0] * 1e-3  # nm -> um
    sel = (lam > lo) & (lam < hi) & (d["QUAL"][0] == 0)
    flam = np.median(d["FLUX"][0][sel])  # erg/s/cm2/A
    lam_a = 1e4 * (lo + hi) / 2
    return float(flam * lam_a ** 2 / 2.998e18 * 1e29)


def galaxy(lam: float) -> float:
    s = np.log(ujy(W1_GAL) / ujy(Z_GAL)) / np.log(LAM_W1 / LAM_Z)
    return ujy(Z_GAL) * (lam / LAM_Z) ** s


def predict(lam: float, t_h: float) -> tuple[float, float]:
    """Range of the flux of Image 1 (uJy) at wavelength lam (um), t_h hours after its burst."""
    lam_n = sum(NIR_WINDOW) / 2
    ratio = slit_ujy(XSH_NIR, *NIR_WINDOW) / slit_ujy(XSH_VIS, *Z_WINDOW)
    blend_z = ujy(Z_BLEND)
    ag_z = blend_z - ujy(Z_GAL)
    vals = []
    for a, b, g in itertools.product(np.linspace(*ALPHAS, 7), np.linspace(*BETAS_IR, 6),
                                     np.linspace(*GAL_SCALES, 6)):
        ag_n = ratio * blend_z - g * galaxy(lam_n)
        if lam >= lam_n:
            f = ag_n * (lam / lam_n) ** b
        else:
            s = np.log(ag_n / ag_z) / np.log(lam_n / LAM_Z)
            f = ag_z * (lam / LAM_Z) ** s
        vals.append(MU_RATIO * f * (t_h / T_XSH) ** -a)
    return min(vals), max(vals)


def wmean(rs: list[dict]) -> tuple[float, float]:
    w = np.array([1 / r["err_ujy"] ** 2 for r in rs])
    f = np.array([r["flux_ujy"] for r in rs])
    return float(np.sum(w * f) / w.sum()), float(1 / np.sqrt(w.sum()))


def compare(rows: list[dict]) -> list[str]:
    out = ["", "Flux after GRB 251115A minus the earlier frames from the same detector (the galaxy), "
           "against the lensing prediction:",
           "  detector  t - T0 (h)  wavelength (um)  after (uJy)  before (uJy)  excess (uJy)  "
           "significance  predicted (uJy)"]
    chi = {"no source": 0.0, "lensing, faintest prediction": 0.0, "lensing, middle (geometric mean)": 0.0}
    npts = 0
    for det in sorted({r["detector"] for r in rows}):
        rs = [r for r in rows if r["detector"] == det]
        before = [r for r in rs if r["dt_h"] < 0]
        for lo, hi in ((0, 6), (6, 24), (24, 200)):
            after = [r for r in rs if lo < r["dt_h"] < hi]
            if not after or not before:
                continue
            fa, ea = wmean(after)
            fb, eb = wmean(before)
            # scatter of the earlier frames about their mean, to scale the errors
            chi2 = sum((r["flux_ujy"] - fb) ** 2 / r["err_ujy"] ** 2 for r in before)
            infl = max(1.0, float(np.sqrt(chi2 / (len(before) - 1))))
            ea, eb = ea * infl, eb * infl
            # the earlier frames sample the galaxy at other wavelengths: move them to this one
            lam_b = float(np.mean([r["wave_um"] for r in before]))
            t_h = float(np.mean([r["dt_h"] for r in after]))
            lam = float(np.mean([r["wave_um"] for r in after]))
            fb, eb = fb * galaxy(lam) / galaxy(lam_b), eb * galaxy(lam) / galaxy(lam_b)
            exc, err = fa - fb, float(np.hypot(ea, eb))
            p_lo, p_hi = predict(lam, t_h)
            npts += 1
            chi["no source"] += (exc / err) ** 2
            chi["lensing, faintest prediction"] += ((exc - p_lo) / err) ** 2
            chi["lensing, middle (geometric mean)"] += ((exc - np.sqrt(p_lo * p_hi)) / err) ** 2
            out.append(f"  D{det}  {t_h:8.2f}  {lam:6.2f}  {fa:7.0f} +- {ea:3.0f}  {fb:5.0f} +- {eb:3.0f}  "
                       f"{exc:6.0f} +- {err:3.0f}  {exc / err:+5.1f} sigma  {p_lo:5.0f}-{p_hi:.0f}  "
                       f"(errors x{infl:.2f}; below the low end by {(p_lo - exc) / err:+.1f} sigma)")
    for k, v in chi.items():
        out.append(f"  chi2 for {k}: {v:.1f} for {npts} points")
    ratio = slit_ujy(XSH_NIR, *NIR_WINDOW) / slit_ujy(XSH_VIS, *Z_WINDOW)
    out.append(f"  inputs: X-shooter slit flux ratio {NIR_WINDOW} um / z = {ratio:.2f}; galaxy "
               f"{galaxy(sum(NIR_WINDOW) / 2):.0f} uJy at 1.58 um; afterglow of GRB 251214B at "
               f"{T_XSH} h: {ujy(Z_BLEND) - ujy(Z_GAL):.1f} uJy in z, "
               f"{ratio * ujy(Z_BLEND) - galaxy(sum(NIR_WINDOW) / 2):.1f} uJy at 1.58 um")
    return out


def main() -> None:
    t = query()
    rows = []
    for r in t:
        fn = fetch(str(r["access_url"]))
        rows.append(measure(fn))
    rows.sort(key=lambda r: (r["wave_um"]))
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "spherex_image1.csv").open("w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    lines = [f"SPHEREx DR1 forced PSF photometry at {RA}, {DEC} (GCN 43105), "
             f"{len(rows)} images, times relative to GRB 251115A",
             "  wavelength (um)  bandwidth  t - T0 (h)  flux (uJy)  error  chi2/npix  detector  obsid"]
    for r in rows:
        lines.append(f"  {r['wave_um']:7.3f}  {r['band_um']:6.3f}  {r['dt_h']:+8.2f}  {r['flux_ujy']:8.1f}  "
                     f"{r['err_ujy']:6.1f}  {r['chi2']:6.1f}/{r['npix']:2d}  D{r['detector']}  {r['obsid']}")
    lines += compare(rows)
    print("\n".join(lines))
    (OUT / "spherex_image1.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
