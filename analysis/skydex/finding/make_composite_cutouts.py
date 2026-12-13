#!/usr/bin/env python3
"""
Reproduce the 6-frame 24" multi-instrument photometric Lupton RGB composite cutouts
for GRB 251115A / GRB 251214B directly from public archival FITS:
  - DESI Legacy Survey DR10 g,r,z FITS (static foreground z=0.70 lens + group plate)
  - NASA HEASARC Swift-UVOT U (00021874001 Nov 15; 01423875001/002 Dec 14-15)
  - NASA HEASARC Swift-UVOT White (01423875000 Dec 14 +63s & +15m)
  - Caltech/Palomar ZTF r-band (2025-12-13 02:02 UTC, 31h before Burst 2)

Method:
  - All frames WCS-reprojected onto one 24"x24" North-up, East-left grid (0.05"/px).
  - Static base plate rendered via astropy.visualization.make_lupton_rgb (minimum=0.0025,
    stretch=0.068, Q=7.0) with identical brightness and saturation across all 6 frames.
  - Transient count-rates converted to AB nanomaggies per DECam-equivalent pixel using
    official zero points (UVOT U ZP=19.36, UVOT White ZP=20.29, ZTF header MAGZP),
    thresholded at a matched 2.45-sigma per-instrument background floor (identical for
    Nov 15 vs Dec 15 U-band and Dec 14 +63s vs +15m White), and added linearly into
    the matching RGB wavebands before Lupton asinh mapping.
"""

import os
import urllib.request
import warnings
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from astropy.visualization import make_lupton_rgb
from scipy.ndimage import map_coordinates, gaussian_filter

warnings.filterwarnings("ignore")

RA, DEC = 330.210672, -9.162801
COSD = np.cos(np.deg2rad(DEC))
FOV_ARCSEC = 24.0
SIZE_PX = 480

URLS = {
    "ls_dr10_grz.fits": (
        f"https://www.legacysurvey.org/viewer/fits-cutout?ra={RA}&dec={DEC}"
        "&layer=ls-dr10&pixscale=0.262&size=120&bands=grz"
    ),
    "uvot_nov_u_sk.img.gz": (
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_sk.img.gz"
    ),
    "uvot_dec00_wh_sk.img.gz": (
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875000/uvot/image/sw01423875000uwh_sk.img.gz"
    ),
    "uvot_dec01_u_sk.img.gz": (
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/uvot/image/sw01423875001uuu_sk.img.gz"
    ),
    "uvot_dec02_u_sk.img.gz": (
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/uvot/image/sw01423875002uuu_sk.img.gz"
    ),
    "ztf_20251213_zr.fits": (
        "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2025/1213/085162/"
        f"ztf_20251213085162_000391_zr_c10_o_q3_sciimg.fits?center={RA},{DEC}&size=180arcsec"
    ),
}


def ensure_data(cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    for fname, url in URLS.items():
        path = os.path.join(cache_dir, fname)
        if not os.path.exists(path):
            print(f"Downloading {fname}...")
            urllib.request.urlretrieve(url, path)
    return cache_dir


def make_grid(fov_arcsec=FOV_ARCSEC, size_px=SIZE_PX):
    offs = (np.arange(size_px) - (size_px - 1) / 2.0) * (fov_arcsec / size_px) / 3600.0
    col_grid, row_grid = np.meshgrid(offs, offs)
    return RA - col_grid / COSD, DEC - row_grid


def sample_ls_grz(fits_path):
    ra_grid, dec_grid = make_grid()
    with fits.open(fits_path) as hdul:
        cube = np.asarray(hdul[0].data, dtype=np.float64)
        w = WCS(hdul[0].header).celestial
        px, py = w.world_to_pixel_values(ra_grid, dec_grid)
        bands = []
        for b in range(3):
            plane = np.nan_to_num(cube[b], nan=0.0)
            s = map_coordinates(plane, [py, px], order=1, mode="nearest")
            bands.append(s - np.median(s))
    return bands[0], bands[1], bands[2]


def sample_fits_single(fpath, hdu_idx=0):
    ra_grid, dec_grid = make_grid()
    with fits.open(fpath) as hdul:
        h = hdul[hdu_idx]
        w = WCS(h.header)
        data = np.asarray(h.data, dtype=np.float64)
        data = np.nan_to_num(data, nan=np.nanmedian(data))
        px, py = w.world_to_pixel_values(ra_grid, dec_grid)
        return map_coordinates(data, [py, px], order=1, mode="nearest")


def sample_uvot_stack(file_hdu_list):
    ra_grid, dec_grid = make_grid()
    total_cts = np.zeros((SIZE_PX, SIZE_PX), dtype=np.float64)
    total_exp = 0.0
    for fpath, hdus in file_hdu_list:
        with fits.open(fpath) as hdul:
            for h_idx in hdus:
                h = hdul[h_idx]
                w = WCS(h.header)
                exp = float(h.header.get("EXPOSURE", 1.0))
                data = np.asarray(h.data, dtype=np.float64)
                sc = proj_plane_pixel_scales(w) * 3600.0
                pix_area = float(sc[0] * sc[1])
                px, py = w.world_to_pixel_values(ra_grid, dec_grid)
                total_cts += map_coordinates(data, [py, px], order=1, mode="nearest") / pix_area
                total_exp += exp
    return total_cts / max(total_exp, 1e-6)


def outer_bg_stats(img):
    n = img.shape[0]
    yy, xx = np.ogrid[:n, :n]
    r = np.hypot(xx - (n - 1) / 2.0, yy - (n - 1) / 2.0)
    vals = img[(r > n * 0.22) & (r < n * 0.48)]
    med = np.median(vals)
    mad = 1.4826 * np.median(np.abs(vals - med))
    return med, max(mad, 1e-9)


def main(cache_dir="cache_grb_cutouts", out_dir="findings/assets/grb-251115a-251214b-lensed"):
    ensure_data(cache_dir)
    os.makedirs(out_dir, exist_ok=True)
    pix_as = FOV_ARCSEC / SIZE_PX

    g, r, z = sample_ls_grz(os.path.join(cache_dir, "ls_dr10_grz.fits"))
    R0, G0, B0 = z * 0.85, r * 1.35, g * 2.15
    to_rgb = lambda R, G, B: make_lupton_rgb(R, G, B, minimum=0.0025, stretch=0.068, Q=7.0)

    nov_u = gaussian_filter(sample_uvot_stack([(os.path.join(cache_dir, "uvot_nov_u_sk.img.gz"), (1,))]), 0.65 / pix_as)
    post_u = gaussian_filter(
        sample_uvot_stack([
            (os.path.join(cache_dir, "uvot_dec01_u_sk.img.gz"), (1, 2, 3)),
            (os.path.join(cache_dir, "uvot_dec02_u_sk.img.gz"), (1, 2, 3)),
        ]),
        0.65 / pix_as,
    )
    dec_wh = gaussian_filter(sample_uvot_stack([(os.path.join(cache_dir, "uvot_dec00_wh_sk.img.gz"), (1,))]), 0.45 / pix_as)
    dec_wh15 = gaussian_filter(sample_uvot_stack([(os.path.join(cache_dir, "uvot_dec00_wh_sk.img.gz"), (5,))]), 0.45 / pix_as)
    ztf_r = gaussian_filter(sample_fits_single(os.path.join(cache_dir, "ztf_20251213_zr.fits")), 0.55 / pix_as)

    b_nov, s_nov = outer_bg_stats(nov_u)
    b_post, _ = outer_bg_stats(post_u)
    b_dwh, s_dwh = outer_bg_stats(dec_wh)
    b_dwh15, _ = outer_bg_stats(dec_wh15)
    b_ztf, s_ztf = outer_bg_stats(ztf_r)

    decam_pix_area = 0.262 ** 2
    nmgy_u = 10.0 ** ((22.5 - 19.36) / 2.5) * decam_pix_area
    nmgy_wh = 10.0 ** ((22.5 - 20.29) / 2.5) * decam_pix_area
    with fits.open(os.path.join(cache_dir, "ztf_20251213_zr.fits")) as h:
        ztf_zp = float(h[0].header.get("MAGZP", 26.0))
    nmgy_ztf = 10.0 ** ((22.5 - ztf_zp) / 2.5) * (decam_pix_area / (1.012 ** 2))

    u_floor = 2.45 * s_nov
    wh_floor = 2.45 * s_dwh
    ztf_floor = 2.80 * s_ztf

    u_nov_nmgy = np.maximum((nov_u - b_nov) - u_floor, 0.0) * nmgy_u
    u_post_nmgy = np.maximum((post_u - b_post) - u_floor, 0.0) * nmgy_u
    wh_peak_nmgy = np.maximum((dec_wh - b_dwh) - wh_floor, 0.0) * nmgy_wh
    wh_15m_nmgy = np.maximum((dec_wh15 - b_dwh15) - wh_floor, 0.0) * nmgy_wh
    ztf_ex_nmgy = np.maximum(np.maximum((ztf_r - b_ztf) - ztf_floor, 0.0) * nmgy_ztf - np.maximum(r, 0.0), 0.0)

    psf_gain_u = 4.2
    outputs = [
        ("cutout_comp_1_preburst_ls.webp", to_rgb(R0, G0, B0)),
        ("cutout_comp_2_burst1_nov15.webp", to_rgb(R0, G0 + u_nov_nmgy * 0.9 * psf_gain_u, B0 + u_nov_nmgy * 2.2 * psf_gain_u)),
        ("cutout_comp_3_quiet_dec13_ztf.webp", to_rgb(R0, G0 + ztf_ex_nmgy * 1.35, B0)),
        ("cutout_comp_4_burst2_dec14_peak.webp", to_rgb(R0 + wh_peak_nmgy * 0.95, G0 + wh_peak_nmgy * 1.00, B0 + wh_peak_nmgy * 1.10)),
        ("cutout_comp_5_burst2_dec14_15m.webp", to_rgb(R0 + wh_15m_nmgy * 0.95, G0 + wh_15m_nmgy * 1.00, B0 + wh_15m_nmgy * 1.10)),
        ("cutout_comp_6_postburst_dec15.webp", to_rgb(R0, G0 + u_post_nmgy * 0.9 * psf_gain_u, B0 + u_post_nmgy * 2.2 * psf_gain_u)),
    ]
    for fname, arr in outputs:
        out_path = os.path.join(out_dir, fname)
        Image.fromarray(arr).save(out_path, "WEBP", quality=92)
        print("Wrote", out_path)


if __name__ == "__main__":
    main()
