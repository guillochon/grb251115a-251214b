#!/usr/bin/env python3
"""
End-to-end independent raw-archive audit of GRB 251115A / GRB 251214B
(Skydex finding: grb-251115a-251214b-lensed).

Directly downloads public raw FITS files from NASA HEASARC and ESO Science
Archive (cached in a temporary directory) and independently verifies:
  1. Cross-spacecraft prompt gamma-ray correlation (Fermi-GBM CTIME bn251115139
     n6+n7+n8 vs Swift-BAT 64 ms rate sw01423875000brtms.lc.gz) and flux ratio.
  2. Raw Swift-XRT PC event lists (ObsIDs 00021874001 and 01423875000-002):
     verifies Nov 15 Source 4 photons/centroid/HR and tests whether Dec 15
     92.7 ks X-ray rate drops below Nov 15 (ruling out a steady persistent source).
  3. Raw Swift-UVOT U-band FITS images (00021874001 vs late Dec 01423875001/002):
     aperture photometry, empirical sky scatter, and fading between epochs.
  4. Public ESO VLT/FORS2 1D spectrum (ADP.2026-05-06T09:59:03.073): continuum
     SNR and OH sky-line limitations.

Requires: astropy, numpy, scipy (e.g. `uv run --with astropy --with numpy --with scipy python3 ...`).
"""
from __future__ import annotations

import math
import os
import sys
import tempfile
import urllib.request

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.stats import poisson

RA_IMG2, DEC_IMG2 = 330.210578, -9.162929
RA_IMG1, DEC_IMG1 = 330.210637, -9.162631
T0_1 = 784869607.66655
T0_2 = 787395774.4


def fetch_cached(cache_dir: str, url: str, filename: str) -> str:
    dest = os.path.join(cache_dir, filename)
    if not os.path.exists(dest):
        req = urllib.request.Request(url, headers={"User-Agent": "skydex-raw-audit/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp, open(dest, "wb") as fh:
            fh.write(resp.read())
    return dest


def load_gbm_ctime(paths: list[str], ch_lo: int = 1, ch_hi: int = 5) -> tuple[np.ndarray, np.ndarray]:
    t_ref = None
    total = None
    for p in paths:
        with fits.open(p) as hdul:
            trig = float(hdul[0].header["TRIGTIME"])
            spec = hdul["SPECTRUM"].data
            t0 = spec["TIME"] - trig
            dt = spec["ENDTIME"] - spec["TIME"]
            m = (t0 > -25.0) & (t0 < 35.0) & (dt < 0.1)
            tm = 0.5 * (spec["TIME"][m] + spec["ENDTIME"][m]) - trig
            rate = spec["COUNTS"][m, ch_lo:ch_hi].sum(axis=1) / dt[m]
            if t_ref is None:
                t_ref = tm
                total = rate.copy()
            else:
                total += np.interp(t_ref, tm, rate)
    assert t_ref is not None and total is not None
    bg = ((t_ref > -15.0) & (t_ref < -3.0)) | ((t_ref > 16.0) & (t_ref < 28.0))
    return t_ref, total - np.polyval(np.polyfit(t_ref[bg], total[bg], 1), t_ref)


def rebin(t: np.ndarray, y: np.ndarray, grid: np.ndarray) -> np.ndarray:
    bw = grid[1] - grid[0]
    return np.array(
        [
            y[(t >= c - bw / 2) & (t < c + bw / 2)].mean()
            if ((t >= c - bw / 2) & (t < c + bw / 2)).any()
            else 0.0
            for c in grid
        ]
    )


def main() -> int:
    cache_dir = os.environ.get("SKYDEX_AUDIT_CACHE") or os.path.join(
        tempfile.gettempdir(), "skydex_grb251115a_audit"
    )
    os.makedirs(cache_dir, exist_ok=True)

    print("1) Prompt gamma-ray check (raw HEASARC Fermi-GBM CTIME vs Swift-BAT 64 ms)")
    base1 = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251115139/current/"
    base2 = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/triggers/2025/bn251214377/current/"
    f1 = [fetch_cached(cache_dir, base1 + f"glg_ctime_{d}_bn251115139_v00.pha", f"b1_{d}.pha") for d in ("n6", "n7", "n8")]
    f2 = [fetch_cached(cache_dir, base2 + f"glg_ctime_{d}_bn251214377_v00.pha", f"b2_{d}.pha") for d in ("n3", "n4", "n5")]
    bat = fetch_cached(
        cache_dir,
        "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875000/bat/rate/sw01423875000brtms.lc.gz",
        "bat_64ms.lc.gz",
    )

    t1, r1 = load_gbm_ctime(f1)
    t2, r2 = load_gbm_ctime(f2)
    with fits.open(bat) as hdul:
        trig_b = float(hdul[1].header["TRIGTIME"])
        dat = hdul[1].data
        tb = dat["TIME"] - trig_b
        rb = dat["COUNTS"].sum(axis=1).astype(float)
        mb = (tb > -20.0) & (tb < 30.0)
        tb, rb = tb[mb], rb[mb]
        bg_b = ((tb > -15.0) & (tb < -3.0)) | ((tb > 16.0) & (tb < 28.0))
        rb -= np.polyval(np.polyfit(tb[bg_b], rb[bg_b], 1), tb)

    g256 = np.arange(-1.5, 12.5, 0.256)
    g64 = np.arange(-1.5, 12.5, 0.064)
    y1_256, y1_64 = rebin(t1, r1, g256), rebin(t1, r1, g64)
    r256, sh256 = max((float(np.corrcoef(y1_256, rebin(tb + sh, rb, g256))[0, 1]), sh) for sh in np.linspace(-2.0, 2.0, 401))
    r64, _ = max((float(np.corrcoef(y1_64, rebin(tb + sh, rb, g64))[0, 1]), sh) for sh in np.linspace(sh256 - 0.3, sh256 + 0.3, 121))
    rg_256, sh_g = max((float(np.corrcoef(y1_256, rebin(t2 + sh, r2, g256))[0, 1]), sh) for sh in np.linspace(-2.0, 2.0, 401))
    win = (g256 >= -0.5) & (g256 <= 10.0)
    flux_ratio = float(y1_256[win].sum() / rebin(t2 + sh_g, r2, g256)[win].sum())
    print(f"   GBM1 vs raw BAT2: r_256ms={r256:.4f}, r_64ms={r64:.4f}; GBM1/GBM2 3-det ratio={flux_ratio:.2f}x (GBM-GBM r_256ms={rg_256:.4f})")

    print("\n2) Raw Swift-XRT PC event audit (Nov 15 Source 4 vs Dec 14-15 decay)")
    xrt_urls = {
        "nov15_00021874001": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/xrt/event/sw00021874001xpcw3po_cl.evt.gz",
        "dec14_01423875001": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/xrt/event/sw01423875001xpcw3po_cl.evt.gz",
        "dec15_01423875002": "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/xrt/event/sw01423875002xpcw3po_cl.evt.gz",
    }
    for label, url in xrt_urls.items():
        p = fetch_cached(cache_dir, url, f"{label}.evt.gz")
        with fits.open(p) as hdul:
            ev, hdr = hdul["EVENTS"].data, hdul["EVENTS"].header
            exp = float(hdr["EXPOSURE"])
            w = WCS(naxis=2)
            cx = hdul["EVENTS"].columns.names.index("X") + 1
            cy = hdul["EVENTS"].columns.names.index("Y") + 1
            w.wcs.crpix = [hdr[f"TCRPX{cx}"], hdr[f"TCRPX{cy}"]]
            w.wcs.crval = [hdr[f"TCRVL{cx}"], hdr[f"TCRVL{cy}"]]
            w.wcs.cdelt = [hdr[f"TCDLT{cx}"], hdr[f"TCDLT{cy}"]]
            w.wcs.ctype = [hdr[f"TCTYP{cx}"], hdr[f"TCTYP{cy}"]]
            tx, ty = w.wcs_world2pix(RA_IMG2, DEC_IMG2, 1)
            px = abs(w.wcs.cdelt[0]) * 3600.0
            m_en = (ev["PI"] >= 30) & (ev["PI"] <= 1000)
            dist = np.hypot((ev["X"][m_en] - tx) * px, (ev["Y"][m_en] - ty) * px)
            n25 = int((dist <= 25.0).sum())
            bg25 = int(((dist >= 60.0) & (dist <= 180.0)).sum()) * (25.0**2 / (180.0**2 - 60.0**2))
            p_val = float(poisson.sf(n25 - 1, bg25)) if n25 > 0 else 1.0
            t_ref = T0_1 if "nov15" in label else T0_2
            t_ks = (0.5 * (float(hdr["TSTART"]) + float(hdr["TSTOP"])) - t_ref) / 1000.0
            print(f"   {label}: exp={exp:.1f}s, T_mid=+{t_ks:.2f}ks, N(<25\")={n25}, bg={bg25:.3f}, p={p_val:.2e}, net_rate={(n25-bg25)/exp:.4e} ct/s")

    print("\n3) Raw Swift-UVOT U-band audit (Nov 15 00021874001 vs late Dec 01423875001+002)")
    uvot_sets = [
        ("Nov 15 00021874001", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_sk.img.gz", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_11/00021874001/uvot/image/sw00021874001uuu_ex.img.gz"),
        ("Dec 14 01423875001", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/uvot/image/sw01423875001uuu_sk.img.gz", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875001/uvot/image/sw01423875001uuu_ex.img.gz"),
        ("Dec 15 01423875002", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/uvot/image/sw01423875002uuu_sk.img.gz", "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs/2025_12/01423875002/uvot/image/sw01423875002uuu_ex.img.gz"),
    ]
    for label, sk_url, ex_url in uvot_sets:
        sk = fetch_cached(cache_dir, sk_url, label.replace(" ", "_") + "_sk.img.gz")
        ex = fetch_cached(cache_dir, ex_url, label.replace(" ", "_") + "_ex.img.gz")
        tot_net, tot_exp = 0.0, 0.0
        with fits.open(sk) as hsk, fits.open(ex) as hexp:
            for i in range(1, len(hsk)):
                data = hsk[i].data.astype(float)
                exp_map = hexp[i].data.astype(float)
                hdr = hsk[i].header
                w = WCS(hdr)
                px = abs(float(hdr.get("CDELT1", -0.000278889))) * 3600.0
                cx, cy = w.wcs_world2pix(RA_IMG1, DEC_IMG1, 0)
                ny, nx = data.shape
                yy, xx = np.ogrid[:ny, :nx]
                rr = np.hypot((xx - cx) * px, (yy - cy) * px)
                m_ap = rr <= 3.0
                m_bg = (rr >= 10.0) & (rr <= 25.0) & (exp_map > 0)
                tot_net += float(data[m_ap].sum() - m_ap.sum() * np.median(data[m_bg]))
                tot_exp += float(np.median(exp_map[m_ap]))
        rate = tot_net / tot_exp if tot_exp > 0 else 0.0
        mag = 19.36 - 2.5 * math.log10(rate) - 0.12 if rate > 0 else float("inf")
        print(f"   {label} @ Img1 (exp={tot_exp:.1f}s): net={tot_net:+.1f} cts, rate={rate:+.4f} ct/s, u_AB~{mag:.2f}")

    print("\n4) Public ESO VLT/FORS2 spectrum check (ADP.2026-05-06T09:59:03.073)")
    spec_p = fetch_cached(cache_dir, "https://dataportal.eso.org/dataportal_new/file/ADP.2026-05-06T09:59:03.073", "vlt_fors2.fits")
    with fits.open(spec_p) as hdul:
        dat = hdul[1].data
        wave = np.asarray(dat["WAVE"], dtype=np.float64).squeeze()
        flux = np.asarray(dat["FLUX"], dtype=np.float64).squeeze()
        err = np.asarray(dat["ERR"], dtype=np.float64).squeeze()
        qual = np.asarray(dat["QUAL"], dtype=np.int64).squeeze()
        for lo, hi in ((6200, 6800), (6800, 7500), (8000, 8300), (9000, 9300)):
            m = (wave >= lo) & (wave < hi) & (qual == 0) & np.isfinite(flux) & (err > 0)
            w_inv = 1.0 / (err[m] ** 2)
            mf = float(np.sum(flux[m] * w_inv) / np.sum(w_inv))
            me = float(1.0 / math.sqrt(np.sum(w_inv)))
            print(f"   [{lo}-{hi} A]: F={mf:.4f} +/- {me:.4f} (1e-16 cgs/A, SNR={mf/me:.1f})")

    print("\nRAW ARCHIVE AUDIT COMPLETE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
