#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "astropy==8.0.3", "jplephem==2.24", "numpy==2.5.5", "scipy==1.18.1",
#   "matplotlib==3.11.2", "pillow==13.0.0", "certifi"
# ]
# ///
"""Measure the GBM trigger-relative offset and test recovery of delayed copies.

Run with uv run audit_delay.py or Python with the dependencies above.
Downloads ~84 MiB once. Set GRB_CACHE to change the input cache directory.
Positive lag means the feature is later relative to the December trigger.
All times are seconds unless labelled ms. The measured lag uses no parent fit.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import shutil
import ssl
import time
import urllib.request

from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time, TimeDelta
import certifi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

CACHE = Path(os.environ.get("GRB_CACHE", Path.home() / ".cache" / "gbm-delay-recovery"))
HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "assets" / HERE.name / "gbm_delay.webp"
GBM = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/"
JPL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp"
BURSTS = (("251115139", "678"), ("251214377", "345"))
SHA256 = {
    "de440s.bsp": "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2",
    "glg_poshist_all_251115_v00.fit": "ca1c8c28f77088bcc7f55effcf5d855a4962e97308b5b7eb1f7931c810635a36",
    "glg_poshist_all_251214_v00.fit": "39329169a2e94021fd10608eda0d9e2f5aa4543b0b261b1f8ef2e20e4cfe9970",
    "glg_tte_n3_bn251214377_v00.fit": "71106fd653f811ff8c1ed313c0162a1b554d9a19a42fb0620c66bdbcd70d0683",
    "glg_tte_n4_bn251214377_v00.fit": "938a5a43366512148a1b4278d2301a938f1a57838b2c25ea9c75604979434096",
    "glg_tte_n5_bn251214377_v00.fit": "272505593fd84156af914fbb5a8a3811042c1a62813fe03afd2862870d68bcbf",
    "glg_tte_n6_bn251115139_v00.fit": "a3baf88d145adc62ba14cace4b4f98639f4697d7fb82382617d8b040941e4b45",
    "glg_tte_n7_bn251115139_v00.fit": "b8a5b2b29cfd51cae9470641adaa521de1b537662cf67b9666d4a662219281a1",
    "glg_tte_n8_bn251115139_v00.fit": "ff12140605231fe42c8f765bdc17dc520d5cca8d7f60a722f3fc76e84a9a06da",
}
SKY = SkyCoord(330.21067, -9.16280, unit="deg", frame="icrs")
# Comparators from findings/code/grb-251115a-251214b-lensed/results_summary.json
# (commit 057a106), used only after measuring the real lag.
REFERENCE = -0.6934246390107581
REF_DELAY = 2525886.4670400913
DT = 0.002
EDGES = np.arange(-2500, 8501) * DT
T = EDGES[:-1] + DT / 2
LEFT, RIGHT = np.searchsorted(T, [-2, 14])
MAX_SHIFT = round(2 / DT)
WIDTHS = (16, 32, 64)
N_SIM = 2048
BATCH = 32


def fetch(url):
    """Verify even cached downloads. A partial response cannot enter the analysis."""
    CACHE.mkdir(parents=True, exist_ok=True)
    target = CACHE / url.rsplit("/", 1)[1]
    expected = SHA256[target.name]
    if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() == expected:
        return target
    temp = target.with_suffix(".part")
    context = ssl.create_default_context()
    context.load_verify_locations(cafile=certifi.where())
    for attempt in range(3):
        try:
            print("Fetching", url, flush=True)
            with urllib.request.urlopen(url, timeout=90, context=context) as src, temp.open("wb") as out:
                shutil.copyfileobj(src, out)
            if hashlib.sha256(temp.read_bytes()).hexdigest() != expected:
                raise OSError(f"Unexpected SHA256 for {url}")
            temp.replace(target)
            return target
        except OSError:
            temp.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def read_events():
    events, triggers = {}, []
    urls = {det: f"{GBM}triggers/2025/bn{bn}/current/glg_tte_n{det}_bn{bn}_v00.fit"
            for bn, dets in BURSTS for det in dets}
    with ThreadPoolExecutor(max_workers=3) as pool:
        files = dict(zip(urls, pool.map(fetch, urls.values())))
    for _, dets in BURSTS:
        stamps = set()
        for det in dets:
            name = files[det].name
            with fits.open(files[det]) as h:
                hdr = h["EVENTS"].header
                t0 = hdr["TRIGTIME"]
                stamps.add((t0, hdr["MJDREFI"], hdr["MJDREFF"]))
                gti = h["GTI"].data
                if hdr["TIMESYS"] != "TT" or not np.any(
                    (gti["START"] <= t0 - 100) & (gti["STOP"] >= t0 + 50)
                ):
                    raise ValueError(f"Time system or coverage error in {name}")
                eb = h["EBOUNDS"].data
                ev = h["EVENTS"].data
                if not np.array_equal(eb["CHANNEL"], np.arange(len(eb))):
                    raise ValueError(f"Channel indexing changed in {name}")
                energy = ((eb["E_MIN"] + eb["E_MAX"]) / 2)[ev["PHA"]]
                events[det] = ev["TIME"][(energy >= 10) & (energy < 300)] - t0
        if len(stamps) != 1:
            raise ValueError("Trigger times or reference epochs disagree")
        triggers.append(stamps.pop())
    if triggers[0][1:] != triggers[1][1:]:
        raise ValueError("Different MET zero points")
    epoch = Time(*triggers[0][1:], format="mjd", scale="tt")
    met = np.array([row[0] for row in triggers])
    print("MET", met.tolist(), "UTC", (epoch + TimeDelta(met, format="sec")).utc.isot)
    return events, met, epoch


def background(side):
    """Counts per 2 ms bin from a line through the two 30 s sideband means."""
    a, b = np.asarray(side)[..., :1], np.asarray(side)[..., 1:]
    return (a + (b - a) * ((T + 25) / 60)) * (DT / 30)


def light_curve(events, dets, origin=0):
    t = np.concatenate([events[d] for d in dets]) - origin
    side = [np.count_nonzero((t >= start) & (t < start + 30)) for start in (-40, 20)]
    counts = np.histogram(t[t < EDGES[-1]], EDGES)[0]
    return counts - background(side), side


def measure(a, b, smooth_ms=32, window=(-2, 14)):
    """Peak of sliding Pearson r, identical estimator for data and simulations.

    The first array always supplies the fixed window. Each shift uses its own
    mean and variance for the second array. Inputs can be batches of net counts.
    """
    lo, hi = np.searchsorted(T, window)
    m = MAX_SHIFT
    ga, gb = gaussian_filter1d(np.stack([np.atleast_2d(a), np.atleast_2d(b)]),
                               smooth_ms / (1000 * DT), axis=-1)
    u, v = ga[:, lo:hi], gb[:, lo-m:hi+m]
    u = u - u.mean(axis=1, keepdims=True)
    n = hi - lo

    def rolling_sum(x):
        z = np.pad(x.cumsum(axis=1), ((0, 0), (1, 0)))
        return z[:, n:] - z[:, :-n]

    cov = fftconvolve(v, u[:, ::-1], mode="valid", axes=-1)
    var = rolling_sum(v**2) - rolling_sum(v)**2 / n
    r = cov / np.sqrt(var * (u**2).sum(axis=1, keepdims=True))
    i = r.argmax(axis=1)
    k = np.arange(len(i))
    peak = r[k, i]
    # Quadratic interpolation between the best grid point and its neighbours.
    j = i.clip(1, 2*m - 1)
    y0, y1, y2 = (r[k, j + dj] for dj in (-1, 0, 1))
    delta = np.where(i == j, 0.5 * (y0 - y2) / (y0 - 2*y1 + y2), 0)
    return (i - m + delta) * DT, peak


def report(label, a, b, **kwargs):
    lag, peak = measure(a, b, **kwargs)
    print(f"{label:24s} lag {lag[0]*1000:+8.2f} ms   grid r {peak[0]:.5f}")
    return lag[0]


def barycentric(met, epoch, lag):
    """Geometric delay plus geocentric TDB-TT. No microsecond corrections."""
    aligned = met + [0, lag]
    tt = epoch + TimeDelta(aligned, format="sec")
    unit = SKY.cartesian.xyz.value
    sc = []
    for (bn, _), stamp in zip(BURSTS, aligned):
        url = f"{GBM}daily/2025/{bn[2:4]}/{bn[4:6]}/current/glg_poshist_all_{bn[:6]}_v00.fit"
        hist = fits.getdata(fetch(url), 1)
        t = hist["SCLK_UTC"]
        i = np.searchsorted(t, stamp)
        if not (0 < i < len(t) and 0 < t[i] - t[i-1] < 1.1 and np.all(np.diff(t) > 0)):
            raise ValueError("POSHIST gap or unordered times")
        xyz = np.array([np.interp(stamp, t, hist["POS_" + k]) for k in "XYZ"])
        sc.append(xyz @ unit / c.value)
    earth = get_body_barycentric("earth", tt, ephemeris=str(fetch(JPL).resolve()))
    geo = earth.xyz.to_value("m").T @ unit / c.value
    terms = np.diff([geo, sc, tt.delta_tdb_tt], axis=1).ravel()
    delay = met[1] - met[0] + lag + terms.sum()
    print(f"lag {lag*1000:+.3f} ms | Earth, Fermi, TDB-TT [s] {terms}")
    print(f"  correction {terms.sum():+.7f} s | SSB {delay:.7f} s = {delay/86400:.9f} d"
          f" | vs parent {(delay-REF_DELAY)*1000:+.3f} ms")
    return delay


def inject(a, b, sides):
    """Resimulate both detector groups and both sideband pairs for each trial."""
    rng = np.random.default_rng(251115)
    net_a = a[LEFT:RIGHT].sum()
    net_b = b[(T >= -2 + REFERENCE) & (T < 14 + REFERENCE)].sum()
    print(f"Net counts at reference {net_a:.1f}, {net_b:.1f} | B/A {net_b/net_a:.5f}")
    results = {}
    for width in WIDTHS:
        # Keep the estimator at 32 ms. Only the injected source shape varies.
        shape = gaussian_filter1d(a, width / (1000 * DT)).clip(min=0)
        shape[:LEFT] = shape[RIGHT:] = 0
        shape /= shape.sum()
        shifted = np.interp(T - REFERENCE, T, shape, left=0, right=0)
        means = np.stack([shape * net_a, shifted * net_b]) + background(sides)
        errors = []
        for _ in range(N_SIM // BATCH):
            counts = rng.poisson(means, size=(BATCH, 2, len(T)))
            off = rng.poisson(sides, size=(BATCH, 2, 2))
            net = counts - background(off)
            lag, _ = measure(net[:, 0], net[:, 1])
            errors.extend((lag - REFERENCE) * 1000)
        err = results[width] = np.array(errors)
        print(f"Template {width} ms | error [ms] p2.5/16/50/84/97.5",
              np.percentile(err, [2.5, 16, 50, 84, 97.5]).round(2),
              f"| within 4 ms {sum(abs(err) <= 4)}/{N_SIM} ({np.mean(abs(err)<=4):.1%})",
              flush=True)
    return results


def plot(a, b, lag, errors):
    ink, blue, orange, grey = "#152E43", "#006E84", "#C44914", "#4F6475"
    plt.rcParams.update({"font.size": 12, "axes.labelcolor": ink, "text.color": ink,
                         "xtick.color": grey, "ytick.color": grey,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.spines.left": False, "axes.edgecolor": "#B7C5CE"})
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.4, 8.1),
                                 gridspec_kw={"height_ratios": [1.15, 1]})
    fig.subplots_adjust(left=.115, right=.965, top=.84, bottom=.10, hspace=.65)
    fig.text(.058, .936, "How precisely do the two bursts align?",
             fontsize=22, weight="bold")
    fig.text(.058, .889, f"Fermi GBM   /   10–300 keV     •     Best offset relative to triggers   {lag*1000:.0f} ms",
             color=grey, fontsize=14)
    ax.axhline(0, color="#B7C5CE", lw=1)
    for curve, offset, name, color in [(a, 0, "GRB 251115A", blue),
                                       (b, lag, "GRB 251214B shifted", orange)]:
        y = gaussian_filter1d(curve, .064 / DT)
        shown = (T - offset >= -2) & (T - offset < 14)
        ax.plot(T[shown] - offset, y[shown] / y[shown].max(), lw=1.9,
                color=color, label=name, alpha=.94)
    ax.set(xlim=(-2, 14), xlabel="Seconds from the November trigger",
           ylabel="Fraction of peak")
    ax.legend(frameon=False, loc="upper right", fontsize=12)
    ax.grid(axis="y", alpha=.22)
    bx.set_title("Timing errors in simulated repeats", loc="left", pad=29,
                 fontsize=16, weight="bold")
    bx.text(0, 1.065, f"{N_SIM:,} pairs per template    •    Thick bars show 68%, thin lines 95%, dots the median",
            transform=bx.transAxes, color=grey, fontsize=11.5)
    bx.axvspan(-4, 4, color="#F8DCC8", zorder=0)
    bx.axvline(0, ls=":", lw=1.25, color=orange)
    bx.set(xlim=(-95, 95), ylim=(-.6, 2.9), yticks=[2, 1, 0],
           yticklabels=[f"{w} ms" for w in WIDTHS], ylabel="Template σ",
           xlabel="Recovered offset minus injected offset (ms)")
    bx.grid(axis="x", alpha=.22)
    bx.tick_params(axis="y", length=0)
    bx.text(93, 2.53, "Within ±4 ms", color=orange, ha="right", weight="bold", fontsize=11)
    for i, width in enumerate(WIDTHS):
        err = errors[width]
        lo, p16, med, p84, hi = np.percentile(err, [2.5, 16, 50, 84, 97.5])
        y = 2 - i
        bx.hlines(y, lo, hi, color=blue, lw=2.1)
        bx.hlines(y, p16, p84, color=blue, lw=10)
        bx.scatter(med, y, s=45, edgecolor=ink, facecolor="white", zorder=4)
        bx.text(93, y+.16, f"{np.mean(abs(err)<=4):.1%}", color=orange,
                ha="right", weight="bold", fontsize=12)
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=155, pil_kwargs={"quality": 92})
    plt.close(fig)


def main():
    events, met, epoch = read_events()
    a, sa = light_curve(events, "678")
    b, sb = light_curve(events, "345")
    print("Sideband counts", np.array([sa, sb]))
    lag = report("Nov to Dec", a, b)
    for width in (16, 64):
        report(f"Estimator sigma {width} ms", a, b, smooth_ms=width)
    for window in [(-2, 3.6), (3.6, 14)]:
        report(f"Window {window} s", a, b, window=window)
    for first, second in [("67", "8"), ("35", "4")]:
        report(f"Same burst {first} to {second}", light_curve(events, first)[0],
               light_curve(events, second)[0])
    report("Pre-trigger control", light_curve(events, "678", -60)[0],
           light_curve(events, "345", -60)[0])
    print(f"Measured minus reference offset {(lag-REFERENCE)*1000:+.3f} ms")
    barycentric(met, epoch, lag)
    barycentric(met, epoch, REFERENCE)
    errors = inject(a, b, np.array([sa, sb]))
    plot(a, b, lag, errors)


if __name__ == "__main__":
    main()
