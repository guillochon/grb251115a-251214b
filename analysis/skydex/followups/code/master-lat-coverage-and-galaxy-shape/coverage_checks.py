#!/usr/bin/env python3
"""Coverage checks for the GRB 251115A / GRB 251214B lensing claim.

Which public instruments could have seen the *other* image of each burst?

  1. MASTER-OAFA unfiltered frames at T0 + 80 s and T0 + 101 s after GRB 251115A:
     is the later afterglow position inside the frame footprint that MASTER draws?
  2. Fermi-LAT: where was the target in the LAT field of view around each burst?
  3. ZTF: any science frames of the field between 2025-11-10 and 2025-12-04?
  4. HEASARC: any pointed X-ray observation of the position outside 2025-11-15 .. 2025-12-15?

Everything is downloaded from public servers at run time (MASTER-Net, Fermi SSC LAT data
server, IRSA IBE, HEASARC TAP). Results are printed and returned as a dict.

Run on its own:  python3 coverage_checks.py [cache_dir]
"""
import csv, html, json, os, re, subprocess, sys, time, urllib.error, urllib.parse, urllib.request, uuid, warnings
import numpy as np

warnings.simplefilter("ignore")
UA = {"User-Agent": "archive-audit/1.0"}
RA0, DEC0 = 330.21067, -9.16280                 # GRB 251214B afterglow / claimed lens position
T0 = {"GRB 251115A": 784869607.667, "GRB 251214B": 787395742.335}   # Fermi MET of burst onset
MASTER = "https://master.sai.msu.ru/site/master2/"
GBM_ALERT_PAGE = MASTER + "observ.php?id=3042754"
MAP_GBM = (MASTER + "grb_cover2.php?trig=2025-11-15+03%3A20%3A02.67&sattel=FERMI&gcrd=%2822h+18m+02.40s+%2C+-04d+27m+36.0s%29"
           "&eb=4.12&n=GRB251115.14&not=2025-11-15+03%3A29%3A36.507276&NNGRB=2&FullSky=&autosys=0&img=1")
MAP_LAT = (MASTER + "grb_cover2.php?trig=2025-11-15+03%3A20%3A02.67&sattel=LAT&gcrd=%2822h+00m+42.00s+%2C+-09d+10m+51.6s%29"
           "&eb=0.38&n=GRB251115.14&not=2025-11-15+10%3A41%3A00.077062&NNGRB=2&FullSky=&autosys=0&img=1")
# Axis limits printed on the two gnuplot maps (RA at left edge, RA at right edge, Dec at top, Dec at bottom).
AXES_GBM = (350.0, 320.0, 10.0, -20.0)
AXES_LAT = (335.0, 327.0, -6.0, -11.0)


def fetch(url, path, data=None, headers=None, timeout=300):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        req = urllib.request.Request(url, data=data, headers=dict(UA, **(headers or {})))
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r, open(path + ".part", "wb") as f:
                f.write(r.read())
        except urllib.error.URLError:
            if data is not None:
                raise
            # some Python builds lack the CA chain for a server; curl uses the system trust store
            subprocess.run(["curl", "-sS", "-L", "--fail", "-m", str(timeout), "-A", UA["User-Agent"], "-o", path + ".part", url], check=True)
        os.replace(path + ".part", path)
    return path


def sep_deg(ra1, de1, ra2, de2):
    r = np.radians
    c = np.sin(r(de1)) * np.sin(r(de2)) + np.cos(r(de1)) * np.cos(r(de2)) * np.cos(r(ra1 - ra2))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


# ------------------------------------------------------------------------------------------
# 1. MASTER
# ------------------------------------------------------------------------------------------
class GnuplotMap:
    """A MASTER coverage map (gnuplot PNG) with a linear RA/Dec axis calibration."""

    def __init__(self, path, axes):
        from PIL import Image
        self.a = np.asarray(Image.open(path).convert("RGB")).astype(int)
        dark = self.a.sum(axis=2) < 120                       # the black plot border
        cols = np.where(dark.sum(axis=0) > 250)[0]; rows = np.where(dark.sum(axis=1) > 350)[0]
        self.x0, self.x1, self.y0, self.y1 = cols.min(), cols.max(), rows.min(), rows.max()
        self.ra_l, self.ra_r, self.de_t, self.de_b = axes
        self.sx = (self.x1 - self.x0) / (self.ra_l - self.ra_r)      # px per deg of RA
        self.sy = (self.y1 - self.y0) / (self.de_t - self.de_b)      # px per deg of Dec

    def px(self, ra, dec):
        return self.x0 + (self.ra_l - ra) * self.sx, self.y0 + (self.de_t - dec) * self.sy

    def sky(self, x, y):
        return self.ra_l - (x - self.x0) / self.sx, self.de_t - (y - self.y0) / self.sy


def master_frames(page_path):
    """Parse the limits table of the MASTER alert page -> list of frames."""
    txt = html.unescape(re.sub(r"<[^>]+>", "\n", open(page_path, errors="ignore").read()))
    pat = re.compile(r"^\s*(\d+)\s*\|\s*([\d-]+ [\d:]+)\s*\|\s*(MASTER-\w+)\s*\|\s*\((\d+)h (\d+)m ([\d.]+)s , ([+-]?)(\d+)d (\d+)m ([\d.]+)s\)"
                     r"\s*\|\s*(\w*)\s*\|\s*(\d+)\s*\|\s*([\d.]+)", re.M)
    out = []
    for m in pat.finditer(txt):
        ra = 15 * (int(m[4]) + int(m[5]) / 60 + float(m[6]) / 3600)
        dec = (int(m[8]) + int(m[9]) / 60 + float(m[10]) / 3600) * (-1 if m[7] == "-" else 1)
        out.append(dict(tmid=int(m[1]), utc=m[2], site=m[3], ra=ra, dec=dec, exp=int(m[12]), limit=float(m[13])))
    seen, uniq = set(), []
    for f in out:                                              # the page repeats the table
        k = (f["tmid"], f["site"])
        if k not in seen:
            seen.add(k); uniq.append(f)
    return uniq


def master_check(cache):
    from scipy import ndimage as ndi
    from scipy.spatial import ConvexHull
    os.makedirs(cache, exist_ok=True)
    frames = master_frames(fetch(GBM_ALERT_PAGE, f"{cache}/master_alert_3042754.html"))
    oafa = [f for f in frames if f["site"] == "MASTER-OAFA"]
    first = [f for f in oafa if f["tmid"] <= 101]
    print(f"MASTER alert page: {len(frames)} frames listed; first OAFA frames:")
    for f in oafa[:8]:
        print(f"   T0+{f['tmid']:5d} s  centre ({f['ra']:.4f}, {f['dec']:.4f})  {f['exp']:3d} s  limit {f['limit']}  "
              f"target is {sep_deg(f['ra'], f['dec'], RA0, DEC0):.2f} deg from centre")
    c1 = (np.mean([f["ra"] for f in first]), np.mean([f["dec"] for f in first]))

    # (a) footprint template: the third OAFA pointing is drawn in isolation on the wide map
    wide = GnuplotMap(fetch(MAP_GBM, f"{cache}/master_cover_gbm.png"), AXES_GBM)
    a = wide.a
    fill = (abs(a[..., 0] - 131) <= 6) & (abs(a[..., 1] - 91) <= 8) & (a[..., 2] >= 250)       # OAFA fill colour
    lab, nl = ndi.label(fill)
    third = [f for f in oafa if 600 < f["tmid"] < 1300]
    c3 = (np.mean([f["ra"] for f in third]), np.mean([f["dec"] for f in third]))
    best = None
    for k in range(1, nl + 1):
        ys, xs = np.where(lab == k)
        if len(xs) < 150:
            continue
        cra, cde = wide.sky(xs.mean(), ys.mean())
        d = np.hypot((cra - c3[0]) * np.cos(np.radians(c3[1])), cde - c3[1])
        if best is None or d < best[0]:
            best = (d, xs, ys)
    d, xs, ys = best
    pts = np.c_[xs, ys].astype(float); hp = pts[ConvexHull(pts).vertices]
    s, dd = hp[:, 0] + hp[:, 1], hp[:, 0] - hp[:, 1]
    corners_px = [hp[s.argmin()], hp[dd.argmax()], hp[s.argmax()], hp[dd.argmin()]]         # NE, NW, SW, SE on the map
    offs = [(wide.sky(*c)[0] - c3[0], wide.sky(*c)[1] - c3[1]) for c in corners_px]
    print(f"   footprint template from the isolated pointing at ({c3[0]:.3f}, {c3[1]:.3f}) [matched to {d:.2f} deg]: "
          "corner offsets (dRA, dDec) deg = " + ", ".join(f"({o[0]:+.2f},{o[1]:+.2f})" for o in offs))
    corners1 = [(c1[0] + o[0], c1[1] + o[1]) for o in offs]
    sw, se = corners1[2], corners1[3]
    south = sorted([corners1[0], corners1[1], sw, se], key=lambda c: c[1])[:2]              # two southern corners
    (ra_a, de_a), (ra_b, de_b) = south
    edge_pred = de_a + (RA0 - ra_a) / (ra_b - ra_a) * (de_b - de_a)
    print(f"   first pointing centre ({c1[0]:.4f}, {c1[1]:.4f}); template southern edge runs ({ra_a:.2f},{de_a:.2f}) -> ({ra_b:.2f},{de_b:.2f}); "
          f"at the target RA it is at Dec {edge_pred:.3f}  (wide map: {wide.sx:.1f} x {wide.sy:.1f} px/deg, so +/- ~0.08 deg)")

    # (b) trace the drawn frame edge on the zoomed LAT-alert map
    zoom = GnuplotMap(fetch(MAP_LAT, f"{cache}/master_cover_lat.png"), AXES_LAT)
    a = zoom.a
    pure = (a[..., 0] == 131) & (a[..., 1] == 88) & (a[..., 2] == 255)                       # interior fill
    tx, ty = zoom.px(RA0, DEC0)
    ypred = zoom.px(RA0, edge_pred)[1]
    pts = []
    for x in range(int(tx) - 100, int(tx) + 80):
        yy = [y for y in range(int(ypred) - 14, int(ypred) + 14)
              if not pure[y, x] and a[y, x, 2] >= 250 and abs(a[y, x, 0] - 131) < 25]           # faint frame-edge shade
        if 0 < len(yy) <= 3:
            pts.append((x, np.mean(yy)))
    pts = np.array(pts)
    p = np.polyfit(pts[:, 0], pts[:, 1], 1)
    keep = np.abs(pts[:, 1] - np.polyval(p, pts[:, 0])) < 1.5
    p = np.polyfit(pts[keep, 0], pts[keep, 1], 1)
    yedge = float(np.polyval(p, tx)); edge_dec = zoom.sky(tx, yedge)[1]
    slope = p[0] * zoom.sx / zoom.sy                       # dDec/dRA of the traced line
    slope_t = (de_b - de_a) / (ra_b - ra_a)
    gap_px = ty - yedge; gap_deg = edge_dec - DEC0
    print(f"   zoomed map ({zoom.sx:.1f} x {zoom.sy:.1f} px/deg): traced edge through {int(keep.sum())} columns; at the target RA the edge is at "
          f"Dec {edge_dec:.3f} (template {edge_pred:.3f}); slope dDec/dRA {slope:+.3f} (template {slope_t:+.3f})")
    print(f"   => target (Dec {DEC0:.3f}) lies {gap_px:.1f} px = {gap_deg:.3f} deg = {gap_deg*60:.1f} arcmin SOUTH of the drawn southern edge "
          f"of the T0+{first[0]['tmid']}/{first[-1]['tmid']} s frame (outside the footprint as drawn)")
    second = [f for f in oafa if 101 < f["tmid"] < 400]
    late = [f for f in frames if f["tmid"] > 3000 and sep_deg(f["ra"], f["dec"], RA0, DEC0) < 1.0]
    if late:
        print(f"   later frames centred within 1 deg of the target: {len(late)} (T0+{min(f['tmid'] for f in late)/1e3:.1f} to "
              f"{max(f['tmid'] for f in late)/1e3:.1f} ks; limits {min(f['limit'] for f in late)}-{max(f['limit'] for f in late)})")
    return dict(first_centre=c1, first_frames=first, second_centre=(float(np.mean([f["ra"] for f in second])), float(np.mean([f["dec"] for f in second]))),
                corner_offsets=offs, corners_first=corners1, edge_dec_template=float(edge_pred), edge_dec_traced=float(edge_dec),
                gap_px=float(gap_px), gap_deg=float(gap_deg), gap_arcmin=float(gap_deg * 60), px_per_deg=(float(zoom.sx), float(zoom.sy)),
                n_late=len(late), late_tmin=min([f["tmid"] for f in late], default=None), late_limit_max=max([f["limit"] for f in late], default=None))


# ------------------------------------------------------------------------------------------
# 2. Fermi-LAT
# ------------------------------------------------------------------------------------------
def lat_query(cache, tag, t0, half=30000, radius=15):
    """Submit a query to the public LAT data server and download the event + spacecraft files."""
    d = f"{cache}/lat_{tag}"
    os.makedirs(d, exist_ok=True)
    ev = [f for f in os.listdir(d) if f.endswith("_EV00.fits")]; sc = [f for f in os.listdir(d) if f.endswith("_SC00.fits")]
    if ev and sc:
        return f"{d}/{ev[0]}", f"{d}/{sc[0]}"
    fields = {"coordfield": f"{RA0}, {DEC0}", "coordsystem": "J2000", "shapefield": str(radius), "timefield": f"{int(t0-half)}, {int(t0+half)}",
              "timetype": "MET", "energyfield": "100, 300000", "photonOrExtendedOrNone": "Extended", "destination": "query", "spacecraft": "checked"}
    b = uuid.uuid4().hex
    body = "".join(f"--{b}\r\nContent-Disposition: form-data; name=\"{k}\"\r\n\r\n{v}\r\n" for k, v in fields.items()) + f"--{b}--\r\n"
    req = urllib.request.Request("https://fermi.gsfc.nasa.gov/cgi-bin/ssc/LAT/LATDataQuery.cgi", data=body.encode(),
                                 headers=dict(UA, **{"Content-Type": f"multipart/form-data; boundary={b}"}))
    page = urllib.request.urlopen(req, timeout=180).read().decode(errors="ignore")
    qid = re.search(r"QueryResults\.cgi\?id=(\w+)", page)[1]
    for _ in range(60):
        time.sleep(10)
        res = urllib.request.urlopen(urllib.request.Request(f"https://fermi.gsfc.nasa.gov/cgi-bin/ssc/LAT/QueryResults.cgi?id={qid}", headers=UA), timeout=120).read().decode(errors="ignore")
        urls = sorted(set(re.findall(r"https://fermi\.gsfc\.nasa\.gov/FTP/fermi/data/lat/queries/\w+\.fits", res)))
        if any("_EV00" in u for u in urls) and any("_SC00" in u for u in urls):
            break
    else:
        raise RuntimeError("LAT data server query did not complete")
    out = {}
    for u in urls:
        if "_EV00" in u or "_SC00" in u:
            out["ev" if "_EV00" in u else "sc"] = fetch(u, f"{d}/{u.rsplit('/', 1)[1]}")
    return out["ev"], out["sc"]


def lat_check(cache):
    from astropy.io import fits
    res = {}
    for tag, (name, t0) in zip("AB", T0.items()):
        ev, sc = lat_query(cache, tag, t0)
        with fits.open(sc) as h:
            s = h[1].data
            st = np.array(s["START"]) - t0
            th = sep_deg(s["RA_SCZ"], s["DEC_SCZ"], RA0, DEC0); zen = sep_deg(s["RA_ZENITH"], s["DEC_ZENITH"], RA0, DEC0)
        with fits.open(ev) as h:
            e = h[1].data
            t = np.array(e["TIME"]) - t0; en = np.array(e["ENERGY"]); d = sep_deg(e["RA"], e["DEC"], RA0, DEC0)
        w = (st >= -300) & (st <= 3300)
        at = lambda x: (float(np.interp(x, st, th)), float(np.interp(x, st, zen)))
        in_fov = st[w][th[w] < 70.0]
        print(f"{name}: target off-axis angle / zenith angle (deg) at t-T0 = " +
              ", ".join(f"{x:+d} s: {at(x)[0]:.0f}/{at(x)[1]:.0f}" for x in (0, 300, 600, 1000, 1500, 2000, 2900)))
        print(f"   time inside 70 deg of the LAT boresight within 0..3000 s: "
              + (f"{in_fov[(in_fov >= 0) & (in_fov <= 3000)].min():.0f} s onward" if np.any((in_fov >= 0) & (in_fov <= 3000)) else "none"))
        near = (t > -50) & (t < 3000) & (d < 2.0); wide_ = (t > -50) & (t < 3000) & (d < 8.0)
        print(f"   LAT events (>100 MeV) in -50..3000 s: {int(near.sum())} within 2 deg, {int(wide_.sum())} within 8 deg of the target")
        for i in np.where(near)[0]:
            print(f"      t-T0 = {t[i]:7.1f} s   E = {en[i]:7.0f} MeV   {d[i]:.2f} deg from the target")
        res[name] = dict(t=st[w].tolist(), theta=th[w].tolist(), zenith=zen[w].tolist(), theta_t0=at(0)[0], zenith_t0=at(0)[1],
                         n_2deg=int(near.sum()), n_8deg=int(wide_.sum()), photons=[(float(t[i]), float(en[i]), float(d[i])) for i in np.where(near)[0]],
                         first_in_fov=(float(in_fov[(in_fov >= 0) & (in_fov <= 3000)].min()) if np.any((in_fov >= 0) & (in_fov <= 3000)) else None))
    return res


# ------------------------------------------------------------------------------------------
# 3. ZTF and 4. X-ray archives
# ------------------------------------------------------------------------------------------
def ztf_check(cache):
    url = ("https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS=%s,%s&WHERE=obsjd%%3E2460975+AND+obsjd%%3C2461040&ct=csv" % (RA0, DEC0))
    rows = list(csv.DictReader(open(fetch(url, f"{cache}/ztf_sci.csv"))))
    dates = sorted(r["obsdate"][:19] for r in rows)
    before = [d for d in dates if d < "2025-11-15 03:20"]; after = [d for d in dates if d >= "2025-11-15 03:20"]
    print(f"ZTF public science frames on the position, 2025-10-26 .. 2025-12-30: {len(rows)}; "
          f"last before GRB 251115A: {before[-1] if before else None}; first after: {after[0] if after else None}")
    return dict(n=len(rows), last_before=before[-1] if before else None, first_after=after[0] if after else None)


def xray_check(cache):
    from astropy.io.votable import parse_single_table
    out = {}
    box = "ra>329.2 AND ra<331.2 AND dec>-10.2 AND dec<-8.1"
    for cat in ("swiftmastr", "xmmmaster", "chanmaster", "numaster", "nicermastr", "rosmaster", "suzamaster", "ascamaster"):
        url = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?" + urllib.parse.urlencode(
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": f"SELECT * FROM {cat} WHERE {box}"})
        try:
            t = parse_single_table(fetch(url, f"{cache}/heasarc_{cat}.xml")).to_table(use_names_over_ids=True)
        except Exception as e:                                             # table may not exist under this name
            print(f"   {cat}: query failed ({str(e)[:60]})"); continue
        off = sep_deg(np.array(t["ra"], float), np.array(t["dec"], float), RA0, DEC0) * 60 if len(t) else np.array([])
        near = np.where(off < 12.0)[0]                                      # inside an XRT / EPIC / ACIS field of view
        rows = []
        for i in near:
            r = t[i]
            tcol = next((c for c in ("start_time", "time", "public_date") if c in t.colnames), None)
            ecol = next((c for c in ("xrt_exposure", "exposure", "duration", "pn_time") if c in t.colnames), None)
            rows.append((str(r["obsid"]) if "obsid" in t.colnames else "?", float(off[i]), float(r[tcol]) if tcol else None, float(r[ecol]) if ecol else None))
        out[cat] = dict(n_box=len(t), nearest_arcmin=float(off.min()) if len(off) else None, within_12arcmin=rows)
        print(f"   {cat}: {len(t)} pointings in a 2x2 deg box; nearest {out[cat]['nearest_arcmin'] if len(off) else float('nan'):.1f} arcmin; "
              f"{len(rows)} within 12 arcmin" + ("".join(f"\n      obsid {o}  off-axis {a:.1f}'  start MJD {m:.2f}  exposure {x:.0f} s" for o, a, m, x in rows if m and x is not None)))
    return out


def run(cache):
    os.makedirs(cache, exist_ok=True)
    out = {}
    for name, fn in (("master", master_check), ("lat", lat_check), ("ztf", ztf_check), ("xray", xray_check)):
        print(f"\n=== {name} ===")
        try:
            out[name] = fn(cache)
        except Exception as e:                                             # a server being down should not hide the other checks
            print(f"   {name} check could not be completed: {type(e).__name__}: {e}")
            out[name] = None
    json.dump(out, open(f"{cache}/coverage_results.json", "w"), indent=1, default=float)
    return out


if __name__ == "__main__":
    import tempfile
    run(sys.argv[1] if len(sys.argv) > 1 else os.path.join(tempfile.gettempdir(), "skydex_grb251115a_audit"))
