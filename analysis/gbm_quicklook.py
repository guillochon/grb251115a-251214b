"""Audit the November points in Fig. 2 against TTE, TRIGDAT and CTIME.

Run python analysis/gbm_quicklook.py [directory of November TTE and TRIGDAT].
Use the CTIME cache assembled by fetch_ctime.py. The hard-band reconstruction
tests plausible display choices. It does not assume access to the GIF renderer.
"""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis/output"
BN = "bn251115139"
MET = 784869607.66655
DT = .256


def load(directory):
    events, ctime, hashes = {}, {}, {}
    trig = directory / f"glg_trigdat_all_{BN}_v01.fit"
    hashes[trig.name] = hashlib.sha256(trig.read_bytes()).hexdigest()
    with fits.open(trig) as f:
        h = f[0].header
        assert abs(h["TRIGTIME"]-MET) < 1e-5 and h["DET_MASK"] == "00000001100000"
        assert (h["CHAN_LO"], h["CHAN_HI"]) == (3, 4)
        rows = f["EVNTRATE"].data
        rows = rows[np.isclose(rows["ENDTIME"]-rows["TIME"], 1.024)]
        edges = np.r_[rows["TIME"], rows["ENDTIME"][-1]] - MET
        # The on-disk rate vector has eight consecutive channels per detector.
        hard = rows["RATE"].reshape(-1, 14, 8)[:, 7:9, 3:5].sum((1, 2))
    for i in (6, 7, 8):
        tte = directory / f"glg_tte_n{i}_{BN}_v00.fit"
        ct = ROOT / f".ctime-replay/b1_n{i}.pha"
        for path in (tte, ct):
            hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
            with fits.open(path) as f:
                assert abs(f[0].header["TRIGTIME"]-MET) < 1e-5
                assert f[0].header["DETNAM"] == f"NAI_0{i}"
                if path == tte:
                    b = f["EBOUNDS"].data
                    e = (b["E_MAX"] + b["E_MIN"])/2
                    a = f["EVENTS"].data
                    events[i] = (a["TIME"]-MET, e[a["PHA"]])
                else:
                    a = f["SPECTRUM"].data
                    t = (a["TIME"]+a["ENDTIME"])/2-MET
                    ctime[i] = np.histogram(t, edges, weights=a["COUNTS"][:, 3:5].astype(float).sum(1))[0]
    # Direct check of both channel indexing and the telemetry normalization.
    np.testing.assert_array_equal(ctime[7]+ctime[8], hard)
    return events, edges, hard, hashes


def extract(events, lo, hi, edges):
    times = np.concatenate([t[(e >= lo) & (e < hi)] for t, e in events.values()])
    # Independent constant background for the visual comparison.
    bg = np.count_nonzero(((times >= -100) & (times < -20)) | ((times >= 40) & (times < 120))) * DT/160
    y = np.histogram(times, edges)[0]
    return y, (y-bg)/(y.max()-bg)


def compare(t, plotted, counts):
    # Invert the peak normalization plus a linear background. Three parameters
    # for 55 bins. No stretching, smoothing or independent changes to bins.
    design = np.column_stack([plotted, np.ones(len(t)), t])
    coeff = np.linalg.lstsq(design, counts, rcond=None)[0]
    residual = counts - design @ coeff
    return dict(r=float(np.corrcoef(plotted, counts)[0, 1]), scale_bg_slope=coeff.tolist(),
                rms_counts=float(np.mean(residual**2)**.5), max_abs_counts=float(abs(residual).max()),
                integer_matches=int(np.sum(np.rint(design @ coeff) == counts)))


def main(directory):
    events, edges, hard, hashes = load(directory)
    bg = float(np.median(hard[(edges[:-1] < -2) | (edges[:-1] > 20)]))
    result = dict(sha256=hashes, hard_1024=dict(ctime_verified_bins=len(hard), median_background=bg,
                                             first=float(hard[8]), dip=float(hard[11]), second=float(hard[12])))
    for name, lo, shift in [("mathur", 8, 0.), ("finding", 10, .016)]:
        a = np.loadtxt(ROOT/f"data/lc_{name}.csv", delimiter=",", skiprows=1).T
        t, plotted = a[:2]
        grid = np.r_[t-DT/2, t[-1]+DT/2] + shift
        counts, broad = extract(events, lo, 300, grid)
        info = compare(t, plotted, counts)
        info.update(plotted_gbm_bat_r=float(np.corrcoef(plotted, a[-1])[0, 1]), bins=len(t),
                    first_edge_s=float(grid[0]), offset_ms=round(shift*1000), lo_kev=lo)
        result[name] = info
    # Above, the last pass is the primary series. The +16 ms offset was
    # inferred from the figure data, independently of any BAT correlation.
    info["r_unshifted"] = compare(t, plotted, extract(events, 10, 300, grid-.016)[0])["r"]
    info["max_err_difference"] = float(abs(np.sqrt(counts)/info["scale_bg_slope"][0]-a[2]).max())
    info["alternate_15_350"] = compare(t, plotted, extract(events, 15, 350, grid)[0])
    _, soft = extract(events, 10, 50, grid)
    _, high = extract(events, 50, 300, grid)
    for key, y in [("broad", broad), ("soft", soft), ("hard", high)]:
        info[key+"_peak2_over_peak1"] = float(y[(t>4) & (t<6)].max()/y[(t>-.3) & (t<2)].max())
    (OUT/"gbm_quicklook.json").write_text(json.dumps(result, indent=2)+"\n")
    np.savetxt(OUT/"gbm_quicklook.csv", np.c_[t, grid[:-1], counts, plotted, broad, soft, high],
               delimiter=",", header="plot_center_s,trigger_left_s,counts_10_300,figure2a,net_10_300,net_10_50,net_50_300",
               fmt="%.8g", comments="")
    plot(edges, hard, bg, grid, soft, high, broad, plotted)


def plot(edges, hard, bg, grid, soft, high, broad, plotted):
    fig, axes = plt.subplots(3, 1, figsize=(8, 7.8), sharex=True)
    fig.subplots_adjust(top=.88, bottom=.09, left=.13, right=.97, hspace=.35)
    fig.text(.13, .95, "GRB 251115A   /   Fermi GBM", size=17, weight="bold", color="#18344a")
    fig.text(.13, .916, "One trigger, three views of the November photons", size=11, color="#465d72")
    a, b, c = axes
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.2)
        ax.set_xlim(-1.49, 12.55)
        ax.tick_params(labelsize=9)
    a.set_title("Trigger data   ·   n7 + n8   ·   channels 3 + 4   ·   1.024 s", loc="left", size=11)
    a.stairs(hard, edges, baseline=None, color="#234964", lw=1.8)
    a.axhline(bg, color="#6b7680", ls="--", lw=1)
    a.text(12.4, bg+52, "Background", ha="right", color="#536673", size=9)
    a.set_ylim(415, 1340)
    a.set_ylabel("Counts per bin")
    b.set_title("Energy dependence   ·   n6 + n7 + n8   ·   256 ms", loc="left", size=11)
    b.stairs(soft, grid, baseline=None, label="10–50 keV", color="#007963", lw=1.7)
    b.stairs(high, grid, baseline=None, label="50–300 keV", color="#bb5400", lw=1.5)
    c.set_title("Figure 2a check   ·   n6 + n7 + n8   ·   256 ms", loc="left", size=11)
    c.stairs(broad, grid, baseline=None, label="Raw events, 10–300 keV", lw=1.7, color="#164e83")
    c.plot(grid[:-1]+DT/2, plotted, "o", mfc="white", mec="#a83657", ms=4.4, label="Plotted GBM points")
    for ax in [b, c]:
        ax.set_ylabel("Fraction of peak")
        ax.set_ylim(-.19, 1.1)
        ax.axhline(0, lw=.6, color="#888")
        ax.legend(frameon=False, fontsize=9, loc="upper right")
    c.set_xlabel("Seconds from the GBM trigger")
    fig.text(.13, .018, "Top panel uses TRIGDAT verified against CTIME. Lower panels use background-subtracted TTE.", size=9)
    fig.savefig(OUT/"gbm_quicklook.png", dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", nargs="?", type=Path, default=Path.home()/f"Projects/grb-lensing-gbm/data/{BN}")
    main(p.parse_args().directory)
