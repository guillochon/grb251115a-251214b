"""Poisson consistency tests for a persistent source and a fading December component.

Use the same 25 arcsec aperture at the December position for both epochs.
Fit each restricted model against an additional free November rate (nonnegative
on top of a common constant). Bootstrap the likelihood ratio under each fitted
null, conditional on backgrounds and effective exposures.
"""
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import xrt_source4 as x
from scipy.optimize import minimize


def measurements():
    field = x.load("00021874001")
    band = x.BANDS["0.3-10 keV"]
    t0 = (x.met_to_time(field["gti"].mean(), field["mjdref"]) - x.T0_1.tt).to_value("s")
    rows = []

    def record(d, t, exposure, mask=None):
        n, nw, bg, _ = x.aperture(d, x.AFTERGLOW, 25, band, mask)
        rows.append([t/t0, n, bg, exposure*(n/nw if n else 1)/1000])

    record(field, t0, x.exposure_at(field["expo"], x.AFTERGLOW))
    for obsid in ("01423875000", "01423875001", "01423875002"):
        d = x.load(obsid)
        frac = x.exposure_at(d["expo"], x.AFTERGLOW)/d["h"]["EXPOSURE"]
        for start, stop in d["gti"]:
            edges = np.linspace(start, stop, max(1, int((stop-start)//500))+1)
            for a, b in zip(edges[:-1], edges[1:], strict=True):
                t = (x.met_to_time((a+b)/2, d["mjdref"]) - x.T0_2.tt).to_value("s")
                if t > x.T_FIT_MIN:
                    record(d, t, (b-a)*frac, (d["t"] >= a) & (d["t"] < b))
    return np.array(rows).T


def fit(data, ratio, persistent=True):
    """Rates per ks. ratio=None frees the November transient rate."""
    t, counts, bg, exposure = data
    logt = np.log(t)
    first = np.zeros_like(t)
    first[0] = 1
    free = ratio is None

    def model(theta):
        amp, alpha, steady, nov = theta
        scale = np.exp(-alpha*logt)
        scale[0] = 0 if free else ratio
        means = bg + exposure*(amp*scale + steady + nov*first)
        deriv = np.array([scale, -amp*logt*scale, np.ones_like(t), first])*exposure
        return means, deriv

    def obj(theta):
        means, grad = model(theta)
        means = np.maximum(means, 1e-14)
        return (means-counts*np.log(means)).sum(), grad @ (1-counts/means)

    limits = [(0, None), (0, 4), (0, None if persistent else 0), (0, None if free else 0)]
    results = [minimize(obj, start, bounds=limits, jac=True, method="L-BFGS-B",
                        options={"ftol": 1e-11, "maxls": 50})
               for start in ([4, 0.8, 0.4, 4], [1, 2.2, 2, 2])]
    res = min((r for r in results if r.success), key=lambda r: r.fun)
    return res.fun, res.x, model(res.x)[0]


def replicate(job):
    data, ratio, persistent, expected, seed = job
    rng = np.random.default_rng(seed)
    data = data.copy()
    result = []
    for _ in range(100):
        data[1] = rng.poisson(expected)
        null = fit(data, ratio, persistent)[0]
        full = fit(data, None, persistent)[0]
        result.append(max(0., 2*(null-full)))
    return result


def main():
    data = measurements()
    out = {"bins": data.tolist()}
    with ProcessPoolExecutor(4) as pool:
        for label, ratio, persistent in [("lens", 2.64, True), ("lens_no_constant", 2.64, False),
                                         ("persistent_only_in_november", 0., True)]:
            ll, theta, expected = fit(data, ratio, persistent)
            alt, pars, _ = fit(data, None, persistent)
            d = max(0., 2*(ll-alt))
            jobs = [(data, ratio, persistent, expected, seed) for seed in range(251115, 251155)]
            sims = np.array(list(pool.map(replicate, jobs)))
            prob = float((1+(sims >= d-1e-8).sum())/(1+sims.size))
            out[label] = dict(null=theta.tolist(), free=pars.tolist(), expected_nov=float(expected[0]),
                              delta_deviance=float(d), replicates=sims.size, p=prob)
            print(label, out[label], flush=True)
    (x.ROOT / "analysis/output/xrt_joint.json").write_text(json.dumps(out, indent=2)+"\n")


if __name__ == "__main__":
    main()
