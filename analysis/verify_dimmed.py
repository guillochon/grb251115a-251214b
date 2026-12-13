"""Check dimmed-test inputs offline, or replay the archived estimator with verified targets.

    python analysis/verify_dimmed.py
    python analysis/verify_dimmed.py --run /path/to/dedicated-cache
    python analysis/verify_dimmed.py --run .ctime-replay --inputs-only

The replay downloads CTIME and controls if absent. It leaves the archived code
intact and replaces only its target loader. This diagnoses provenance, not the
statistical calibration of the estimator. Compare the JSON, not the archived
plot, which hard-codes some old values.
"""

import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path

import windowed_trials as w
from astropy.io import fits

SOURCE = w.ROOT / "analysis/skydex"
SCRIPT = SOURCE / "followups/code/bloom-dimmed-gbm-false-match-rate/run_bloom_false_match_rate.py"
DETECTORS = (("n6", "n7", "n8"), ("n3", "n4"))


def targets():
    summary = json.loads((SOURCE / "finding/results_summary.json").read_text())
    catalog = w.read("fermigbrst")
    for number, name in enumerate(w.PAIR, 1):
        trigger = summary["identifiers"][f"image{number}_gbm"]
        met = summary["timing_ssb"][f"burst{number}_t0_met_s"]
        matches = catalog[catalog["name"] == name]
        if len(matches) != 1 or matches["trigger_name"][0] != trigger:
            raise ValueError(f"Catalog disagrees with finding for {name}")
        yield f"b{number}", trigger, met, DETECTORS[number - 1]


def validate(path, met, detector):
    with fits.open(path) as hdul:
        header = hdul[0].header
        if not math.isclose(header["TRIGTIME"], met, abs_tol=0.01, rel_tol=0):
            raise ValueError(f"{path} has the wrong trigger time")
        if header["DETNAM"].strip().upper() != f"NAI_{int(detector[1:]):02d}":
            raise ValueError(f"{path} has the wrong detector")
        if len(hdul["SPECTRUM"].data) == 0:
            raise ValueError(f"{path} has no counts table")


def prepare(cache, fetch):
    manifest = {}
    for prefix, trigger, met, detectors in targets():
        for detector in detectors:
            path = cache / f"{prefix}_{detector}.pha"
            if not path.exists():
                for version in ("v00", "v01", "v02"):
                    url = (f"https://heasarc.gsfc.nasa.gov/FTP/fermi/data/gbm/bursts/2025/{trigger}/current/"
                           f"glg_ctime_{detector}_{trigger}_{version}.pha")
                    if fetch(url, str(path)):
                        break
                else:
                    raise OSError(f"Cannot fetch CTIME for {trigger} {detector}")
            validate(path, met, detector)
            manifest[path.name] = dict(trigger=trigger, detector=detector, met=met,
                                       sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (cache / "verified_targets.json").write_text(json.dumps(manifest, indent=2) + "\n")


def replay(cache, inputs_only=False):
    cache.mkdir(parents=True, exist_ok=True)
    os.environ["GRB_BLOOM_CACHE"] = str(cache)
    os.environ["GRB_BLOOM_FIG"] = str(cache / "replay.webp")
    spec = importlib.util.spec_from_file_location("dimmed_archive", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.ensure_target_ctime = lambda: prepare(cache, module.fetch_url)
    original = module.ensure_control_library

    def controls():
        library = original()
        names = library["bns"].astype(str).tolist()
        if len(set(names)) != len(names) or any(t in names for _, t, _, _ in targets()):
            raise ValueError("Duplicate control or target contamination")
        (cache / "control_ids.txt").write_text("\n".join(names) + "\n")
        print(f"Extracted {len(names)} unique controls. The historical report used 279.")
        if not inputs_only and len(names) != 279:
            raise ValueError("Check control_ids.txt against the original sample before claiming a replay.")
        return library

    module.ensure_control_library = controls
    if inputs_only:
        module.ensure_target_ctime()
        controls()
        return
    module.main()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, metavar="CACHE")
    parser.add_argument("--inputs-only", action="store_true", help="verify targets and extract control list only")
    args = parser.parse_args()
    if args.inputs_only and not args.run:
        parser.error("--inputs-only requires --run CACHE")
    for _, trigger, met, detectors in targets():
        print(f"{trigger} MET {met:.6f} {detectors}, ID in archived script: {trigger in SCRIPT.read_text()}")
    if args.run:
        replay(args.run, args.inputs_only)
