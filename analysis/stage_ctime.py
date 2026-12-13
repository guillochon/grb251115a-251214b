"""Prepare a fresh offline replay from the gbm-lensing CTIME download directory.

    python analysis/stage_ctime.py ~/Projects/grb-lensing-gbm/data/controls .ctime-replay
    python analysis/verify_dimmed.py --run .ctime-replay

Only symlinks are created for the large files. Keep the original tree in place.
The row order of the input ECSV determines which simulated profile gets which
random draws. The archived code uses the first selected NaI detector per control.
"""
import argparse
import hashlib
from pathlib import Path

from astropy.table import Table
from verify_dimmed import targets, validate


def stage(source, cache):
    source = source.resolve()
    table = Table.read(source / "catalog.ecsv")
    selected = table[(table["fluence"] >= 7e-6) & (table["t90"] >= 8) & (table["t90"] <= 25)]
    files = {}
    for prefix, trigger, met, detectors in targets():
        for det in detectors:
            path, = (source / trigger).glob(f"glg_ctime_{det}_{trigger}_v*.pha")
            validate(path, met, det)
            files[f"{prefix}_{det}.pha"] = path
    for row in selected:
        trigger = row["trigger_name"].strip()
        det = "n" + format(row["bcat_detector_mask"].strip()[:12].index("1"), "x")
        path, = (source / trigger).glob(f"glg_ctime_{det}_{trigger}_v*.pha")
        files[f"null_ctime/{trigger}_{det}.pha"] = path
    if len(files) != 287 or len(selected) != 282:
        raise ValueError("Expected five targets and 282 distinct control files")
    cache.mkdir(parents=True, exist_ok=False)
    (cache / "null_ctime").mkdir()
    selected["name", "trigger_name", "t90", "fluence", "bcat_detector_mask"].write(
        cache / "bloom_tap_cut.csv", format="ascii.csv")
    with (cache / "inputs.sha256").open("w") as manifest:
        for alias, path in files.items():
            (cache / alias).symlink_to(path)
            print(hashlib.sha256(path.read_bytes()).hexdigest(), alias, sep="  ", file=manifest)
    print(f"Linked {len(files)} CTIME inputs in {cache}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("cache", type=Path)
    args = parser.parse_args()
    stage(args.source, args.cache)
