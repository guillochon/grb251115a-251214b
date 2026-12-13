"""Reconstruct the 281-control replay cache from versioned HEASARC files.

Run python analysis/fetch_ctime.py [--check-only] [.ctime-replay]. Missing
files are fetched sequentially. Resume by running again. Refuse changed files.
"""
import argparse
import csv
import hashlib
import time
from pathlib import Path
from urllib.request import urlopen

MANIFEST = Path(__file__).resolve().parent / "output/ctime"


def download(row, digest):
    for attempt in range(3):
        try:
            with urlopen(row["url"], timeout=60) as response:
                data = response.read(int(row["bytes"]) + 1)
            if hashlib.sha256(data).hexdigest() != digest:
                raise OSError(f"Unexpected file contents for {row['url']}")
            return data
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def prepare(cache, check_only=False):
    hashes = {name: digest for digest, name in
              (line.split() for line in (MANIFEST / "inputs.sha256").read_text().splitlines())}
    with (MANIFEST / "heasarc.csv").open() as f:
        rows = list(csv.DictReader(f))
    if set(hashes) != {r["alias"] for r in rows} or len(hashes) != len(rows) or len(rows) != 287:
        raise ValueError("CTIME manifests disagree")
    catalog = cache / "bloom_tap_cut.csv"
    source = (MANIFEST / catalog.name).read_bytes()
    if not check_only and not catalog.exists():
        cache.mkdir(parents=True, exist_ok=True)
        with catalog.open("xb") as f:
            f.write(source)
    if catalog.read_bytes() != source:
        raise ValueError("Unexpected control catalog or row order")
    for i, row in enumerate(rows, start=1):
        name = row["alias"]
        path = cache / name
        if not check_only and not path.exists():
            print(f"{i}/{len(rows)} {name}", flush=True)
            path.parent.mkdir(parents=True, exist_ok=True)
            payload = download(row, hashes[name])
            with path.open("xb") as f:
                f.write(payload)
        if path.stat().st_size != int(row["bytes"]) or hashlib.sha256(path.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f"Unexpected CTIME data in {path}")
    print(f"Verified control catalog and {len(rows)} CTIME files in {cache}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=Path(".ctime-replay"))
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    prepare(args.cache, args.check_only)
