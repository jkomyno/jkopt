#!/usr/bin/env python3
"""Download a seeded, size-capped sample of MIPLIB 2017 Infeas.

The catalogue at https://mit-lu-lab.github.io/MIPLIB2017-Infeas lists 334
LPs: 229 primal-infeasible and 105 dual-infeasible (unbounded). Most are too
large for single-threaded CPU runs, so `benchmarks/miplib-infeas.tsv` pins a
sample with the SHA-256 of each file. `--select` rebuilds that manifest from
the catalogue; the default run downloads the pinned files and checks them.
Downloads are resumable: a file is skipped when its hash already matches.
"""

import argparse
import csv
import hashlib
import json
import random
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = "https://mit-lu-lab.github.io/MIPLIB2017-Infeas/"
MANIFEST = ROOT / "benchmarks" / "miplib-infeas.tsv"
FIELDS = ["name", "subset", "n_vars", "n_cons", "nnz", "sha256", "url"]
# arXiv 2610.17695 is the H-PDLP paper that introduced the benchmark.
SEED = 2610
MAX_NONZEROS = 300_000
SAMPLE = {"primal": 40, "dual": 20}


def get(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=120) as response:
        return response.read()


def select(max_nonzeros: int, seed: int) -> list[dict]:
    index = json.loads(get(SITE + "index.json"))
    rows = []
    for subset in index["subsets"]:
        catalogue = json.loads(get(SITE + subset["index"]))
        base = catalogue["release_base_url"]
        eligible = sorted(
            (i for i in catalogue["instances"] if i["nnz"] <= max_nonzeros),
            key=lambda i: i["mps_filename"],
        )
        count = min(SAMPLE[subset["subset"]], len(eligible))
        chosen = random.Random(f"{seed}-{subset['subset']}").sample(eligible, count)
        for i in sorted(chosen, key=lambda i: i["nnz"]):
            rows.append({
                "name": i["mps_filename"].removesuffix(".mps.gz"),
                "subset": subset["subset"],
                "n_vars": i["n_vars"],
                "n_cons": i["n_cons"],
                "nnz": i["nnz"],
                "sha256": i["sha256"],
                "url": base + i["mps_filename"],
            })
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    panel = parser.add_mutually_exclusive_group()
    panel.add_argument("--select", action="store_true",
                       help="rebuild the manifest from the live catalogue instead of downloading")
    panel.add_argument("--additional", action="store_true",
                       help="download the independent panel in miplib-infeas-next.tsv")
    parser.add_argument("--max-nonzeros", type=int, default=MAX_NONZEROS)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--only", nargs="+", help="fetch only these pinned instances")
    parser.add_argument("--cache", type=Path,
                        default=ROOT / ".cache" / "benchmarks" / "miplib2017-infeas")
    args = parser.parse_args()

    if args.select:
        rows = select(args.max_nonzeros, args.seed)
        with MANIFEST.open("w", newline="") as f:
            writer = csv.DictWriter(f, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"wrote {len(rows)} rows to {MANIFEST.relative_to(ROOT)}")
        return 0

    args.cache.mkdir(parents=True, exist_ok=True)
    failures = 0
    manifest = MANIFEST.with_name("miplib-infeas-next.tsv") if args.additional else MANIFEST
    with manifest.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        if args.only and row["name"] not in args.only:
            continue
        path = args.cache / f"{row['name']}.mps.gz"
        if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"]:
            continue
        try:
            data = get(row["url"])
        except OSError as error:
            print(f"{row['name']}: {error}", file=sys.stderr)
            failures += 1
            continue
        if hashlib.sha256(data).hexdigest() != row["sha256"]:
            print(f"{row['name']}: checksum mismatch", file=sys.stderr)
            failures += 1
            continue
        partial = path.with_suffix(".part")
        partial.write_bytes(data)
        partial.replace(path)
        print(f"{row['name']}: {len(data)} bytes")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
