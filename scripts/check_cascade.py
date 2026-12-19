"""Audit all recovered points, including pairs outside the Rust input width."""

import csv
import gzip
import json
import sys
from pathlib import Path

from bit_cost import encoding
from grid_certificate import forced, require

root = Path("benchmarks/results")
if __name__ == "__main__":
    with (root / "bits-cascade.tsv").open() as stream:
        runs = list(csv.DictReader(stream, delimiter="\t"))
    require(len(runs) == len({r["name"] for r in runs}) == 65, "coverage")
    expected = {r["name"] for r in runs if r["status"] != "miss"}
    previous = set()
    for path in root.glob("denominator-*-forward.tsv"):
        with path.open() as stream:
            previous.update(
                r["name"]
                for r in csv.DictReader(stream, delimiter="\t")
                if r["status"] == "ok"
            )
    print(
        "new",
        sorted(expected - previous),
        "lost",
        sorted(previous - expected),
        file=sys.stderr,
    )
    with gzip.open(root / "bits-cascade.jsonl.gz", "rt") as stream:
        for line in stream:
            p = json.loads(line)
            expected.remove(p["name"])
            forced(p)
            parts, _ = encoding(p["x"], p["dx"], True)
            values = [p["dy"], *p["y"], *(t for q in parts for t in q)]
            if all(-(2**63) <= v < 2**63 for v in values):
                print(line, end="")
            else:
                print(p["name"], "input exceeds i64", file=sys.stderr)
    require(not expected, "missing pairs")
