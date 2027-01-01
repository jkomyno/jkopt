# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Measure the same solves as a paired check_penalty_shapes.py table."""

import argparse
import csv
import math
import subprocess
import sys
import tempfile
from itertools import batched
from pathlib import Path

from check_penalty_shapes import generate, mps
from compare_milp_heap import FIELDS, executable, validate

KEY = ("suite", "seed", "order", "node_limit")
COUNTS = FIELDS[-3:]


def match(row, data, name):
    """Refuse a heap comparison that changed the solve or its answer."""
    validate(data, name, int(row["node_limit"]))
    if row["accepted"] != "1" or not 0 <= float(data["violation"]) <= 1e-8:
        raise ValueError(f"unverified solution for {name}")
    for key in ("status", "nodes", "iterations"):
        if row[key] != data[key]:
            raise ValueError(f"different {key} for {name}")
    for key in ("objective", "bound"):
        if not math.isfinite(float(data[key])) or float(row[key]) != float(data[key]):
            raise ValueError(f"different {key} for {name}")


def measure(rows, programs):
    # Parsing is outside the Rust counter. Batch inputs to amortize
    # process startup without changing what the allocator measures.
    rows = iter(rows)
    for block in batched(zip(rows, rows, strict=True), 64):
        with tempfile.TemporaryDirectory() as tmp:
            paths = []
            cap = block[0][0]["node_limit"]
            for a, b in block:
                keys = tuple(a[k] for k in KEY)
                if (
                    keys != tuple(b[k] for k in KEY)
                    or a["node_limit"] != cap
                    or {a["build"], b["build"]} != {"0", "1"}
                ):
                    raise ValueError(f"inconsistent pair {keys}")
                suite, seed, order, _ = keys
                case = generate(int(seed), suite)
                label = None if order == "original" else order
                if label is not None and label != "reverse":
                    label = int(label)
                path = Path(tmp) / f"model-{len(paths)}.mps"
                path.write_text(mps(case, label))
                paths.append(path)
            probes = []
            for program in programs:
                text = subprocess.check_output([program, cap, *paths], text=True)
                probe = csv.DictReader(text.splitlines(), delimiter="\t")
                if probe.fieldnames != list(FIELDS):
                    raise ValueError(f"invalid probe output from {program}")
                probes.append(probe)
            for path, pair, new, old in zip(paths, block, *probes, strict=True):
                for row in pair:
                    data = (new, old)[int(row["build"])]
                    match(row, data, path.stem)
                    yield [*(row[k] for k in KEY), row["build"], *(data[k] for k in COUNTS)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=executable)
    parser.add_argument("--baseline", type=executable, required=True)
    parser.add_argument("--trials", type=Path, required=True)
    args = parser.parse_args()
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    output.writerow((*KEY, "build", *COUNTS))
    with args.trials.open() as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        output.writerows(measure(rows, (args.binary, args.baseline)))
