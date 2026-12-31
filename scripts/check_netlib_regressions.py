# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Alternate two frozen direct-feature netlib binaries and flag lost checks."""

import argparse
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import compare_netlib as net


def trial(binary, cases, options):
    with tempfile.TemporaryDirectory() as tmp:
        result = subprocess.run(
            [
                binary.resolve(),
                "--tier",
                "2",
                "--method",
                options.method,
                "--precision",
                "f64",
                "--tolerance",
                str(options.tolerance),
                "--time-limit",
                str(options.time_limit),
                "--points",
                tmp,
                *(["--only", cases[0]["name"]] if len(cases) == 1 else []),
            ],
            cwd=net.ROOT,
            capture_output=True,
            check=True,
            text=True,
        )
        stats = {
            r["name"]: r
            for r in csv.DictReader(result.stdout.splitlines(), delimiter="\t")
        }
        for case in cases:
            name = case["name"]
            row = stats[name]
            _, lp = net.load(case, net.ROOT / ".cache/benchmarks/netlib")
            point = net.read_point(Path(tmp) / f"{name}.tsv", lp)
            checked = net.score(lp, case, (row["status"], *point), options)
            yield name, row["iterations"], checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--method", choices=("auto", "simplex"), default="auto")
    parser.add_argument(
        "--only", nargs="+", help="run named models as separate paired solves"
    )
    parser.add_argument("--rounds", type=int, default=2)
    options = parser.parse_args()
    if options.rounds < 2 or options.rounds % 2:
        parser.error("use an even round count of at least two to balance build order")
    options.tolerance = 1e-8
    options.time_limit = 10.0
    with (net.ROOT / "benchmarks/netlib.tsv").open() as source:
        cases = [
            r for r in csv.DictReader(source, delimiter="\t") if int(r["tier"]) <= 2
        ]

    batches = [cases]
    if options.only:
        by_name = {r["name"]: r for r in cases}
        if (
            len(set(options.only)) != len(options.only)
            or not set(options.only) <= by_name.keys()
        ):
            parser.error(
                "model names must be distinct and present in the tier 2 manifest"
            )
        batches = [[by_name[name]] for name in options.only]

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["round", "solver", "name", "iterations", *net.Score._fields])
    binaries = {"before": options.before, options.method: options.after}
    failures = {name: set() for name in binaries}
    for i in range(1, options.rounds + 1):
        order = tuple(binaries) if i % 2 else tuple(reversed(binaries))
        for batch in batches if i % 2 else reversed(batches):
            for label in order:
                for name, iterations, score in trial(binaries[label], batch, options):
                    writer.writerow([i, label, name, iterations, *score])
                    if (
                        not score.verified
                        or not score.objective_error <= options.tolerance
                    ):
                        failures[label].add(name)
    lost = failures[options.method] - failures["before"]
    if lost:
        raise SystemExit(f"Lost verified models: {sorted(lost)}")


if __name__ == "__main__":
    main()
