# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare MILP allocation probes under the same LP cap, without a time limit."""

import argparse
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

from check_milp_forms import executable, prepare, selection, trials

DEFAULT_NODES = 64
FIELDS = (
    "name",
    "status",
    "objective",
    "bound",
    "violation",
    "nodes",
    "iterations",
    "allocations",
    "total_bytes",
    "peak_live_bytes",
)


def record(text, name, cap):
    rows = csv.DictReader(text.splitlines(), delimiter="\t")
    row = next(rows, {})
    if rows.fieldnames != list(FIELDS) or next(rows, None) is not None:
        raise ValueError(f"expected a single allocation record for {name}")
    return validate(row, name, cap)


def validate(row, name, cap):
    if row.get("name") != name or None in row or None in row.values():
        raise ValueError(f"mismatched allocation record for {name}")
    nodes, steps, calls, total, peak = (int(row[k]) for k in FIELDS[5:])
    if (
        not 0 <= nodes <= cap
        or row["status"] not in ("Optimal", "Infeasible", "NodeLimit", "NumericalError")
        or (row["status"] == "NodeLimit" and nodes != cap)
        or min(steps, calls, peak) < 0
        or peak > total
    ):
        raise ValueError(f"invalid allocation record for {name}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=executable)
    parser.add_argument("--baseline", type=executable, required=True)
    args, cases, orders = selection(parser, default_nodes=DEFAULT_NODES)
    programs = {"jkopt": args.binary, "baseline": args.baseline}
    keys = ("round", "form", "order", "node_limit")
    out = csv.DictWriter(
        sys.stdout, (*keys, "build", *FIELDS), delimiter="\t", lineterminator="\n"
    )
    out.writeheader()
    for case, _, fields, pair in trials(args, cases, orders, paired=True):
        with tempfile.TemporaryDirectory() as tmp:
            _, path, _ = prepare(case, Path(tmp), args.form, fields["order"])
            tags = {k: fields[k] for k in keys}
            for label in pair:
                result = subprocess.check_output(
                    [programs[label], str(args.nodes), path], text=True
                )
                data = record(result, path.stem, args.nodes)
                data["name"] = case["name"]
                out.writerow(dict(tags, build=label, **data))


if __name__ == "__main__":
    main()
