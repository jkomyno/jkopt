"""Measure solve-time heap traffic in two unstripped Netlib or Maros binaries on macOS.

Run from the repository root with Python 3.12 or later. Each solve runs
alone. Only malloc events with the Rust Solver::solve frame count. Frees
are matched by address regardless of the freeing stack. Excludes parsing,
preexisting buffers, anonymous VM regions and allocator overhead.
"""

import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def summarize(events):
    live = {}
    count = total = current = peak = 0
    for line in events:
        if line.startswith("FREE "):
            current -= live.pop(line.split()[1].removesuffix(":"), 0)
        elif line.startswith("ALLOC ") and "6Solver5solve" in line:
            match = re.match(r"ALLOC\s+(0x[\da-fA-F]+)\S*\s+\[size=(\d+)\]", line)
            if not match:
                raise ValueError("unexpected malloc_history allocation format")
            address, size = match[1], int(match[2])
            if address in live:
                raise ValueError("missing free in allocation history")
            live[address] = size
            count += 1
            total += size
            current += size
            peak = max(peak, current)
    if not count:
        raise ValueError("no Solver::solve events found, check symbols and stack logging")
    if live:
        raise ValueError("unmatched allocations at exit, check trace completeness")
    return count, total, peak


def profile(binary, name, *, maros=False):
    if maros:
        options = ["--max-nnz", "1000000", "--tolerance", "1e-6"]
        status = 5
    else:
        options = ["--tier", "2", "--precision", "f64", "--tolerance", "1e-8"]
        status = 4
    with tempfile.TemporaryDirectory() as tmp:
        graph = Path(tmp) / "solve.memgraph"
        result = subprocess.run(
            ["leaks", "--noContent", "--fullStackHistory", f"--outputGraph={graph}",
             "--atExit", "--", binary.resolve(), *options, "--method", "auto", "--time-limit", "5",
             "--only", name],
            env=dict(os.environ, MallocStackLogging="full", MallocStackLoggingNoCompact="1"),
            stdout=subprocess.PIPE, text=True, check=True,
        )
        rows = [line.split("\t") for line in result.stdout.splitlines()
                if line.startswith(name + "\t")]
        if len(rows) != 1 or rows[0][status] != "Optimal":
            raise ValueError(f"expected one optimal solve for {name}")
        with subprocess.Popen(["malloc_history", graph, "-allEvents"],
                              stdout=subprocess.PIPE, text=True) as history:
            stats = summarize(history.stdout)
            if history.wait():
                raise RuntimeError("malloc_history failed")
        return int(rows[0][status + 1]), *stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--maros", action="store_true", help="profile the Maros QP harness")
    parser.add_argument("--only", nargs="+")
    args = parser.parse_args()
    if sys.platform != "darwin":
        parser.error("requires macOS leaks and malloc_history")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["name", "build", "iterations", "allocations", "total_bytes", "peak_live_bytes"])
    defaults = (["qsctap3", "qgrow22", "qshare1b"] if args.maros else
                ["maros", "degen3", "ganges", "etamacro", "modszk1"])
    for name in args.only or defaults:
        for label in ("before", "after"):
            writer.writerow([name, label, *profile(getattr(args, label), name, maros=args.maros)])


if __name__ == "__main__":
    main()
