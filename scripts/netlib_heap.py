"""Measure heap traffic in paired Netlib, Maros, CBLIB or MILP binaries on macOS.

Run from the repository root with Python 3.12 or later. Each solve runs
alone. Use --milp-nodes with two jkopt executables and uncompressed MPS
files in --only to trace the pdlp scope at a fixed node limit. Use
--allow-optimal for an end-to-end comparison including early proofs. For --cblib
pass harness input files from compare_cblib.jkopt_input in --only.
Count malloc events under Solver::solve by default. The pdlp scope
also captures setup and other calls into the solver module. The refactor
scope isolates numeric refactorization when its stack frame is visible. Frees
are matched by address regardless of the freeing stack. Excludes parsing,
preexisting buffers, anonymous VM regions and allocator overhead.
On Netlib, --sample-refactor permits an empty refactor trace only after
checking the enclosing solve trace and sampling the same factorization
in a second run with the same iteration count.
"""

import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


class MissingFrame(ValueError):
    """The selected stack frame had no allocation events."""


def summarize(events, frame="6Solver5solve"):
    live = {}
    count = total = current = peak = 0
    for line in events:
        if line.startswith("FREE "):
            current -= live.pop(line.split()[1].removesuffix(":"), 0)
        elif line.startswith("ALLOC ") and frame in line:
            # The linker can share a Vec growth routine across types.
            # A parser allocation can then carry a solver type in its
            # symbol. Keep MpsModel::solve_milp, which runs after parsing.
            if frame == "pdlp" and (
                "5jkopt3mps5parse" in line
                or "5jkopt3mps10parse_with" in line
                or "jkopt::mps::parse" in line
            ):
                continue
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
        raise MissingFrame(f"no {frame} events found, check symbols and stack logging")
    if live:
        raise ValueError("unmatched allocations at exit, check trace completeness")
    return count, total, peak


def allocation_stats(graph, frame):
    with subprocess.Popen(["malloc_history", graph, "-allEvents"],
                          stdout=subprocess.PIPE, text=True) as history:
        try:
            return summarize(history.stdout, frame)
        finally:
            history.stdout.close()
            if history.wait():
                raise RuntimeError("malloc_history failed")


def check_sample(stack, output, name, iterations):
    rows = [line.split("\t") for line in output.splitlines() if line.startswith(name + "\t")]
    if len(rows) != 1 or rows[0][4:6] != ["Optimal", str(iterations)]:
        raise ValueError("the sampled LP did not reproduce the traced solve")
    if not any("5schur" in line and "6Blocks8refactor" in line for line in stack.splitlines()):
        raise MissingFrame("sample did not observe Blocks::refactor")


def confirm_refactor(binary, options, name, iterations, graph):
    # First require a complete, symbolized history around the empty scope.
    allocation_stats(graph, "6Solver5solve")
    stack = graph.with_suffix(".sample")
    with subprocess.Popen([binary.resolve(), *options], stdout=subprocess.PIPE,
                          text=True) as solver:
        subprocess.run(["sample", str(solver.pid), "1", "1", "-file", stack], check=True)
        output, _ = solver.communicate()
        if solver.returncode:
            raise RuntimeError("sampled Netlib solve failed")
    check_sample(stack.read_text(), output, name, iterations)
    return 0, 0, 0


def profile(binary, name, *, maros=False, method="auto", tolerance=None, scope="solve",
            milp_nodes=None, cblib=False, allow_optimal=False, sample_refactor=False):
    if milp_nodes is not None:
        options = ["solve", name, "--method", "milp", "--node-limit", str(milp_nodes),
                   "--tolerance", tolerance or "1e-6"]
    elif cblib:
        options = [name, "--method", method, "--time-limit", "60", "--tolerance",
                   tolerance or "1e-8", "--precision", "f64", "--device", "cpu"]
    elif maros:
        options = ["--max-nnz", "1000000", "--tolerance", tolerance or "1e-6"]
        status = 5
    else:
        options = ["--tier", "2", "--precision", "f64", "--tolerance", tolerance or "1e-8"]
        status = 4
    if milp_nodes is None and not cblib:
        options.extend(["--method", method, "--time-limit", "5", "--only", name])
    with tempfile.TemporaryDirectory() as tmp:
        graph = Path(tmp) / "solve.memgraph"
        result = subprocess.run(
            ["leaks", "--noContent", "--fullStackHistory", f"--outputGraph={graph}",
             "--atExit", "--", binary.resolve(), *options],
            env=dict(os.environ, MallocStackLogging="full", MallocStackLoggingNoCompact="1"),
            stdout=subprocess.PIPE, text=True, check=milp_nodes is None,
        )
        if milp_nodes is not None:
            if result.returncode not in (0, 1):
                result.check_returncode()
            iterations = node_limit_iterations(result.stdout, milp_nodes, allow_optimal=allow_optimal)
        elif cblib:
            # leaks may append its own report after the harness output.
            rows = [line.split("\t") for line in result.stdout.splitlines()
                    if line.startswith("Optimal\t")]
            if len(rows) != 1:
                raise ValueError(f"expected one optimal solve for {name}")
            iterations = int(rows[0][1])
        else:
            rows = [line.split("\t") for line in result.stdout.splitlines()
                    if line.startswith(name + "\t")]
            if len(rows) != 1 or rows[0][status] != "Optimal":
                raise ValueError(f"expected one optimal solve for {name}")
            iterations = int(rows[0][status + 1])
        frame = {"solve": "6Solver5solve", "pdlp": "pdlp", "refactor": "refactor"}[scope]
        try:
            stats = allocation_stats(graph, frame)
        except MissingFrame:
            if not sample_refactor or scope != "refactor":
                raise
            stats = confirm_refactor(binary, options, name, iterations, graph)
        return iterations, *stats


def node_limit_iterations(output, nodes, *, allow_optimal=False):
    """Reject an early stop or truncated output in a fixed-work comparison."""
    fields = dict(parts for line in output.splitlines() if len(parts := line.split()) == 2)
    early = (allow_optimal and fields.get("status") == "Optimal"
             and 0 <= int(fields.get("nodes", "-1")) <= nodes)
    if not early and (fields.get("status") != "NodeLimit" or fields.get("nodes") != str(nodes)):
        raise ValueError(f"expected a MILP solve stopped at {nodes} nodes")
    iterations = int(fields.get("iterations", "-1"))
    if iterations < 0:
        raise ValueError("missing or negative MILP iteration count")
    return iterations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    model = parser.add_mutually_exclusive_group()
    model.add_argument("--cblib", action="store_true", help="profile the CBLIB harness on text paths")
    model.add_argument("--maros", action="store_true", help="profile the Maros QP harness")
    model.add_argument("--milp-nodes", type=int, help="profile jkopt solve on MPS paths in --only")
    parser.add_argument("--only", nargs="+")
    parser.add_argument("--method", choices=("auto", "hsd", "pdhg"), default="auto")
    parser.add_argument("--tolerance")
    parser.add_argument("--scope", choices=("solve", "pdlp", "refactor"), default="solve")
    parser.add_argument("--sample-refactor", action="store_true",
                        help="confirm empty refactor traces by sampling a second Netlib solve")
    parser.add_argument("--allow-optimal", action="store_true",
                        help="also accept MILP optimality at or before the specified node limit")
    args = parser.parse_args()
    if args.sample_refactor and (args.scope != "refactor" or args.maros or args.cblib
                                or args.milp_nodes is not None):
        parser.error("--sample-refactor requires --scope refactor on Netlib")
    if args.method == "hsd" and (args.maros or args.cblib or args.milp_nodes is not None):
        parser.error("--method hsd requires Netlib LPs")
    if args.allow_optimal and args.milp_nodes is None:
        parser.error("--allow-optimal requires --milp-nodes")
    if args.cblib:
        if not args.only:
            parser.error("--cblib needs input paths in --only")
        args.scope = "pdlp"
    if args.milp_nodes is not None:
        if args.milp_nodes <= 0 or not args.only or args.method != "auto":
            parser.error("--milp-nodes needs a positive limit and --only MPS paths without --maros or --method")
        args.scope = "pdlp"
    if sys.platform != "darwin":
        parser.error("requires macOS leaks and malloc_history")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["name", "build", "iterations", "allocations", "total_bytes", "peak_live_bytes"])
    defaults = (["qsctap3", "qgrow22", "qshare1b"] if args.maros else
                ["maros", "degen3", "ganges", "etamacro", "modszk1"])
    for name in args.only or defaults:
        for label in ("before", "after"):
            stats = profile(getattr(args, label), name, maros=args.maros,
                            method=args.method, tolerance=args.tolerance, scope=args.scope,
                            milp_nodes=args.milp_nodes, cblib=args.cblib,
                            allow_optimal=args.allow_optimal, sample_refactor=args.sample_refactor)
            writer.writerow([Path(name).stem if args.milp_nodes or args.cblib else name, label, *stats])


if __name__ == "__main__":
    main()
