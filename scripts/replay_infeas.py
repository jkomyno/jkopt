# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Audit binary64 LP certificates, archive labels and independent fractional replay."""

import argparse
import csv
import gzip
import hashlib
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import highspy
import verify_decimal_hsd
import verify_hsd
from verify_maros import restore_small_entries

ROOT = Path(__file__).resolve().parents[1]
HEADER = [
    "name",
    "reference",
    "build",
    "limit",
    "status",
    "iterations",
    "seconds",
    "rust_replay",
    "agreement",
    "on_time",
    "fraction_replay",
    "margin",
    "passes",
    "paired",
    "decimal_slope",
    "accepted",
    "error",
]


def replay(case, mps, witness, row):
    """Rebuild the binary64 LP, then check every row with rational arithmetic."""
    highs = highspy.Highs()
    highs.silent()
    if highs.readModel(str(mps)) == highspy.HighsStatus.kError:
        raise ValueError("checker could not read MPS")
    if highs.getHessianNumNz() or highs.ensureRowwise() != highspy.HighsStatus.kOk:
        raise ValueError("expected a row-oriented linear model")
    lp = highs.getLp()
    expected = tuple(int(case[key]) for key in ("n_vars", "n_cons", "nnz"))
    if len(lp.a_matrix_.value_) != expected[2]:
        _, threshold = highs.getOptionValue("small_matrix_value")
        restore_small_entries(mps.read_bytes(), lp, threshold)
    shape = lp.num_col_, lp.num_row_, len(lp.a_matrix_.value_)
    if shape != expected:
        raise ValueError(f"checker shape {shape} differs from {expected}")
    paired = False
    try:
        proof, margin, passes = verify_hsd.check(lp, witness, paired)
    except ValueError as error:
        if str(error) != "no strict separation":
            raise
        paired = True
        proof, margin, passes = verify_hsd.check(lp, witness, paired)
    if proof != row["rust_replay"] or margin <= 0:
        raise ValueError("inconsistent witness")
    row.update(fraction_replay=proof, margin=str(margin), passes=passes, paired=paired)
    if (
        proof == "infeasible"
        and row["reference"] == "unbounded"
        and case["name"] in verify_decimal_hsd.INPUTS.values()
    ):
        decimal = (
            ROOT / "benchmarks/results/hsd-exact" / (case["name"] + ".decimal.tsv")
        )
        name, slope = verify_decimal_hsd.check(mps, decimal)
        if name != case["name"]:
            raise ValueError("unexpected decimal model")
        row["decimal_slope"] = str(slope)
    row["accepted"] = row["on_time"] and row["agreement"]


def trial(binary, case, mps, directory, seconds, build):
    marker = directory / "marker"
    witness = directory / "witness"
    for path in (marker, witness):
        path.unlink(missing_ok=True)
    reference = {"primal": "infeasible", "dual": "unbounded"}[case["subset"]]
    row = {
        "name": case["name"],
        "reference": reference,
        "build": build,
        "limit": seconds,
        "status": "Error",
        "accepted": False,
    }
    try:
        run = subprocess.run(
            [
                binary.resolve(),
                "relaxation",
                mps,
                str(seconds),
                "1e-4",
                "0",
                marker,
                witness,
            ],
            env=dict(
                os.environ,
                JKOPT_DEVICE="cpu",
                JKOPT_PRECISION="f64",
                JKOPT_METHOD="hsd",
                JKOPT_THREADS="1",
            ),
            capture_output=True,
            text=True,
            timeout=seconds * 3 + 15,
            check=True,
        )
        _, ns, status, steps, _, _, _, method = run.stdout.strip().split("\t")
        elapsed = int(ns) / 1e9
        if method != "hsd" or elapsed < 0:
            raise ValueError("unexpected worker result")
        row.update(
            status=status,
            iterations=int(steps),
            seconds=elapsed,
            on_time=elapsed <= seconds,
        )
        if marker.exists():
            proof = marker.read_text()
            if proof != status.lower() or proof not in ("infeasible", "unbounded"):
                raise ValueError("invalid proof marker")
            row.update(rust_replay=proof, agreement=proof == reference)
            replay(case, mps, witness, row)
        elif status in ("Infeasible", "Unbounded"):
            raise ValueError("missing proof marker")
    except (
        ArithmeticError,
        OSError,
        KeyError,
        ValueError,
        subprocess.SubprocessError,
    ) as error:
        row["error"] = str(error)
    row.setdefault("error", "-")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workers", type=Path, nargs="+", help="saved trace workers")
    parser.add_argument("--additional", action="store_true")
    parser.add_argument(
        "--cache", type=Path, default=ROOT / ".cache/benchmarks/miplib2017-infeas"
    )
    parser.add_argument(
        "--seconds",
        nargs="+",
        type=float,
        default=[3.0],
        help="retry at larger limits only when the worker supplied no proof",
    )
    parser.add_argument("--only", nargs="+")
    parser.add_argument(
        "--witnesses", type=Path, help="new directory for exported witnesses"
    )
    args = parser.parse_args()
    if (
        not all(0 < x < math.inf for x in args.seconds)
        or sorted(set(args.seconds)) != args.seconds
    ):
        parser.error("budgets must be positive, finite and strictly increasing")
    manifest = "miplib-infeas-next.tsv" if args.additional else "miplib-infeas.tsv"
    with (ROOT / "benchmarks" / manifest).open() as f:
        cases = list(csv.DictReader(f, delimiter="\t"))
    if args.only:
        cases = [c for c in cases if c["name"] in args.only]
        if len(cases) != len(set(args.only)):
            parser.error("unknown archive name")
    if args.witnesses:
        args.witnesses.mkdir(parents=True)
    writer = csv.DictWriter(sys.stdout, HEADER, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    workers = list(enumerate(args.workers))
    errors = trials = proofs = 0
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        for i, case in enumerate(cases):
            name = case["name"]
            data = (args.cache / (name + ".mps.gz")).read_bytes()
            if hashlib.sha256(data).hexdigest() != case["sha256"]:
                raise ValueError(f"{name} archive hash mismatch")
            mps = directory / "input.mps"
            mps.write_bytes(gzip.decompress(data))
            for build, binary in workers[:: (-1 if i % 2 else 1)]:
                for seconds in args.seconds:
                    row = trial(binary, case, mps, directory, seconds, build)
                    writer.writerow(row)
                    sys.stdout.flush()
                    trials += 1
                    errors += int(row["error"] != "-")
                    if "rust_replay" in row:
                        proofs += 1
                        if args.witnesses and (directory / "witness").exists():
                            (directory / "witness").replace(
                                args.witnesses / f"{name}-{build}.tsv"
                            )
                        break
    print(f"{trials} trials, {proofs} Rust proofs, {errors} errors", file=sys.stderr)
    return int(errors > 0)


if __name__ == "__main__":
    sys.exit(main())
