# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check both CLIs' Netlib certificates using HiGHS parsing and rational arithmetic."""

import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

from compare import digest
from parity import ROOT, run

sys.path.insert(0, str(ROOT / "scripts"))
from verify_rays import load, margin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("blood", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    binaries = {"rust": args.rust.resolve(), "blood": args.blood.resolve()}
    flags = "--method auto --iteration-limit 100000 --tolerance 1e-4"
    source = ROOT / ".cache/benchmarks/infeasible"
    failed = []
    with (ROOT / "benchmarks/infeasible.tsv").open() as manifest, args.results.open("x") as out:
        print(json.dumps(dict(binaries={k: digest(v) for k, v in binaries.items()},
                              flags=flags, timeout_s=10)), file=out)
        for case in csv.DictReader(manifest, delimiter="\t"):
            path = source / (case["name"] + ".mps")
            if digest(path) != case["mps_sha256"]:
                raise ValueError(f"{path} differs from manifest")
            _, lp = load(case, source)
            row = dict(name=path.name, sha256=case["mps_sha256"])
            for side, binary in binaries.items():
                try:
                    code, status, fields, _ = run(binary, path, flags, 10)
                    ray = fields.get("certificate", "")
                    prefix = "Infeasible { y: "
                    if code != 1 or status != "Infeasible" or not ray.startswith(prefix):
                        raise ValueError(f"exit {code}, status {status}, certificate missing or invalid")
                    y = json.loads(ray.removeprefix(prefix).removesuffix(" }"))
                    gap, passes = margin(lp, [Fraction(v) for v in y])
                    row[side] = dict(margin=float(gap), passes=passes, time=fields["time"])
                except (ValueError, OverflowError, subprocess.TimeoutExpired) as exc:
                    row[side] = dict(error=str(exc))
                    failed.append((path.name, side, str(exc)))
            print(json.dumps(row), file=out, flush=True)
    if failed:
        raise SystemExit(str(failed))
    print("Both sets of rays strictly separate every model")


if __name__ == "__main__":
    main()
