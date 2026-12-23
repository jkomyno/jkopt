"""Repeat the public cases where only one solver reached the manifest objective."""

import argparse
import json
import math
from pathlib import Path
import subprocess

from compare import digest
from parity import run
from public_cases import cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("blood", type=Path)
    parser.add_argument("survey", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--timeout", type=float, default=15)
    parser.add_argument("--only", nargs="+", help="recheck named files even if both executables timed out")
    args = parser.parse_args()
    binaries = {"rust": args.rust.resolve(), "blood": args.blood.resolve()}
    meta, *rows = map(json.loads, args.survey.read_text().splitlines())
    if meta["binaries"] != {key: digest(path) for key, path in binaries.items()}:
        parser.error("builds differ from the original survey")
    if not math.isfinite(args.timeout) or args.timeout <= meta["timeout_s"]:
        parser.error("provide a longer finite timeout")
    if args.only:
        missing = set(args.only) - {r["name"] for r in rows}
        if missing:
            parser.error(f"unknown models {sorted(missing)}")
    missed = []
    with args.results.open("x") as out:
        for row, (path, method, cost, sha) in zip(rows, cases(), strict=True):
            if row["method"] == "auto":
                method = "auto"
            if (path.name, method, cost, sha) != (
                row["name"], row["method"], row["objective"], row["sha256"]
            ):
                raise ValueError(f"survey differs from manifest at {path}")
            if args.only:
                if path.name not in args.only:
                    continue
            elif (row["rust"] == "pass") == (row["blood"] == "pass"):
                continue
            flags = f"--method {method} --iteration-limit 100000 --tolerance {meta.get('tolerance', '1e-6')}"
            record = dict(name=path.name, timeout_s=args.timeout, flags=flags,
                          sha256=sha, objective=cost)
            for side, binary in binaries.items():
                try:
                    code, status, fields, _ = run(binary, path, flags, args.timeout)
                    record[side] = dict(
                        status=status, exit=code, time=fields.get("time"),
                        residuals=fields.get("residuals"), iterations=fields.get("iterations"),
                        objective=fields.get("objective"),
                    )
                except subprocess.TimeoutExpired:
                    record[side] = dict(status="timeout")
            print(json.dumps(record), file=out, flush=True)
            print(path.name, record["rust"]["status"], record["blood"]["status"])
            answer = record["blood"]
            if answer["status"] != "Optimal" or answer["exit"] or not math.isclose(
                float(answer["objective"]), cost, rel_tol=1e-5, abs_tol=1e-5
            ):
                missed.append(path.name)
    if missed:
        raise SystemExit(f"Blood missed the reference objective on {missed}")


if __name__ == "__main__":
    main()
