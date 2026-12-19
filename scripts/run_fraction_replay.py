"""Run paired reconstruction on the original integral cohort or separate stress LPs."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile


def rows(suite):
    with open(f"benchmarks/{suite}.tsv") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def inputs(suite, work):
    if suite == "stress":
        seen = {r["name"] for s in ("unseen", "transfer", "difficult", "netlib",
                                    "miplib", "holdout") for r in rows(s)}
        for row in rows("stress"):
            name = row["name"]
            path = Path(f".cache/benchmarks/stress/{name}.mps")
            if name in seen or path.stat().st_size > 32 * 1024**2:
                continue
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["mps_sha256"]:
                raise ValueError(f"{name} checksum mismatch")
            yield path
        return

    if suite == "holdout":
        for row in rows(suite):
            name = row["name"]
            raw = Path(f".cache/benchmarks/holdout/{name}.mps.gz").read_bytes()
            if hashlib.sha256(raw).hexdigest() != row["sha256"]:
                raise ValueError(f"{name} checksum mismatch")
            if int.from_bytes(raw[-4:], "little") <= 32 * 1024**2:
                path = work / f"{name}.mps"
                path.write_bytes(gzip.decompress(raw))
                yield path
        return

    cohort = {r["name"] for r in rows("results/repair-held")
              if r["arm"] == "normal" and r["integral"] == "true"}
    for group in ("unseen", "transfer", "difficult"):
        for row in rows(group):
            name = row["name"]
            if name not in cohort:
                continue
            raw = Path(f".cache/benchmarks/{group}/{name}.mps.gz").read_bytes()
            if hashlib.sha256(raw).hexdigest() != row["sha256"]:
                raise ValueError(f"{name} checksum mismatch")
            path = work / f"{name}.mps"
            path.write_bytes(gzip.decompress(raw))
            cohort.remove(name)
            yield path
    if cohort:
        raise ValueError(f"Unmatched inputs {cohort}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=["development", "stress", "holdout"])
    parser.add_argument("--reverse", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--denominator", action="store_true", help="test minimum primal scales")
    mode.add_argument("--dual", action="store_true", help="benchmark dual-first reconstruction")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        paths = sorted(inputs(args.suite, Path(work)), key=lambda p: p.stem,
                       reverse=args.reverse)
        flag = "--denominator" if args.denominator else "--dual" if args.dual else "--fractions"
        subprocess.run(["target/release/examples/cert_repair", flag, *paths],
                       check=True)


if __name__ == "__main__":
    main()
