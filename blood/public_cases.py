"""Check the complete Netlib and Maros manifests against both release builds."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import platform

from compare import digest
from parity import check, ROOT


def cases():
    for suite, ext, method in (("netlib", "mps", "simplex"), ("maros", "qps", "pdhg")):
        manifest = ROOT / "benchmarks" / f"{suite}.tsv"
        with manifest.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                path = ROOT / ".cache/benchmarks" / suite / f"{row['name']}.{ext}"
                source = path if suite == "maros" else path.with_suffix(".mps.gz")
                if digest(source) != row["sha256"] or (
                    source != path and gzip.decompress(source.read_bytes()) != path.read_bytes()
                ):
                    raise ValueError(f"{path} differs from {manifest}")
                yield path, method, float(row["objective"]), digest(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path)
    parser.add_argument("blood", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("--timeout", type=float, default=3)
    parser.add_argument("--auto", action="store_true", help="use automatic selection at tolerance 1e-4")
    args = parser.parse_args()
    tolerance = "1e-4" if args.auto else "1e-6"
    binaries = {"rust": args.rust.resolve(), "blood": args.blood.resolve()}
    if binaries["rust"].samefile(binaries["blood"]):
        parser.error("two different executables required")
    inputs = list(cases())
    metadata = dict(
        platform=platform.platform(), timeout_s=args.timeout, workers=2, tolerance=tolerance,
        driver=digest(Path(__file__)), checks=digest(ROOT / "blood/parity.py"),
        binaries={k: digest(v) for k, v in binaries.items()},
    )

    def evaluate(item):
        i, (path, method, cost, sha) = item
        if args.auto:
            method = "auto"
        flags = f"--method {method} --iteration-limit 100000 --tolerance {tolerance}"
        row = dict(name=path.name, method=method, sha256=sha, objective=cost)
        for side in list(binaries)[::1 if i % 2 == 0 else -1]:
            try:
                row[side] = check(binaries[side], path, flags, "Optimal", cost, args.timeout)
            except ValueError as exc:
                row[side] = str(exc)
        return row

    rows = []
    with args.results.open("x") as out, ThreadPoolExecutor(2) as pool:
        print(json.dumps(metadata), file=out)
        for row in pool.map(evaluate, enumerate(inputs)):
            print(json.dumps(row), file=out, flush=True)
            rows.append(row)
            if row["rust"] != row["blood"]:
                print(row["name"], row["rust"], row["blood"], flush=True)
    if any(digest(v) != metadata["binaries"][k] for k, v in binaries.items()):
        raise RuntimeError("executable changed during survey")
    for side in binaries:
        print(side, sum(row[side] == "pass" for row in rows), "of", len(rows))
    return int(any(r["rust"] == "pass" and r["blood"] != "pass" for r in rows))


if __name__ == "__main__":
    raise SystemExit(main())
