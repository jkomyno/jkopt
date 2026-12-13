#!/usr/bin/env python3
"""Fetch checksum-pinned Mittelmann and MIPLIB inputs into .cache/benchmarks/stress."""

import argparse
import bz2
import csv
import gzip
import hashlib
import io
import shutil
import subprocess
import tempfile
from pathlib import Path

from fetch_benchmarks import EMPS_SHA256, NETLIB_LP, ROOT, download

MANIFEST = ROOT / "benchmarks" / "stress.tsv"
CACHE = ROOT / ".cache" / "benchmarks" / "stress"


def digest(path: Path) -> str:
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def fetch(row: dict[str, str], cache: Path, work: Path) -> Path:
    target = cache / f"{row['name']}.mps"
    if target.is_file() and digest(target) == row["mps_sha256"]:
        return target

    archive = io.BytesIO(download(row["url"], row["sha256"]))
    codec = {"gzip": gzip.open, "bzip2": bz2.open, "bzip2-emps": bz2.open}[
        row["format"]
    ]
    output = work / target.name
    with codec(archive, "rb") as source, output.open("wb") as sink:
        if row["format"] == "bzip2-emps":
            emps = work / "emps"
            if not emps.exists():
                subprocess.run(
                    ["cc", "-std=c99", "-x", "c", "-", "-o", emps],
                    input=download(f"{NETLIB_LP}/data/emps.c", EMPS_SHA256),
                    check=True,
                )
            with tempfile.TemporaryFile(dir=work) as packed:
                shutil.copyfileobj(source, packed)
                packed.seek(0)
                subprocess.run([emps], stdin=packed, stdout=sink, check=True)
        else:
            shutil.copyfileobj(source, sink)
    if digest(output) != row["mps_sha256"]:
        raise ValueError(f"{target.name} expanded MPS checksum mismatch")
    return output.replace(target)


def main() -> None:
    with MANIFEST.open(newline="") as source:
        rows = list(csv.DictReader(source, delimiter="\t"))
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--tier",
        type=int,
        choices=(1, 2, 3),
        default=1,
        help="highest tier to fetch (default 1)",
    )
    selection.add_argument(
        "--names",
        nargs="+",
        choices=[row["name"] for row in rows],
        metavar="NAME",
        help="fetch selected instances from benchmarks/stress.tsv",
    )
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=CACHE) as work:
        for row in rows:
            selected = (
                row["name"] in args.names
                if args.names
                else int(row["tier"]) <= args.tier
            )
            if selected:
                print(fetch(row, CACHE, Path(work)), flush=True)


if __name__ == "__main__":
    main()
