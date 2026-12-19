"""Install the pinned 240-instance MIPLIB benchmark from the official ZIP."""

import argparse
import csv
import hashlib
import shutil
import urllib.request
from pathlib import Path
from zipfile import ZipFile

from run_stress import ROOT

SHA256 = "c756eefd544d83b31809306b45d3549a1a5b9378e6aa78b68738b1a3b6a418fa"
URL = "https://miplib.zib.de/downloads/benchmark.zip"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "archive", type=Path, nargs="?", help=f"a local copy of {URL}; downloaded when omitted"
    )
    args = parser.parse_args()
    if args.archive is None:
        args.archive = ROOT / ".cache" / "benchmarks" / "benchmark.zip"
        if not args.archive.exists():
            args.archive.parent.mkdir(parents=True, exist_ok=True)
            partial = args.archive.with_suffix(".part")
            with urllib.request.urlopen(URL, timeout=120) as response, partial.open("wb") as out:
                shutil.copyfileobj(response, out)
            partial.replace(args.archive)
    with args.archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256:
            parser.error("unexpected benchmark.zip SHA-256")
    dest = ROOT / ".cache" / "benchmarks" / "miplib"
    dest.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.archive) as z, (ROOT / "benchmarks" / "miplib.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        names = {r["name"] + ".mps.gz" for r in rows}
        if len(names) != 240 or names != set(z.namelist()):
            parser.error("archive and manifest disagree")
        for row in rows:
            name = row["name"] + ".mps.gz"
            data = z.read(name)
            if hashlib.sha256(data).hexdigest() != row["sha256"]:
                raise ValueError(name)
            path = dest / name
            if not path.exists() or path.read_bytes() != data:
                path.write_bytes(data)


if __name__ == "__main__":
    main()
