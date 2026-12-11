#!/usr/bin/env python3
"""Download benchmark instances listed in a manifest into .cache/benchmarks/.

Each manifest row pins the SHA-256 of the compressed file. A cached file is
reused only if its hash matches; a download whose hash differs is rejected.
"""

import argparse
import csv
import gzip
import hashlib
import pathlib
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
SOURCES = {
    "netlib": "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/"
    "f1cc423067407d55d579c9c35fb01edf860dbc24/{name}.mps.gz",
}


def fetch(suite: str, max_tier: int) -> int:
    manifest = ROOT / "benchmarks" / f"{suite}.tsv"
    cache = ROOT / ".cache" / "benchmarks" / suite
    cache.mkdir(parents=True, exist_ok=True)
    failures = 0
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row["tier"]) > max_tier:
                continue
            name = row["name"]
            archive = cache / f"{name}.mps.gz"
            if not archive.exists() or sha256(archive.read_bytes()) != row["sha256"]:
                url = SOURCES[suite].format(name=name)
                with urllib.request.urlopen(url, timeout=60) as response:
                    data = response.read()
                if sha256(data) != row["sha256"]:
                    print(f"{name}: checksum mismatch for {url}", file=sys.stderr)
                    failures += 1
                    continue
                archive.write_bytes(data)
            (cache / f"{name}.mps").write_bytes(gzip.decompress(archive.read_bytes()))
    return failures


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=sorted(SOURCES), default="netlib")
    parser.add_argument("--tier", type=int, default=2, help="highest tier to fetch")
    args = parser.parse_args()
    return 1 if fetch(args.suite, args.tier) else 0


if __name__ == "__main__":
    sys.exit(main())
