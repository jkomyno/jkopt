#!/usr/bin/env python3
"""Download benchmark instances listed in a manifest into .cache/benchmarks/.

Each manifest pins a SHA-256 per instance. Cached files are reused only when
their hashes match, and downloads with a different hash are rejected.
"""

import argparse
import csv
import gzip
import hashlib
import pathlib
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
NETLIB_SOURCE = (
    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/"
    "f1cc423067407d55d579c9c35fb01edf860dbc24/{name}.mps.gz"
)
# The same commit is a submodule, read when checked out.
NETLIB_SUBMODULE = ROOT / "benchmarks" / "corpora" / "netlib"
NETLIB_LP = "https://netlib.org/lp"
EMPS_SHA256 = "fee41f544f6873a5e12bc598947828dc9964ef0676162e4df55e915760e2be22"
# Original distribution at https://www.doc.ic.ac.uk/~im/#DATA.
MAROS_SOURCE = "https://www.doc.ic.ac.uk/~im/"
MAROS_ARCHIVES = {
    "QPDATA1.ZIP": "1a851ba04d002c1e623367dd78a4c7d71730fc58f1296e7f83afa41e412b2323",
    "QPDATA2.ZIP": "8e96a76e3fcdac1999626926f3fa629fa7476b01a51b8d6cd312cc539e79994f",
    "QPDATA3.ZIP": "bc60bb823783ba10301ad48e4e8cca4d4af2a743ea739551ecb1c0ce40e21ed5",
}


def fetch_netlib(max_tier: int, only=None) -> int:
    manifest = ROOT / "benchmarks" / "netlib.tsv"
    cache = ROOT / ".cache" / "benchmarks" / "netlib"
    cache.mkdir(parents=True, exist_ok=True)
    failures = 0
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if int(row["tier"]) > max_tier:
                continue
            name = row["name"]
            if only and name not in only:
                continue
            archive = cache / f"{name}.mps.gz"
            if not archive.exists() or sha256(archive.read_bytes()) != row["sha256"]:
                url = NETLIB_SOURCE.format(name=name)
                local = NETLIB_SUBMODULE / f"{name}.mps.gz"
                if local.exists():
                    url, data = str(local), local.read_bytes()
                else:
                    with urllib.request.urlopen(url, timeout=60) as response:
                        data = response.read()
                if sha256(data) != row["sha256"]:
                    print(f"{name}: checksum mismatch for {url}", file=sys.stderr)
                    failures += 1
                    continue
                archive.write_bytes(data)
            (cache / f"{name}.mps").write_bytes(gzip.decompress(archive.read_bytes()))
    return failures


def download(url: str, expected: str) -> bytes:
    with urllib.request.urlopen(url, timeout=60) as response:
        data = response.read()
    if sha256(data) != expected:
        raise ValueError(f"checksum mismatch for {url}")
    return data


def fetch_infeasible(only=None) -> int:
    manifest = ROOT / "benchmarks" / "infeasible.tsv"
    cache = ROOT / ".cache" / "benchmarks" / "infeasible"
    cache.mkdir(parents=True, exist_ok=True)
    with manifest.open(newline="") as handle, tempfile.TemporaryDirectory() as tmp:
        emps = pathlib.Path(tmp) / "emps"
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row["name"]
            if only and name not in only:
                continue
            path = cache / f"{name}.mps"
            if path.exists() and sha256(path.read_bytes()) == row["mps_sha256"]:
                continue
            if not emps.exists():
                source = download(f"{NETLIB_LP}/data/emps.c", EMPS_SHA256)
                subprocess.run(
                    ["cc", "-std=c99", "-x", "c", "-", "-o", emps],
                    input=source, check=True,
                )
            compressed = download(f"{NETLIB_LP}/infeas/{name}", row["sha256"])
            data = subprocess.check_output([emps], input=compressed)
            if sha256(data) != row["mps_sha256"]:
                raise ValueError(f"{name}: expanded MPS checksum mismatch")
            path.write_bytes(data)
    return 0


def fetch_maros(only=None) -> int:
    manifest = ROOT / "benchmarks" / "maros.tsv"
    cache = ROOT / ".cache" / "benchmarks" / "maros"
    cache.mkdir(parents=True, exist_ok=True)
    with manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    failures = 0
    for name, expected in MAROS_ARCHIVES.items():
        if only and not any(r["archive"] == name and r["name"] in only for r in rows):
            continue
        archive = cache / name
        if not archive.exists() or sha256(archive.read_bytes()) != expected:
            with urllib.request.urlopen(MAROS_SOURCE + name, timeout=60) as response:
                data = response.read()
            if sha256(data) != expected:
                print(f"{name}: archive checksum mismatch", file=sys.stderr)
                failures += 1
                continue
            archive.write_bytes(data)
        with zipfile.ZipFile(archive) as files:
            for row in rows:
                if row["archive"] != name or (only and row["name"] not in only):
                    continue
                path = cache / f"{row['name']}.qps"
                if path.exists() and sha256(path.read_bytes()) == row["sha256"]:
                    continue
                data = files.read(row["member"])
                if sha256(data) != row["sha256"]:
                    print(f"{row['name']}: instance checksum mismatch", file=sys.stderr)
                    failures += 1
                    continue
                path.write_bytes(data)
    return failures


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("netlib", "infeasible", "maros"), default="netlib")
    parser.add_argument("--tier", type=int, default=2, help="highest Netlib tier to fetch")
    parser.add_argument("--only", nargs="+")
    args = parser.parse_args()
    if args.suite == "infeasible":
        return fetch_infeasible(args.only)
    failures = fetch_netlib(args.tier, args.only) if args.suite == "netlib" else fetch_maros(args.only)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
