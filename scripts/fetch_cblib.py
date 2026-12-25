# /// script
# requires-python = ">=3.12"
# dependencies = ["certifi==2026.11.20"]
# ///
"""Fetch the continuous CBLIB second-order cone programs pinned in benchmarks/cblib.tsv.

Use --large-socp for the separate 18-model Mittelmann selection.
With --select, rebuild the manifest instead. The selection scans every CBLIB instance
whose compressed file is at most --max-bytes and keeps, ordered by name, each one that
scripts/cbf.py can express and that has at least one Q or QR cone: no integer variables,
no PSD, power or exponential cones. Each kept file is pinned by SHA-256.
"""

import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import io
import re
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import cbf
import certifi
import large_socp

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / ".cache/benchmarks/cblib"
MANIFEST = ROOT / "benchmarks/cblib.tsv"
SOURCE = "https://cblib.zib.de/download/all/"
# MOSEK objectives for the CBLIB 2014 set, as published with the library's scripts.
STATS = ("https://raw.githubusercontent.com/HFriberg/cblib-base/"
         "e9c08e93d30f4c98e96e2dacc3faf9b045383963/cblib/instances/stat.set-cblib2014.csv")
FIELDS = ("name", "vars", "cons", "nnz", "soc", "rsoc", "largest", "bytes", "objective", "sha256")
SCAN = ("name", "bytes", "sha256", "verdict", "vars", "cons", "nnz", "soc", "rsoc", "largest")


def sha256(data):
    return hashlib.sha256(data).hexdigest()


# Some Python builds lack the root that signs cblib.zib.de.
CONTEXT = ssl.create_default_context(cafile=certifi.where())


def get(url, attempts=4):
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(url, timeout=120, context=CONTEXT) as response:
                return response.read()
        except OSError:
            if attempt + 1 == attempts:
                raise
            time.sleep(2**attempt)


def listing():
    """Name and listed size of every instance in the CBLIB directory index."""
    sizes = {}
    pattern = re.compile(r'href="([^"/]+)\.cbf\.gz">.*?\s([\d.]+)([KMG]?)\s*$')
    for line in get(SOURCE).decode().splitlines():
        if match := pattern.search(line):
            scale = {"": 1, "K": 2**10, "M": 2**20, "G": 2**30}[match[3]]
            sizes[match[1]] = float(match[2]) * scale
    return sizes


def inspect(name):
    data = get(f"{SOURCE}{name}.cbf.gz")
    row = {"name": name, "bytes": len(data), "sha256": sha256(data)}
    try:
        model = cbf.read(gzip.decompress(data).decode())
    except cbf.Unsupported as error:
        return row | {"verdict": f"unsupported {error}"}, None
    cones = model.var_cones + model.con_cones
    soc = [size for kind, size in cones if kind == "Q"]
    rsoc = [size for kind, size in cones if kind == "QR"]
    row |= {"verdict": "ok" if soc or rsoc else "no Q or QR cone", "vars": model.n,
            "cons": model.m, "nnz": len({(i, j) for i, j, _ in model.a}), "soc": len(soc),
            "rsoc": len(rsoc), "largest": max(soc + rsoc, default=0)}
    return row, data


def references():
    """Primal objectives of CBLIB 2014 instances whose primal and dual are both feasible."""
    local = Path(__file__).resolve().parents[1] / "benchmarks/corpora/cblib-base" / STATS.split("/", 6)[-1]
    data = local.read_bytes() if local.exists() else get(STATS)
    objectives = {}
    for row in csv.reader(io.StringIO(data.decode()), delimiter=";"):
        if len(row) > 8 and row[3] == "FEASIBILITY" and row[6] == "FEASIBILITY":
            objectives[row[1]] = row[5]
    return objectives, sha256(data)


def select(max_bytes, jobs):
    CACHE.mkdir(parents=True, exist_ok=True)
    scan_path = CACHE / "scan.tsv"
    scanned = {}
    if scan_path.exists():
        with scan_path.open(newline="") as handle:
            scanned = {row["name"]: row for row in csv.DictReader(handle, delimiter="\t")}
    # Apache rounds listed sizes, so the listing only narrows what to download.
    names = sorted(name for name, size in listing().items() if size <= 1.05 * max_bytes + 1024)
    missing = [name for name in names if name not in scanned]
    print(f"{len(names)} listed candidates, {len(missing)} to scan", file=sys.stderr)
    try:  # Keep finished scans so an interrupted selection resumes where it stopped.
        with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
            for done, (row, data) in enumerate(pool.map(inspect, missing), 1):
                scanned[row["name"]] = row
                if data is not None and row["verdict"] == "ok":
                    (CACHE / f"{row['name']}.cbf.gz").write_bytes(data)
                if done % 100 == 0:
                    print(f"scanned {done}/{len(missing)}", file=sys.stderr)
    finally:
        with scan_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, SCAN, delimiter="\t", lineterminator="\n",
                                    restval="")
            writer.writeheader()
            writer.writerows(scanned[name] for name in sorted(scanned))
    objectives, stats_digest = references()
    kept = [scanned[name] for name in names
            if scanned[name]["verdict"] == "ok" and int(scanned[name]["bytes"]) <= max_bytes]
    with MANIFEST.open("w", newline="") as handle:
        handle.write(f"# max_bytes={max_bytes} stats_sha256={stats_digest}\n")
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(row | {"objective": objectives.get(row["name"], "")} for row in kept)
    print(f"kept {len(kept)} of {len(names)} scanned instances", file=sys.stderr)


def rows():
    with MANIFEST.open(newline="") as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")),
                                   delimiter="\t"))


def fetch_large(cases):
    CACHE.mkdir(parents=True, exist_ok=True)
    failures = 0
    for case in cases:
        path = CACHE / f"{case['name']}.cbf.gz"
        try:
            digest = large_socp.fetch(path, case, SOURCE + path.name, CONTEXT)
        except (OSError, EOFError, ValueError) as error:
            print(f"{path.name}: {error}", file=sys.stderr)
            failures += 1
            continue
        print(f"{digest}  {path}", flush=True)
    return failures


def fetch(only=None):
    CACHE.mkdir(parents=True, exist_ok=True)
    failures = 0
    for row in rows():
        if only and row["name"] not in only:
            continue
        path = CACHE / f"{row['name']}.cbf.gz"
        if not path.exists() or sha256(path.read_bytes()) != row["sha256"]:
            data = get(f"{SOURCE}{row['name']}.cbf.gz")
            if sha256(data) != row["sha256"]:
                print(f"{row['name']}: checksum mismatch", file=sys.stderr)
                failures += 1
                continue
            path.write_bytes(data)
        print(path)
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--large-socp", action="store_true",
                       help="fetch the 18 Mittelmann models (about 4.2 GiB), with resume")
    group.add_argument("--select", action="store_true", help="rescan CBLIB and rewrite the manifest")
    parser.add_argument("--max-bytes", type=int, default=2**24, help="compressed size cap for --select")
    parser.add_argument("--jobs", type=int, default=4, help="parallel downloads for --select")
    parser.add_argument("--only", nargs="+", help="fetch only these pinned instances")
    options = parser.parse_args()
    if options.large_socp:
        try:
            cases = large_socp.selection(options.only)
        except ValueError as error:
            parser.error(str(error))
        return 1 if fetch_large(cases) else 0
    if options.only:
        if options.select:
            parser.error("--only cannot be used with --select")
        missing = set(options.only) - {row["name"] for row in rows()}
        if missing:
            parser.error(f"unknown instances {sorted(missing)}")
    if options.select:
        select(options.max_bytes, options.jobs)
        return 0
    return 1 if fetch(options.only) else 0


if __name__ == "__main__":
    sys.exit(main())
