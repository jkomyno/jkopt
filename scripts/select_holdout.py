# /// script
# requires-python = ">=3.12"
# ///
"""Select MIPLIB 2017 easy models that jkopt development has never used.

Candidates come from the pinned easy list. Every model named in the
benchmark manifest, the stress manifest or any tracked file is excluded.
The rest are ordered by a salted SHA-256 of their names, so the choice
cannot depend on solver results. Models are taken in that order while
their compressed size stays within the cap. The output manifest pins
each archive's digest and the reference from the solu file.
"""

import argparse
import csv
import hashlib
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://miplib.zib.de/downloads/"
EASY = (
    "easy-v20.test",
    "27ca8796ad02729c3d74f06aea7214b78a84ffaafa6af0ebc2365ba1aa3becd2",
)
SOLU = (
    "miplib2017-v38.solu",
    "10d8707da8d8ed9935af8ed94cb90fe62e038cc28aa7c653309470b9e8703ea7",
)
INSTANCES = "https://miplib.zib.de/WebData/instances/"
SALT = "jkopt-holdout-2026-12-14"
MANIFEST = ROOT / "benchmarks" / "holdout.tsv"
CACHE = ROOT / ".cache" / "benchmarks" / "holdout"


def fetch(url, digest=None):
    with urllib.request.urlopen(url, timeout=120) as response:
        data = response.read()
    if digest and hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"unexpected SHA-256 for {url}")
    return data


def references(text):
    """Map each name to (status, objective). Keep only opt, inf and best."""
    out = {}
    for line in text.splitlines():
        words = line.split()
        if len(words) >= 2 and words[0] in ("=opt=", "=best=", "=inf="):
            out[words[1]] = (words[0].strip("="), words[2] if len(words) > 2 else "")
    return out


def used_names():
    """Every word-like token in tracked text files, which covers model names."""
    files = subprocess.run(
        ["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True
    ).stdout.split(b"\0")
    tokens = set()
    for name in filter(None, files):
        try:
            text = (ROOT / name.decode()).read_text(encoding="utf-8")
        except (UnicodeDecodeError, IsADirectoryError, FileNotFoundError):
            continue
        tokens.update(re.findall(r"[A-Za-z0-9_.+-]+", text))
    return tokens


def restore(manifest):
    """Populate the cache from a frozen selection without repeating the draw."""
    if manifest.stem in ("", ".", ".."):
        raise ValueError("invalid cache directory")
    cache = CACHE.parent / manifest.stem
    cache.mkdir(parents=True, exist_ok=True)
    with manifest.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            name = row["name"] + ".mps.gz"
            if Path(name).name != name:
                raise ValueError(f"invalid model name {name}")
            path = cache / name
            digest = row["sha256"]
            if not re.fullmatch(r"[a-f0-9]{64}", digest):
                raise ValueError(f"invalid SHA-256 for {name}")
            if (
                path.exists()
                and hashlib.sha256(path.read_bytes()).hexdigest() == digest
            ):
                continue
            data = fetch(INSTANCES + name, digest)
            path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--restore", type=Path, help="fetch the pinned models in an existing manifest"
    )
    parser.add_argument("--count", type=int, default=60)
    parser.add_argument("--max-kib", type=int, default=1024, help="compressed size cap")
    args = parser.parse_args()
    if args.restore:
        restore(args.restore)
        return
    easy = fetch(BASE + EASY[0], EASY[1]).decode().split()
    refs = references(fetch(BASE + SOLU[0], SOLU[1]).decode())
    used = used_names()
    pool = [n.removesuffix(".mps.gz") for n in easy]
    pool = [n for n in pool if n not in used and n in refs]
    pool.sort(key=lambda n: hashlib.sha256(f"{SALT}:{n}".encode()).hexdigest())
    print(
        f"{len(easy)} easy models, {len(pool)} unused with references", file=sys.stderr
    )
    CACHE.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in pool:
        if len(rows) == args.count:
            break
        path = CACHE / f"{name}.mps.gz"
        if not path.exists():
            request = urllib.request.Request(INSTANCES + path.name, method="HEAD")
            with urllib.request.urlopen(request, timeout=60) as response:
                size = int(response.headers["Content-Length"])
            if size > args.max_kib << 10:
                continue
            path.write_bytes(fetch(INSTANCES + path.name))
        data = path.read_bytes()
        if len(data) > args.max_kib << 10:
            continue
        status, objective = refs[name]
        rows.append(
            {
                "name": name,
                "status": status,
                "objective": objective,
                "sha256": hashlib.sha256(data).hexdigest(),
                "development": "0",
            }
        )
    if len(rows) < args.count:
        parser.error(f"only {len(rows)} models fit the cap")
    with MANIFEST.open("w", newline="") as sink:
        writer = csv.DictWriter(
            sink, list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
