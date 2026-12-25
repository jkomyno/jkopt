"""Mittelmann's large continuous SOCP selection from the CBLIB archive."""

import csv
import gzip
import hashlib
import shutil
import struct
import urllib.request
import zlib
from pathlib import Path

MANIFEST = Path(__file__).resolve().parents[1] / "benchmarks/large-socp.tsv"


def selection(only):
    """Match ASU display names and CBLIB archive names in manifest order."""
    with MANIFEST.open() as source:
        cases = list(csv.DictReader((s for s in source if not s.startswith("#")), delimiter="\t"))
    if not only:
        return cases
    unknown = set(only) - {name for row in cases for name in (row["name"], row["asu"])}
    if unknown:
        raise ValueError(f"unknown instances {sorted(unknown)}")
    return [row for row in cases if row["name"] in only or row["asu"] in only]


def validate(path, case):
    """Match the upstream compressed length, gzip footer and any published file digest."""
    if path.stat().st_size != int(case["bytes"]):
        raise ValueError(f"{path.name}: wrong archive length")
    with path.open("rb") as source:
        source.seek(-8, 2)
        expected = struct.pack("<II", int(case["crc32"], 16), int(case["isize"]))
        if source.read(8) != expected:
            raise ValueError(f"{path.name}: wrong gzip footer")
        source.seek(0)
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    if case["sha256"] and digest != case["sha256"]:
        raise ValueError(f"{path.name}: checksum mismatch")
    return digest


def verified_digest(path, case):
    digest = validate(path, case)
    if not case["sha256"]:
        # Gzip checks the CRC and uncompressed size only when it reaches EOF.
        try:
            with gzip.open(path, "rb") as source:
                while source.read(1024 * 1024):
                    pass
        except (EOFError, gzip.BadGzipFile, zlib.error) as error:
            raise ValueError(f"{path.name}: invalid gzip payload") from error
    return digest


def fetch(path, case, url, context):
    """Resume interrupted downloads. Verify the payload before moving it into place."""
    if path.exists():
        return verified_digest(path, case)
    partial = path.with_suffix(".gz.part")
    start = partial.stat().st_size if partial.exists() else 0
    size = int(case["bytes"])
    if start < size:
        headers = {"Range": f"bytes={start}-"} if start else {}
        request = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(request, context=context, timeout=120) as response:
            if response.status == 206:
                if response.headers["Content-Range"] != f"bytes {start}-{size - 1}/{size}":
                    raise ValueError(f"{path.name}: wrong byte range")
            else:
                start = 0
            if response.headers.get("Content-Length") != str(size - start):
                raise ValueError(f"{path.name}: wrong response length")
            with partial.open("ab" if start else "wb") as target:
                shutil.copyfileobj(response, target, 1024 * 1024)
        if partial.stat().st_size < size:
            raise EOFError(f"{path.name}: incomplete download, run again to resume")
    try:
        digest = verified_digest(partial, case)
    except ValueError:
        partial.unlink()
        raise
    partial.replace(path)
    return digest
