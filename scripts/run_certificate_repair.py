"""Run the frozen example on local MPS inputs, checking the compressed hashes."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile


def inputs(suite):
    if suite == "anchors":
        return [("miplib", name) for name in ("decomp2", "neos-3004026-krka")]
    models = []
    for group in ("unseen", "transfer", "difficult"):
        with open(f"benchmarks/{group}.tsv") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                models.append((group, row["name"]))
    return sorted(models, key=lambda pair: pair[1], reverse=suite == "reverse")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", choices=["anchors", "held", "reverse"])
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        paths = []
        for group, name in inputs(args.suite):
            with open(f"benchmarks/{group}.tsv") as stream:
                expected = next(row["sha256"] for row in csv.DictReader(stream, delimiter="\t")
                                if row["name"] == name)
            raw = Path(f".cache/benchmarks/{group}/{name}.mps.gz").read_bytes()
            if hashlib.sha256(raw).hexdigest() != expected:
                raise ValueError(f"{name} checksum mismatch")
            path = Path(work) / f"{name}.mps"
            path.write_bytes(gzip.decompress(raw))
            paths.append(path)
        subprocess.run(["target/release/examples/cert_repair", *paths], check=True)


if __name__ == "__main__":
    main()
