"""Audit the archived experiment and emit the selected binary LP pairs."""

import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path
from statistics import median

from bit_archive import decode, encode
from bit_cost import frontier
from grid_certificate import forced, require

root = Path("benchmarks/results")


def rows(label):
    with (root / f"bits-{label}.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def audit():
    data = defaultdict(list)
    for r in rows("cost"):
        data[r["name"]].append(r)
    old = {
        r["name"]
        for path in root.glob("denominator-*-forward.tsv")
        for r in csv.DictReader(path.open(), delimiter="\t")
        if r["status"] == "ok"
    }
    arms = rows("recovery")
    for mode in ("rat", "active", "fit"):
        arm = [r for r in arms if r["mode"] == mode]
        require(len(arm) == len({r["name"] for r in arm}) == 65, "arm coverage")
        print(
            mode,
            sum(r["status"] == "ok" for r in arm),
            round(sum(float(r["ms"]) for r in arm), 2),
        )
    names = {r["name"] for r in arms if r["status"] == "ok"}
    require(names == data.keys(), "discovery coverage")
    print("new", sorted(names - old), "lost", sorted(old - names))
    totals = [0] * 3
    widths = [0] * 3
    selected = {}
    for name, group in data.items():
        vectors = [
            tuple(
                int(r[k]) for k in ("bytes", "row_bits", "products", "wide_rows", "nnz")
            )
            for r in group
        ]
        ids = frontier(vectors)
        require(ids == [i for i, r in enumerate(group) if int(r["pareto"])], "frontier")
        best = min(ids, key=lambda i: vectors[i])
        require(
            [best] == [i for i, r in enumerate(group) if int(r["selected"])],
            "selection",
        )
        selected[name] = group[best]
        for j, i in enumerate((0, min((0, 1), key=lambda i: vectors[i]), best)):
            totals[j] += vectors[i][0]
            widths[j] += vectors[i][3]
    print("bytes", totals, "wide", widths)
    print(
        "finite, isolate, exact",
        [
            sum(int(r[k]) > 0 for r in selected.values())
            for k in ["finite_k", "isolate_k", "exact_k"]
        ],
    )
    for order in ("forward", "reverse"):
        rates = rows(order)
        require(
            len(rates) == len(names) and {r["name"] for r in rates} == names,
            "Rust coverage",
        )
        require(all(r["local_ok"] == "true" for r in rates), "failed local replay")
        common = [r for r in rates if r["global_ok"] == "true"]
        x, y = ([int(r[k]) for r in common] for k in ("global_ns", "local_ns"))
        print(
            order,
            len(common),
            sum(x),
            sum(y),
            sum(x) / sum(y),
            sum(a > b for a, b in zip(x, y, strict=True)),
            median(a / b for a, b in zip(x, y, strict=True)),
        )
    encoded = bytearray()
    with gzip.open(root / "bits-selected.jsonl.gz", "rt") as stream:
        for p in map(json.loads, stream):
            r = selected.pop(p["name"])
            forced(p)
            block = encode(p["x"], p["dx"], bool(int(r["local"]))) + encode(
                p["y"], p["dy"], False
            )
            require(len(block) == int(r["bytes"]), "size")
            data = iter(block)
            for key in ("x", "y"):
                vals = decode(data, len(p[key]))
                require(
                    all(
                        t * p["d" + key] == z for t, z in zip(vals, p[key], strict=True)
                    ),
                    "wrong rational",
                )
            require(next(data, None) is None, "trailing bytes")
            encoded.extend(block)
    require(not selected and len(encoded) == totals[-1], "archive")
    return encoded


if __name__ == "__main__":
    audit()
