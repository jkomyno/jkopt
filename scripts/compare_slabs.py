"""Audit the archived projection and variable-denominator controls."""

import csv
import json
from pathlib import Path

from grid_certificate import require

root = Path("benchmarks/results")


def read(label):
    with (root / f"slab-{label}.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def audit(order):
    paired = read(order)
    direct = read("direct" if order == "forward" else "direct-reverse")
    results = {}
    for mode in ("base", "project", "direct"):
        rows = direct if mode == "direct" else [r for r in paired if r["mode"] == mode]
        names = {r["name"] for r in rows}
        require(len(rows) == len(names) == 16, "incomplete control")
        rates = {}
        for r in rows:
            d = (
                int(r["replayed_dx"])
                if mode == "direct"
                else int(r["hit"]) * int(r["target"])
            )
            require(not d or float(r["total_ms"]) <= 2000, "late result")
            rates[r["name"]] = d
        results[mode] = rates
        print(
            order,
            mode,
            "replayed",
            sum(bool(v) for v in rates.values()),
            "total ms",
            round(sum(float(r["total_ms"]) for r in rows), 2),
        )
    base, project, control = results.values()
    require(base.keys() == project.keys() == control.keys(), "cohort mismatch")
    with (root / "slab-proofs.jsonl").open() as stream:
        proofs = {p["name"]: p["dx"] for p in map(json.loads, stream)}
    for arm in (base, project):
        require(
            all(not d or proofs.get(n) == d for n, d in arm.items()), "missing proof"
        )
    require(
        all(project[n] == d or control[n] == d for n, d in proofs.items()),
        "unmatched proof",
    )
    return results


if __name__ == "__main__":
    require(audit("forward") == audit("reverse"), "changed outcomes")
