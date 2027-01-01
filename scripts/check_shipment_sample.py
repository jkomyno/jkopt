"""Reconstruct fixed, unplanted delivery networks from independent references."""

from csv import DictReader
from hashlib import sha256
from itertools import permutations
from math import isclose, isfinite
from pathlib import Path
from random import Random
from re import fullmatch

from check_shipments import Case, mps

DATA = Path(__file__).resolve().parents[1] / "benchmarks/shipments.tsv"
GROUPS = ("noise", "noisedev", "harder", "locks", "densewide")
FAMILIES = ("chain", "isles", "return", "excess", "renew", "canal")
SMALL = ("dense", "rivers", "ring", "spoke", "mix", "uneven")


def small(seed, suite):
    if suite not in SMALL:
        raise ValueError(f"unknown network {suite}")
    rng = Random(seed)
    if suite in ("rivers", "ring"):
        k = rng.randint(2, 3)
        n = rng.randint(4, 5)
        if suite == "rivers":
            a = rng.randint(2, n - 2)
            arcs = [(u, v) for u, v in permutations(range(n), 2) if (u < a) != (v < a)]
        else:
            arcs = [
                (u, v)
                for u, v in permutations(range(n), 2)
                if (u - v) % n in (1, n - 1)
            ]
        pairs = rng.sample(list(permutations(range(n), 2)), rng.randint(2, n + 2))
        cap = rng.randint(45, 120)
        orders = [(u, v, rng.randint(10, 55)) for u, v in pairs]
    elif suite == "dense":
        k = 2
        n = 4
        arcs = list(permutations(range(n), 2))
        pairs = list(permutations(range(3), 2))
        cap = rng.randint(50, 130)
        orders = [(u, v, rng.randint(10, 50)) for u, v in pairs]
    elif suite == "spoke":
        k = rng.randint(2, 3)
        n = 4
        arcs = list(permutations(range(n), 2))
        cap = rng.randint(35, 100)
        orders = [(0, v, rng.randint(10, 60)) for v in range(1, n)]
    else:
        k = rng.randint(2, 3)
        n = 4
        arcs = list(permutations(range(n), 2))
        if rng.randrange(2):
            arcs = rng.sample(arcs, len(arcs) - 1)
        pairs = rng.sample(list(permutations(range(n), 2)), rng.randint(3, 8))
        cap = rng.randint(40, 100)
        orders = [(u, v, rng.randint(10, 70)) for u, v in pairs]
    transfers = {u for u in range(n) if rng.randrange(2)}
    rate = rng.choice((0.125, 0.25, 1, 1.25, 3, 8))
    fees = [
        rng.randint(1, 9) if suite == "uneven" else rng.randint(8, 50) for _ in range(k)
    ]
    return Case(seed, n, fees, cap, tuple(arcs), orders, transfers, n - 1, rate, None)


def network(seed, suite, group):
    if group not in GROUPS:
        raise ValueError(f"unknown sample {group}")
    if group in ("noise", "noisedev"):
        return small(seed, suite)
    wide = group == "densewide"
    family = FAMILIES.index(suite)
    sizes = (
        [(5, 4), (6, 4), (7, 3), (5, 4), (7, 4), (8, 3)]
        if wide
        else [(4, 3), (5, 3), (6, 2), (4, 3), (5, 3), (6, 3)]
    )
    rng = Random(seed)
    n, k = sizes[family]
    pairs = list(permutations(range(n), 2))
    backbone = [(u, (u + 1) % n) for u in range(n)]
    extra = [e for e in pairs if e not in backbone]
    if family == 5 or (wide and family == 4):
        links = rng.sample(extra, rng.randint(3, 7 if wide else 6))
    elif family in (1, 2):
        links = rng.sample(extra, rng.randint(5 if wide else 6, 9))
    else:
        links = extra
    arcs = [*backbone, *links]
    cap = rng.randint(38, 89)
    stop = rng.randint(2, n - 1) if family == 4 or (wide and family == 0) else n - 1
    count = rng.randint(7, 13) if wide else rng.randint(4, 8)
    goods = rng.sample(pairs, count)
    spread = (15, 100) if family in (0, 1, 3) else (10, 80)
    if family == 3:
        # Keep the original stream of draws for oversized shipments.
        goods = rng.sample(pairs, rng.randint(4, 8) if wide else rng.randint(2, 5))
        spread = (50, 135)
    orders = [(u, v, max(1, cap * rng.randint(*spread) // 100)) for u, v in goods]
    transfers = {j for j in range(n) if rng.randrange(4)}
    rate = rng.choice((0.125, 0.25, 1, 1.25, 3, 8))
    fees = [rng.randint(1, 20 if wide else 50) for _ in range(k)]
    return Case(
        seed,
        n,
        fees,
        cap,
        tuple(arcs),
        orders,
        transfers,
        stop,
        rate,
        None,
        private=group in ("locks", "densewide"),
    )


def references(source=DATA):
    seen = set()
    with source.open() as f:
        for record in DictReader(f, delimiter="\t"):
            if record["method"] not in (
                "mps",
                "links",
                "routes",
                "ordered",
                "unpresolved",
            ):
                raise ValueError(f"unknown reference method {record['method']}")
            key = record["name"]
            group, suite, seed = key.split("-")
            if (
                group not in GROUPS
                or suite not in (SMALL if group in ("noise", "noisedev") else FAMILIES)
                or not seed.isdecimal()
                or key in seen
                or not fullmatch(r"[a-f0-9]{64}", record["sha256"])
            ):
                raise ValueError(f"invalid shipment name {key}")
            seen.add(key)
            status = record["status"]
            if status == "opt":
                value = float(record["objective"])
                bound = float(record["bound"])
                if (
                    not isfinite(value)
                    or not isfinite(bound)
                    or not isclose(value, bound, abs_tol=1e-8, rel_tol=0.0)
                ):
                    raise ValueError(f"open shipment reference {key}")
            elif status != "inf" or record["objective"] or record["bound"]:
                raise ValueError(f"invalid shipment reference {key}")
            record["manifest"] = "shipments"
            yield record


def instance(record):
    group, suite, seed = record["name"].split("-")
    case = network(int(seed), suite, group)
    text = mps(case)
    if sha256(text.encode()).hexdigest() != record["sha256"]:
        raise ValueError(f"changed shipment input {record['name']}")
    return case, text
