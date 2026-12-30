# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Check coverage by indivisible and divisible resources against enumeration or HiGHS."""

from itertools import product
from random import Random
from typing import NamedTuple

from compare_known_milp import highs_objective, panel_options, run_panel, seeded_panel
from mps_order import binary_mps

NUMERICAL = ("clusters", "linked", "scattered", "wide")


class Cover(NamedTuple):
    binary: int
    divisible: int
    # Each row has two membership masks and a demand in half units.
    rows: list[tuple[int, int, int]]


def generate(seed, suite):
    rng = Random(seed)
    divisible = rng.randint(1, 3)
    binary = rng.randint(9, 14)
    if suite in NUMERICAL:
        binary = rng.randint(16, 26)
        divisible = rng.randint(4, 10)
    if suite == "clusters":
        divisible = 3 * rng.randint(2, 4)
    if suite == "wide":
        binary = rng.randint(33, 40)
    rows = []

    def add(items, resources):
        width = items.bit_count() + resources.bit_count()
        if width:
            need = 2 * rng.randint(1, max(1, width * 2 // 3))
            if resources and suite in ("halves", "clusters") and rng.randrange(2):
                need -= 1
            rows.append((items, resources, need))

    if suite == "clusters":
        for _ in range(rng.randint(2, 5)):
            add(rng.randrange(1, 1 << binary), 0)
        # Shared switches couple disjoint sets of continuous variables.
        for start in range(0, divisible, 3):
            for _ in range(rng.randint(6, 12)):
                add(rng.randrange(1, 1 << binary), rng.randint(1, 7) << start)
    elif suite in ("irregular", "scattered"):
        for _ in range(rng.randint(2, 5)):
            add(rng.randrange(1, 1 << binary), 0)
        for _ in range(rng.randint(10, 26)):
            add(rng.randrange(1, 1 << binary), rng.randrange(1, 1 << divisible))
    else:
        # Distinct tools in a group can cover different tasks. They
        # share a quota and appear equally often in each batch of tasks.
        count = rng.randint(2, 4)
        groups = [list(range(g, binary, count)) for g in range(count)]
        for g in groups:
            add(sum(1 << j for j in g), 0)
        for _ in range(rng.randint(4, 8)):
            resources = rng.randrange(1, 1 << divisible)
            cells = [0] * rng.randint(2, 5)
            for g in groups:
                uses = rng.randint(1, len(cells) - 1)
                for j in g:
                    for k in rng.sample(range(len(cells)), uses):
                        cells[k] |= 1 << j
            for mask in cells:
                add(mask, resources)
    return Cover(binary, divisible, rows)


def optimum(case):
    # At most three divisible variables. After the binary choices are
    # fixed, a vertex solves a 0/1 system with half-integer sides. Every
    # nonzero determinant has magnitude one or two, so quarters suffice.
    if not 1 <= case.divisible <= 3:
        raise ValueError("enumeration requires one to three divisible tools")
    offers = sorted(
        (
            sum(q),
            tuple(
                sum(v for i, v in enumerate(q) if s >> i & 1)
                for s in range(1 << case.divisible)
            ),
        )
        for q in product(range(5), repeat=case.divisible)
    )
    best = None
    for chosen in range(1 << case.binary):
        cost = 4 * chosen.bit_count()
        if best is not None and cost >= best:
            continue
        required = [0] * (1 << case.divisible)
        for items, resources, need in case.rows:
            left = 2 * need - 4 * (items & chosen).bit_count()
            if left > 4 * resources.bit_count():
                break
            required[resources] = max(required[resources], left)
        else:
            for price, supply in offers:
                if best is not None and price + cost >= best:
                    break
                if all(v >= w for v, w in zip(supply, required)):
                    best = cost + price
                    break
    if best is None:
        raise ValueError("infeasible cover")
    return best / 4


def mps(case, order=None):
    rows = {}
    bounds = {f"x{j}": None for j in range(case.binary)}
    bounds.update({f"y{j}": 1 for j in range(case.divisible)})
    columns = {name: {"obj": 1} for name in bounds}
    for i, (items, resources, need) in enumerate(case.rows):
        name = f"cover{i}"
        rows[name] = ("G", need / 2)
        for j in range(case.binary):
            if items >> j & 1:
                columns[f"x{j}"][name] = 1
        for j in range(case.divisible):
            if resources >> j & 1:
                columns[f"y{j}"][name] = 1
    return binary_mps("cover", rows, columns, bounds, order)


if __name__ == "__main__":
    opts = panel_options(__doc__, ["blocks", "irregular", "halves", *NUMERICAL], 713811)
    numerical = opts.suite in NUMERICAL
    run_panel(
        opts,
        seeded_panel(
            generate,
            (lambda case: highs_objective(mps(case))) if numerical else optimum,
        ),
        mps,
        lambda case: {
            "binary": case.binary,
            "divisible": case.divisible,
            "rows": len(case.rows),
        },
        reference_field="highs" if numerical else "exact",
    )
