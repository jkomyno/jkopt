# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Compare unit and weighted set covers with exhaustive subset selection."""

from itertools import combinations
from random import Random
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Case(NamedTuple):
    costs: tuple[int, ...]
    rows: tuple[int, ...]


def generate(seed, suite):
    rng = Random(seed)
    wide = suite.startswith("wide-")
    n = (21 if wide else 14) + seed % 3
    # Retain short rows alongside longer alternatives. A planted cover
    # keeps the exact check small, but cheaper covers are allowed.
    cover = sum(1 << j for j in rng.sample(range(n), 3 + seed // 3 % 3))
    count = 4100 + seed % 100
    if wide:
        # Draw distinct masks directly without listing millions of subsets.
        choices = {}
        while len(choices) < count:
            v = rng.getrandbits(n)
            if v & cover and 7 <= v.bit_count() <= 11:
                choices[v] = None
        rows = list(choices)
    else:
        masks = [v for v in range(1, 1 << n) if v & cover and 5 <= v.bit_count() <= 9]
        rows = rng.sample(masks, count)
    costs = (1,) * n
    if suite.endswith("weighted"):
        # Keep the largest possible cost ratio small on the wider panel
        # so the oracle can still rule out large subsets by their size.
        low, high = (4, 6) if wide else (1, 7)
        costs = tuple(rng.randint(low, high) for _ in range(n))
    return Case(costs, tuple(rows))


def optimum(case):
    """Check selected sets against the original demands, without LP bounds."""
    best = None
    costs = case.costs
    for size in range(len(costs) + 1):
        if best is not None and size * min(costs) >= best:
            break
        for selected in combinations(range(len(costs)), size):
            price = sum(costs[j] for j in selected)
            if best is not None and price >= best:
                continue
            mask = sum(1 << j for j in selected)
            if all(row & mask for row in case.rows):
                best = price
    if best is None:
        raise ValueError("uncovered demand")
    return best


def mps(case, order=None):
    rows = {f"r{i}": ("G", 1) for i in range(len(case.rows))}
    cols = {}
    for j, cost in enumerate(case.costs):
        col = {"obj": cost}
        col.update((f"r{i}", 1) for i, mask in enumerate(case.rows) if mask & (1 << j))
        cols[f"x{j}"] = col
    return binary_mps("cover", rows, cols, dict.fromkeys(cols), order)


panel = seeded_panel(generate, optimum)

if __name__ == "__main__":
    opts = panel_options(__doc__, ("unit", "weighted", "wide-unit", "wide-weighted"), 936270)
    run_panel(opts, panel, mps, lambda case: {"sets": len(case.costs), "rows": len(case.rows)})
