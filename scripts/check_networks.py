# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5"]
# ///
"""Exercise peak-load design on new demand matrices, degrees and link types."""

from itertools import permutations
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from typing import NamedTuple

from compare_known_milp import panel_options, run_panel, seeded_panel
from mps_order import binary_mps


class Network(NamedTuple):
    demand: list[list[int]]
    degree: int
    whole: int


def generate(seed, suite):
    rng = Random(seed)
    if suite == "cycle":
        n = 3 + seed % 5
        degree, whole = 1, n
    else:
        n = 4 + seed % 2
        degree = 1 + seed // 2 % (n - 2)
        whole = rng.randrange(1, n)
    return Network(
        [[rng.randint(1, 15) if t != s else 0 for t in range(n)] for s in range(n)],
        degree,
        whole,
    )


def mps(model, order=None):
    demand, degree, whole = model
    vertices = range(len(demand))
    rows = {f"{side}{j}": ("E", degree) for side in "io" for j in vertices}
    cols = {"peak": {"obj": 1}}
    bounds = {}
    for u in vertices:
        for v in vertices:
            if u == v:
                continue
            edge = f"x{u}_{v}"
            load = f"l{u}_{v}"
            cap = f"c{u}_{v}"
            bounds[edge] = None if u < whole else 1
            cols[edge] = {f"o{u}": 1, f"i{v}": 1}
            rows[cap] = ("L", 0)
            rows[load] = ("E", 0)
            cols["peak"][cap] = -1
            cols[f"a{u}_{v}"] = {cap: 1, load: -1}
            for s in vertices:
                if s == v:
                    continue
                gate = f"g{s}_{u}_{v}"
                rows[gate] = ("G", 0)
                cols[edge][gate] = sum(demand[s])
                balance = f"d{s}_{v}"
                rows[balance] = ("E", -demand[s][v])
                flow = {load: 1, gate: -1, balance: -1}
                if s != u:
                    flow[f"d{s}_{u}"] = 1
                cols[f"f{s}_{u}_{v}"] = flow
    return binary_mps("network", rows, cols, bounds, order)


def optimum(model):
    n = len(model.demand)
    if model.degree == 1 and model.whole == n:
        # Positive traffic forces a single cycle. Route every commodity
        # on its unique simple path and measure the largest link load.
        best = sum(map(sum, model.demand))
        for order in permutations(range(1, n)):
            cycle = (0, *order)
            load = [0] * n
            for i, u in enumerate(cycle):
                for steps in range(1, n):
                    v = cycle[(i + steps) % n]
                    for k in range(i, i + steps):
                        load[k % n] += model.demand[u][v]
            best = min(best, max(load))
        return best

    import highspy

    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "network.mps"
        path.write_text(mps(model))
        reference = highspy.Highs()
        reference.silent()
        reference.setOptionValue("threads", 1)
        reference.setOptionValue("mip_feasibility_tolerance", 1e-10)
        reference.setOptionValue("primal_feasibility_tolerance", 1e-10)
        reference.setOptionValue("dual_feasibility_tolerance", 1e-10)
        reference.setOptionValue("mip_rel_gap", 0)
        reference.setOptionValue("mip_abs_gap", 0)
        if reference.readModel(str(path)) != highspy.HighsStatus.kOk:
            raise ValueError("invalid reference input")
        reference.run()
        if reference.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError("unclosed reference")
        return reference.getObjectiveValue()


def dimensions(case):
    return {"vertices": len(case.demand), "degree": case.degree, "whole": case.whole}


if __name__ == "__main__":
    opts = panel_options(__doc__, ("cycle", "mixed"), 94031)
    field = "exact" if opts.suite == "cycle" else "highs_objective"
    run_panel(opts, seeded_panel(generate, optimum), mps, dimensions, reference_field=field)
