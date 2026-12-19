"""Capacitated bipartite flow stress test with arbitrary predicted prices."""

import numpy as np
from ortools.graph.python import min_cost_flow
from price_lists import at, capacitated


def trial(seed, i):
    rng = np.random.default_rng([seed, i, 77])
    n = 12
    u = np.repeat(np.arange(n), n)
    v = np.tile(np.arange(n), n) + n
    coords = rng.integers(0, 20, size=(2 * n, 2))
    offsets = rng.integers(-20, 21, size=2 * n)
    c = np.abs(coords[u] - coords[v]).sum(axis=1) + offsets[u] - offsets[v]
    b = np.r_[np.ones(n, dtype=np.int64), -np.ones(n, dtype=np.int64)]
    capacity = np.ones(len(u), dtype=np.int64)
    D = 8
    # Row minima give a cheap proxy. Add fractional forecast noise.
    p = np.r_[
        (c.reshape(n, n) + offsets[n:]).min(axis=1), offsets[n:]
    ] * D + rng.integers(-D, D + 1, size=2 * n)
    solver = min_cost_flow.SimpleMinCostFlow()
    solver.add_arcs_with_capacity_and_unit_cost(u, v, capacity, c)
    solver.set_nodes_supplies(np.arange(len(b)), b)
    if solver.solve() != solver.OPTIMAL:
        raise ArithmeticError("reference")
    opt = solver.optimal_cost()

    def run(q, d):
        z = capacitated(u, v, c * d, b, q, capacity)
        if z[0] != opt * d:
            raise ArithmeticError("endpoint")
        if np.abs(z[3]).sum() != 2 * (z[0] - at(z, 0)):
            raise ArithmeticError("gradient")
        return z

    fine = run(p, D)
    shared = [run((p + h) // D, 1) for h in range(D)]
    # Latin hypercube marginals. Every coordinate has the same exact mean.
    phases = np.column_stack([rng.permutation(D) for _ in p])
    separate = [run((p + h) // D, 1) for h in phases]
    for k in range(1 + max(z[1] for z in shared + separate)):
        exact = at(fine, k * D)
        if (
            sum(at(z, k) for z in shared) != exact
            or sum(at(z, k) for z in separate) > exact
        ):
            raise ArithmeticError("dominance")
    area = D * sum(z[2] for z in shared)
    baseline = D * sum(z[2] for z in separate)
    if not fine[2] <= area <= baseline:
        raise ArithmeticError("area")
    print(
        seed,
        i,
        fine[2],
        area,
        baseline,
        len(fine[4]),
        sum(len(z[4]) for z in shared),
        sep="\t",
        flush=True,
    )


if __name__ == "__main__":
    print(
        "seed\tquery\tfine_area128\tshared_area128\tseparate_area128\tfine_events\tshared_events8"
    )
    for seed in range(3):
        for i in range(32):
            trial(seed, i)
