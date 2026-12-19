"""Rounding and cold-start controls for the same held-out pairs."""

import sys
import time

import numpy as np
from flow_curve import graph, inputs, load
from flow_train import SCALE, bank, fit
from price_lists import at, reference, trace


def main(path):
    data = load(path)
    u, v, c = net = graph(8)
    print("seed\tquery\tarm\tgap\tarea2\tradius\tevents\tremain2\tcurve_ns")
    pairs = (
        np.random.default_rng(405).permutation(np.arange(8000, 10000)).reshape(-1, 2)
    )
    for seed in range(3):
        w = fit(
            net, [(b, bank(b)) for b in inputs(data, seed, 64, 2000 * seed)], "area"
        )
        rng = np.random.default_rng(907 + seed)
        for i, (l, r) in enumerate(pairs[seed * 128 : (seed + 1) * 128]):
            b = data[l] - data[r]
            b = np.r_[b, -b.sum()]
            P = bank(b)
            p = w[int(3 * abs(b[-1]) >= np.abs(b[:-1]).sum())] @ P
            phases = np.random.default_rng(5000 + seed * 128 + i).integers(
                SCALE, size=len(p)
            )
            options = {
                "floor": p // SCALE,
                "nearest": (p + SCALE // 2) // SCALE,
                "shared": (p + rng.integers(SCALE)) // SCALE,
                "independent": (p + phases) // SCALE,
                "cold": 0 * p,
            }
            rng.permutation(3)
            opt = reference(*net, b)
            for name, q in options.items():
                if np.any(q[u] - q[v] > c):
                    print(seed, i, name, -1, -1, -1, -1, -1, 0, sep="\t")
                    continue
                start = time.perf_counter_ns()
                z = trace(*net, b, q)
                elapsed = time.perf_counter_ns() - start
                if z[0] != opt:
                    raise ArithmeticError("optimum")
                print(
                    seed,
                    i,
                    name,
                    opt - b @ q,
                    z[2],
                    z[1],
                    len(z[4]),
                    opt - at(z, 2),
                    elapsed,
                    sep="\t",
                )


if __name__ == "__main__":
    main(sys.argv[1])
