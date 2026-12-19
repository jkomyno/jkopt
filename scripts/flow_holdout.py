"""Fresh disjoint pairs, frozen predictor and shared-shift rounding."""

import sys
import time

import numpy as np
from flow_curve import graph, inputs, load
from flow_train import SCALE, bank, fit
from price_lists import at, reference, trace


def evaluate(path):
    data = load(path)
    net = graph(8)
    u, v, c = net
    print(
        "seed\tquery\tloss\tphase\tgap16\tarea2_256\tradius16\tevents\tremain2_16\tremain4_16\tcurve_ns\tref_ns\tbank_ns"
    )
    for seed in range(3):
        examples = [(b, bank(b)) for b in inputs(data, seed, 64, 2000 * seed)]
        models = {
            loss: fit(net, examples, loss) for loss in ("gap", "area", "distance")
        }
        rng = np.random.default_rng(907 + seed)
        pairs = (
            np.random.default_rng(405)
            .permutation(np.arange(8000, 10000))
            .reshape(-1, 2)
        )
        for i, (l, r) in enumerate(pairs[seed * 128 : (seed + 1) * 128]):
            b = data[l] - data[r]
            b = np.r_[b, -b.sum()]
            t = time.perf_counter_ns()
            opt = reference(*net, b)
            ref = time.perf_counter_ns() - t
            t = time.perf_counter_ns()
            P = bank(b)
            ft = time.perf_counter_ns() - t
            phase = int(rng.integers(SCALE))
            for loss in rng.permutation(list(models)):
                p = models[loss][int(3 * abs(b[-1]) >= np.abs(b[:-1]).sum())] @ P
                raw = None
                for shift in [-1, phase]:
                    t = time.perf_counter_ns()
                    q = p if shift < 0 else ((p + shift) // SCALE) * SCALE
                    z = trace(u, v, c * SCALE, b, q)
                    elapsed = time.perf_counter_ns() - t
                    val, T, A, g, path, _, _, _ = z
                    if val != opt * SCALE or np.abs(g).sum() != 2 * (val - b @ q):
                        raise ArithmeticError("objective")
                    if shift < 0:
                        raw = z
                    else:
                        if T > raw[1] + SCALE or len(path) > T // SCALE:
                            raise ArithmeticError("radius")
                    print(
                        seed,
                        i,
                        loss,
                        shift,
                        val - b @ q,
                        A,
                        T,
                        len(path),
                        val - at(z, 32),
                        val - at(z, 64),
                        elapsed,
                        ref,
                        ft,
                        sep="\t",
                        flush=True,
                    )
                if i < 2 and loss == "area":
                    zs = [trace(u, v, c, b, (p + k) // SCALE) for k in range(SCALE)]
                    for j in range(33):
                        if sum(at(s, j) for s in zs) != at(raw, j * SCALE):
                            raise ArithmeticError("rounding")
                    extra = SCALE * sum(s[2] for s in zs) - raw[2]
                    bound = int(b[b > 0].sum()) * SCALE**2 // 4
                    if not 0 <= extra <= bound:
                        raise ArithmeticError("area")


if __name__ == "__main__":
    evaluate(sys.argv[1])
