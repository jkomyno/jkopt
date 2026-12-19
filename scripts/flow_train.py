"""Projected simplex updates from exact price-repair traces."""

import sys
import time

import numpy as np
from flow_curve import features, graph, inputs, load
from price_lists import at, reference, trace

SCALE = 16


def bank(b):
    # Orient the task so that net pixel mass is positive.
    s = 1 if b[-1] <= 0 else -1
    P = features(b * s)
    fields = [P[0], P[1]]
    for j in range(2, len(P), 2):
        for k in (0, 3, 6):
            fields.append(np.minimum(P[j] + k, 8))
            fields.append(np.maximum(P[j + 1] + k, -8))
    M = np.array(fields)
    M[:, -1] = 0
    return s * M


def simplex(w):
    a = np.sort(w)[::-1]
    t = (a.cumsum() - 1) / np.arange(1, len(a) + 1)
    return np.maximum(w - t[a > t][-1], 0)


def quantize(w):
    raw = SCALE * w
    k = np.floor(raw).astype(np.int64)
    k[np.argsort(k - raw)[: SCALE - k.sum()]] += 1
    if sum(k) != SCALE or np.min(k) < 0:
        raise ValueError("weights")
    return k


def fit(net, examples, loss):
    u, v, c = net
    models = np.full((2, len(examples[0][1])), 1 / len(examples[0][1]))
    for i, (b, P) in enumerate(examples):
        context = int(3 * abs(b[-1]) >= np.abs(b[:-1]).sum())
        w = models[context]
        if loss == "gap":
            g = -b
        else:
            z = trace(u, v, c * SCALE, b, quantize(w) @ P)
            g = z[3] if loss == "area" else z[7]
        direction = P @ g
        models[context] = simplex(
            w
            - 0.7
            * direction
            / (max(1, np.linalg.norm(direction)) * np.sqrt(1 + i / 16))
        )
    return np.array([quantize(w) for w in models])


def main(path):
    data = load(path)
    net = graph(8)
    u, v, c = net
    print(
        "seed\tquery\tloss\tgap\tarea2\tradius\tevents\tremain2\tremain4\tfeature_ns\tcurve_ns\tref_ns\tfit_ns"
    )
    for seed in range(3):
        examples = [(b, bank(b)) for b in inputs(data, seed, 64, 2000 * seed)]
        models = {}
        for loss in ("gap", "area", "distance"):
            t = time.perf_counter_ns()
            weights = fit(net, examples, loss)
            models[loss] = (weights, time.perf_counter_ns() - t)
        for i, b in enumerate(inputs(data, seed + 20, 64, 6000)):
            t = time.perf_counter_ns()
            opt = reference(*net, b)
            rt = time.perf_counter_ns() - t
            t = time.perf_counter_ns()
            P = bank(b)
            ft = time.perf_counter_ns() - t
            keys = list(models)
            for loss in keys[i % 3 :] + keys[: i % 3]:
                w, train = models[loss]
                t = time.perf_counter_ns()
                p = w[int(3 * abs(b[-1]) >= np.abs(b[:-1]).sum())] @ P
                z = trace(u, v, c * SCALE, b, p)
                elapsed = time.perf_counter_ns() - t
                value, T, A, g, events, _, _, _ = z
                gap = value - b @ p
                if value != opt * SCALE or np.abs(g).sum() != 2 * gap:
                    raise ArithmeticError("objective")
                print(
                    seed,
                    i,
                    loss,
                    gap / SCALE,
                    A / SCALE**2,
                    T / SCALE,
                    len(events),
                    (value - at(z, 2 * SCALE)) / SCALE,
                    (value - at(z, 4 * SCALE)) / SCALE,
                    ft,
                    elapsed,
                    rt,
                    train,
                    sep="\t",
                    flush=True,
                )


if __name__ == "__main__":
    main(sys.argv[1])
