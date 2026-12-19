"""Image transshipment study. Use pinned MNIST test images with integer pixel masses."""

import gzip
import hashlib
import sys
import time
from pathlib import Path

import numpy as np
from price_lists import at, radius_ref, reference, trace


def load(path):
    raw = Path(path).read_bytes()
    if (
        hashlib.sha256(raw).hexdigest()
        != "8d422c7b0a1c1c79245a5bcf07fe86e33eeafee792b84584aec276f5a2dbc4e6"
    ):
        raise ValueError("unexpected MNIST data")
    return (
        np.frombuffer(gzip.decompress(raw), dtype=np.uint8, offset=16)
        .reshape(10000, 784)
        .astype(np.int64)
    )


def graph(r):
    x = np.arange(784).reshape(28, 28)
    i = x.ravel()
    s = np.r_[x[:, :-1].ravel(), x[:-1, :].ravel()]
    t = np.r_[x[:, 1:].ravel(), x[1:, :].ravel()]
    u = np.r_[s, t, i, i * 0 + 784]
    v = np.r_[t, s, i * 0 + 784, i]
    c = np.where((u == 784) | (v == 784), r, 1)
    return u, v, c


def inputs(a, seed, count, offset):
    rng = np.random.default_rng(seed)
    ids = rng.permutation(np.arange(offset, offset + 2000))[: 2 * count]
    for i, j in ids.reshape(-1, 2):
        b = a[i] - a[j]
        yield np.r_[b, -b.sum()]


def features(b):
    # All fields are 1-Lipschitz. The constant sign feature learns the reservoir bias.
    x = b[:-1].reshape(28, 28)
    fields = [np.zeros_like(x), np.full_like(x, 8 * np.sign(x.sum()))]
    for scale in [1, 3, 7, 13, 21]:
        a = np.pad(x, scale // 2)
        a = np.pad(a, ((1, 0), (1, 0))).cumsum(0).cumsum(1)
        w = (
            a[scale:, scale:]
            - a[:-scale, scale:]
            - a[scale:, :-scale]
            + a[:-scale, :-scale]
        )
        for sign in (1, -1):
            # Lower envelope of cones over the opposite mass.
            d = np.where(sign * w < 0, 0, 16)
            for axis in (0, 1):
                q = np.arange(28).reshape((28, 1) if axis == 0 else (1, 28))
                d = np.minimum.accumulate(d - q, axis=axis) + q
                d = (
                    np.flip(
                        np.minimum.accumulate(np.flip(d + q, axis), axis=axis), axis
                    )
                    - q
                )
            fields.append(sign * np.minimum(d, 8))
    return np.vstack([np.r_[f.ravel(), 0] for f in fields])


def metrics(net, b, p):
    z = trace(*net, b, p)
    value, T, A, g, path, _, _, _ = z
    gap = value - int(b @ p)
    if np.abs(g).sum() != 2 * gap:
        raise ArithmeticError("gradient norm")
    return np.array([gap, T, A, len(path)], dtype=np.int64), z


def train(net, data):
    # Empirical minimization over a fixed finite hypothesis class.
    losses = []
    for b in data:
        losses.append([metrics(net, b, p)[0] for p in features(b)])
    return np.sum(losses, axis=0)


def study(path):
    a = load(path)
    net = graph(8)
    print(
        "seed\tquery\tarm\tfield\tgap\tradius\tarea2\tcuts\tcurve_ns\toptimum\tbaseline_ns\trepeated_ns\tfeature_ns"
    )
    for seed in range(3):
        losses = train(net, inputs(a, seed, 24, 2000 * seed))
        fields = {
            "zero": 0,
            "gap": losses[:, 0].argmin(),
            "distance": losses[:, 1].argmin(),
            "area": losses[:, 2].argmin(),
        }
        for i, b in enumerate(inputs(a, seed + 20, 48, 6000)):
            start = time.perf_counter_ns()
            P = features(b)
            ft = time.perf_counter_ns() - start
            start = time.perf_counter_ns()
            value = reference(*net, b)
            baseline = time.perf_counter_ns() - start
            for arm, j in fields.items():
                p = P[j]
                start = time.perf_counter_ns()
                m, z = metrics(net, b, p)
                elapsed = time.perf_counter_ns() - start
                if z[0] != value:
                    raise ArithmeticError("endpoint")
                repeated = 0
                if i < 4 and arm in ("zero", "area"):
                    start = time.perf_counter_ns()
                    for t in range(33):
                        if at(z, t) != radius_ref(*net, b, p, t):
                            raise ArithmeticError("curve")
                    repeated = time.perf_counter_ns() - start
                print(
                    seed,
                    i,
                    arm,
                    j,
                    *m,
                    elapsed,
                    value,
                    baseline,
                    repeated,
                    ft,
                    sep="\t",
                    flush=True,
                )


if __name__ == "__main__":
    study(sys.argv[1])
