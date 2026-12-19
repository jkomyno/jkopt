"""Paired, checked online measurements for MNIST price predictors."""

import ctypes
import sys
from time import perf_counter_ns as now

import numpy as np
from flow_curve import graph, inputs, load
from flow_train import SCALE, bank, fit
from price_lists import reference, repair, trace


def dense(b, w):
    return w[int(3 * abs(b[-1]) >= np.abs(b[:-1]).sum())] @ bank(b)


def main(path, library, count=128):
    predict = ctypes.CDLL(library).predict
    predict.restype = None
    predict.argtypes = [
        np.ctypeslib.ndpointer(np.int64, shape=shape, flags="C_CONTIGUOUS")
        for shape in [(785,), (2, 32), (785,)]
    ]
    data = load(path)
    net = graph(8)
    pairs = (
        np.random.default_rng(405).permutation(np.arange(8000, 10000)).reshape(-1, 2)
    )
    order = np.random.default_rng(151)
    for i in range(32):
        w = np.zeros((2, 32), dtype=np.int64)
        w[:, i] = SCALE
        b = order.integers(-255, 256, 785, dtype=np.int64)
        b[-1] = [0, -120000, 120000][i % 3]
        p = np.empty_like(b)
        predict(b, w, p)
        np.testing.assert_array_equal(p, dense(b, w))
    print("seed query repeat arm feature_ns online_ns value steps".replace(" ", "\t"))
    for seed in range(3):
        w = fit(
            net, [(b, bank(b)) for b in inputs(data, seed, 64, 2000 * seed)], "area"
        )
        rng = np.random.default_rng(1907 + seed)
        start = 384 + 128 * seed
        for i, (l, r) in enumerate(pairs[start : start + count]):
            b = data[l] - data[r]
            b = np.r_[b, -b.sum()]
            p = np.empty_like(b)
            predict(b, w, p)
            np.testing.assert_array_equal(p, dense(b, w))
            optimum = reference(*net, b)
            phase = int(rng.integers(SCALE))
            for rep in range(3):
                for arm in order.permutation(
                    [
                        "cold",
                        "shared",
                        "floor",
                        "direct",
                        "cold_end",
                        "shared_end",
                        "dense",
                    ]
                ):
                    t = now()
                    ft = steps = 0
                    if arm == "direct":
                        value = reference(*net, b)
                    else:
                        if arm.startswith("cold"):
                            q = np.zeros_like(b)
                        else:
                            if arm == "dense":
                                raw = dense(b, w)
                            else:
                                raw = np.empty_like(b)
                                predict(b, w, raw)
                            q = (raw + (0 if arm == "floor" else phase)) // SCALE
                            ft = now() - t
                        if arm.endswith("_end"):
                            y, _, history = repair(*net, b, q)
                            value = int(y @ b)
                            steps = len(history)
                        else:
                            z = trace(*net, b, q)
                            value, steps = z[0], len(z[4])
                    elapsed = now() - t
                    if value != optimum:
                        raise ArithmeticError("wrong endpoint")
                    print(seed, i, rep, arm, ft, elapsed, value, steps, sep="\t")


def summarize(path):
    data = np.genfromtxt(path, names=True, dtype=None, encoding="utf-8")
    rng = np.random.default_rng(815)
    samples = rng.integers(128, size=(2000, 3, 128))
    means = {}
    for arm in np.unique(data["arm"]):
        rows = data[data["arm"] == arm]
        ids = rows["seed"] * 384 + rows["query"] * 3 + rows["repeat"]
        np.testing.assert_array_equal(ids, np.arange(1152))
        times = np.median(rows["online_ns"].reshape(3, 128, 3), axis=2) / 1e6
        means[arm] = times
        features = np.median(rows["feature_ns"].reshape(-1, 3), axis=1)
        print(
            arm,
            times.mean(),
            times.mean(axis=1),
            features.mean() / 1e6,
            rows["steps"].mean(),
        )
    for baseline, method in [
        ("cold", "shared"),
        ("cold_end", "shared_end"),
        ("direct", "shared"),
        ("dense", "shared"),
        ("floor", "shared"),
    ]:

        def resample(x):
            return x[np.arange(3)[None, :, None], samples].mean(axis=(1, 2))

        a, b = means[baseline], means[method]
        print(
            baseline,
            method,
            a.mean() / b.mean(),
            np.quantile(resample(a) / resample(b), [0.025, 0.975]),
            (a > b).sum(),
        )


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summarize(sys.argv[2])
    else:
        main(*sys.argv[1:3], int(sys.argv[3]) if len(sys.argv) > 3 else 128)
