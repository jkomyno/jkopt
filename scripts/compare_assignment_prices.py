"""One-thread cold solves on the dual-repair assignment distribution."""

import argparse
import subprocess
from time import perf_counter_ns

import gurobipy as gp
import highspy as hs
import numpy as np


def costs(kind, n, seed, i):
    rng = np.random.default_rng([seed, i, 77])
    if kind == "random":
        return rng.integers(0, 100, (n, n))
    coords = rng.integers(0, 20, size=(2 * n, 2))
    offsets = rng.integers(-20, 21, size=2 * n)
    return (
        np.abs(coords[:n, None] - coords[n:]).sum(axis=2)
        + offsets[:n, None]
        - offsets[n:]
    )


def validate(c, x, obj):
    x = np.asarray(x).reshape(c.shape)
    assert np.all((x == 0) | (x == 1))
    assert np.all(x.sum(axis=0) == 1) and np.all(x.sum(axis=1) == 1)
    assert (c * x).sum() == obj


def highs(c):
    n = len(c)
    h = hs.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.addVars(c.size, np.zeros(c.size), np.ones(c.size))
    ids = np.arange(c.size, dtype=np.int32)
    h.changeColsCost(c.size, ids, c.ravel())
    ones = np.ones(2 * n)
    h.addRows(
        2 * n,
        ones,
        ones,
        2 * c.size,
        np.arange(2 * n) * n,
        np.r_[ids, ids.reshape(c.shape).T.ravel()],
        np.ones(2 * c.size),
    )
    start = perf_counter_ns()
    h.run()
    ns = perf_counter_ns() - start
    assert h.getModelStatus() == hs.HighsModelStatus.kOptimal
    obj = h.getObjectiveValue()
    validate(c, h.getSolution().col_value, obj)
    return ns, obj


def gurobi(c, env):
    n = len(c)
    with gp.Model(env=env) as model:
        x = model.addVars(n, n, ub=1)
        for i in range(n):
            model.addConstr(x.sum(i, "*") == 1)
            model.addConstr(x.sum("*", i) == 1)
        model.setObjective(gp.LinExpr(c.ravel().tolist(), list(x.values())))
        model.update()
        start = perf_counter_ns()
        model.optimize()
        ns = perf_counter_ns() - start
        assert model.Status == gp.GRB.OPTIMAL
        validate(c, model.getAttr("X"), model.ObjVal)
        return ns, model.ObjVal


def cases(holdout=False, large=False):
    if large:
        for seed in range(60, 120) if holdout else range(60):
            if holdout:
                yield "fresh", 128, seed, 0
            yield "random", 128, seed, 0
        return
    if not holdout:
        for seed in range(10):
            for i in range(32):
                yield "paper", 12, seed, i
    for n in (12, 24, 40):
        for seed in range(20, 30) if holdout else range(10, 20):
            for i in range(8):
                yield "fresh", n, seed, i
                yield "random", n, seed, i


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline")
    parser.add_argument("shortcut", nargs="?")
    parser.add_argument("rounded", nargs="?")
    parser.add_argument(
        "--gurobi-pair",
        action="store_true",
        help="time one jkopt binary and Gurobi on both sample sets in both orders",
    )
    parser.add_argument(
        "--holdout",
        action="store_true",
        help="use independent seeds and omit paper cases",
    )
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument(
        "--large", action="store_true", help="128x128 controls, jkopt only"
    )
    args = parser.parse_args()
    if args.gurobi_pair:
        if args.shortcut or args.rounded or args.large or args.reverse or args.holdout:
            parser.error("--gurobi-pair takes only the baseline binary")
        data = [*cases(), *cases(holdout=True)]
        print("round", "solver", "name", "seconds", "objective", "verified", sep="\t")
        for trial in (1, 2):
            args.reverse = trial == 2
            for key, times, value in measure(args, data.copy(), ["baseline", "gurobi"]):
                for solver, ns in zip(("jkopt", "gurobi"), times, strict=True):
                    print(
                        trial,
                        solver,
                        "-".join(map(str, key)),
                        ns / 1e9,
                        value,
                        True,
                        sep="\t",
                    )
        return
    if not args.shortcut or not args.rounded:
        parser.error("provide all three binaries or select --gurobi-pair")
    data = list(cases(args.holdout, args.large))
    labels = ["baseline", "shortcut", "rounded"]
    if not args.large:
        labels.extend(["highs", "gurobi"])
    print("family", "n", "seed", "query", "objective", *labels, sep="\t")
    for key, times, value in measure(args, data, labels):
        print(*key, value, *times, sep="\t")


def measure(args, data, labels):
    if args.reverse:
        data.reverse()
    matrices = [costs(*key) for key in [("warmup", 12, 100, 0), *data]]
    wire = "".join(" ".join(map(str, c.ravel())) + "\n" for c in matrices)
    runs = {}
    for label in reversed(labels) if args.reverse else labels:
        if label == "highs":
            runs[label] = [highs(c) for c in matrices]
        elif label == "gurobi":
            with gp.Env(empty=True) as env:
                env.setParam("OutputFlag", 0)
                env.setParam("Threads", 1)
                env.start()
                runs[label] = [gurobi(c, env) for c in matrices]
        else:
            lines = subprocess.check_output(
                [getattr(args, label)], input=wire, text=True
            ).splitlines()
            runs[label] = [tuple(map(int, line.split())) for line in lines]
    ordered = [runs[label] for label in labels]
    for key, results in zip([None, *data], zip(*ordered, strict=True), strict=True):
        times, values = zip(*results, strict=True)
        assert len(set(values)) == 1, (key, values)
        if key:
            yield key, times, values[0]


if __name__ == "__main__":
    main()
