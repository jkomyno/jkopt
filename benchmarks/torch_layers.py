"""Time complete differentiable equality projections, with an independent KKT oracle."""

import argparse
import importlib.metadata
import json
import statistics
import time
from functools import partial

import torch
from jkopt import QuadraticLayer
from jkopt._device import DeviceSolve
from qpth.qp import QPFunction

# Geometry, constraint count, variable count, batch size.
CASES = (
    ("groups", 16, 96, 64),
    ("coupled", 32, 96, 64),
    ("coupled", 64, 192, 256),
)


def operators(a, d, previous, emulate):
    m, n = a.shape
    rows, cols = a.nonzero(as_tuple=True)
    ptr = torch.cat((rows.new_zeros(1), (a != 0).sum(1).cumsum(0)))
    args = (ptr, cols, a[rows, cols], d, d.new_zeros(m))
    methods = {"jkopt": QuadraticLayer(*args)}
    methods["jkopt_fixed"] = methods["jkopt"].fixed()
    if not a.is_cuda:
        methods["jkopt_cholesky"] = QuadraticLayer(*args, method="cholesky")
    if emulate:
        methods["device_on_cpu"] = partial(DeviceSolve.apply, None, *args)
    if previous:
        from jkopt_previous import QuadraticLayer as Previous

        methods["previous"] = Previous(*args)

    # qpth's batched interior-point path needs a nonempty inequality block.
    # 0*x <= 1 leaves the feasible set and derivatives unchanged.
    qp = QPFunction(eps=1e-10, verbose=-1, check_Q_spd=False)
    q, g, h = d.diag(), a.new_zeros(1, n), a.new_ones(1)
    methods["qpth"] = lambda c, b: qp(q, c, g, h, a, b)

    # Strong baseline for fixed A and D. Factorization is outside the timer.
    weighted = a / d
    factor = torch.linalg.cholesky(weighted @ a.T)

    def cholesky(c, b):
        y = torch.cholesky_solve(b.T + weighted @ c.T, factor)
        return (y.T @ a - c) / d

    methods["torch_cached"] = cholesky
    return methods


def run_case(kind, m, n, batch, device, repeats, previous, emulate):
    gen = torch.Generator().manual_seed(123)
    a = torch.zeros(m, n, dtype=torch.float64)
    j = torch.arange(n)
    a[j % m, j] = 1
    if kind == "coupled":
        a[(j + 1) % m, j] = -0.25
        a[(j + 5) % m, j] = 0.125
    d = torch.linspace(0.75, 1.25, n, dtype=a.dtype)
    methods = operators(a.to(device), d.to(device), previous, emulate)
    # Solve the full saddle system on CPU independently of all timed methods.
    kkt = torch.cat(
        (torch.cat((d.diag(), -a.T), 1), torch.cat((a, a.new_zeros(m, m)), 1))
    )
    lu = torch.linalg.lu_factor(kkt)
    samples = {name: [] for name in methods}
    errors = dict.fromkeys(methods, 0.0)
    failures = {}
    for step in range(repeats + 3):
        c, b, upstream = (
            torch.randn(batch, k, generator=gen, dtype=a.dtype) for k in (n, m, n)
        )
        x = torch.linalg.lu_solve(*lu, torch.cat((-c, b), 1).T).T[:, :n]
        adj = torch.linalg.lu_solve(
            *lu, torch.cat((-upstream, torch.zeros_like(b)), 1).T
        ).T
        expected = torch.cat((x, adj), 1).to(device)
        c, b = c.to(device).requires_grad_(), b.to(device).requires_grad_()
        upstream = upstream.to(device)
        # Rotate order, using exactly the same changing inputs for each method.
        names = list(methods)
        offset = step % len(names)
        for name in names[offset:] + names[:offset]:
            if name in failures:
                continue
            try:
                if device == "cuda":
                    torch.cuda.synchronize()
                start = time.perf_counter_ns()
                if name == "device_on_cpu":
                    result = methods[name](c, b, 1e-10)
                else:
                    result = methods[name](c, b)
                dc, db = torch.autograd.grad(result, (c, b), upstream)
                if device == "cuda":
                    torch.cuda.synchronize()
                ms = (time.perf_counter_ns() - start) / 1e6
                error = (torch.cat((result, dc, db), 1) - expected).abs().max().item()
                if not error <= 1e-7:
                    raise ArithmeticError(f"max absolute error {error}")
                errors[name] = max(errors[name], error)
                if step >= 3:
                    samples[name].append(ms)
            except (ArithmeticError, RuntimeError, ValueError) as exc:
                failures[name] = str(exc)[:240]
    records = {}
    for name, times in samples.items():
        if name in failures:
            records[name] = {"failure": failures[name]}
        else:
            median = statistics.median(times)
            records[name] = {
                "median_ms": median,
                "samples_s": batch * 1000 / median,
                "max_error": errors[name],
                "times_ms": times,
            }
    return {"case": kind, "rows": m, "columns": n, "batch": batch, "results": records}


def benchmark(device, repeats=11, previous=False, emulate=False):
    torch.set_num_threads(1)
    return {
        "torch": str(torch.__version__),
        "qpth": importlib.metadata.version("qpth"),
        "device": torch.cuda.get_device_name() if device == "cuda" else "cpu",
        "cases": [
            run_case(*case, device, repeats, previous, emulate) for case in CASES
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--repeats", type=int, default=11)
    parser.add_argument(
        "--previous",
        action="store_true",
        help="Compare a jkopt_previous package on PYTHONPATH",
    )
    parser.add_argument(
        "--emulate", action="store_true", help="Also run CUDA algorithm on CPU tensors"
    )
    args = parser.parse_args()
    if (
        args.repeats < 1
        or (args.device == "cpu" and args.previous)
        or (args.device == "cuda" and args.emulate)
    ):
        parser.error(
            "positive repeats required, --previous requires CUDA, --emulate requires CPU"
        )
    report = benchmark(args.device, args.repeats, args.previous, args.emulate)
    print(json.dumps(report, indent=2))
    if any(
        "failure" in row for case in report["cases"] for row in case["results"].values()
    ):
        raise SystemExit(1)
