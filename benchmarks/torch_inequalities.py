"""Compare differentiable mixed QPs with known solutions and independent adjoints."""

import argparse
import importlib.metadata
import json
import statistics
import time

import torch
from jkopt import QuadraticLayer
from qpth.qp import QPFunction

CASES = (("allocation", 32), ("allocation", 1024), ("coupled", 1024), ("interior", 256))
TOLERANCE = 1e-5


def geometry(kind, n=16):
    basis = torch.eye(n, dtype=torch.double)
    if kind == "coupled":
        basis += 0.25 * basis.roll(1, 1) - 0.125 * basis.roll(3, 1)
    a = torch.cat((basis.new_ones(1, n), basis, -basis))
    return a, torch.linspace(0.75, 1.25, n, dtype=a.dtype)


def sample(kind, a, d, batch, gen):
    m, n = a.shape

    def rand(width):
        return torch.rand(batch, width, generator=gen, dtype=d.dtype)

    # Keep at least two coordinates free and separate every switching boundary.
    order = rand(n).argsort(1)
    count = (rand(1) * (n - 1)).long()
    if kind == "interior":
        count.zero_()
    bind = order < count
    lower = bind & (rand(n) < 0.5)
    active = torch.cat((torch.ones_like(bind[:, :1]), bind & ~lower, lower), 1)
    x = (0.2 + rand(n)).masked_fill(lower, 0)
    b = x @ a.T + (~active) * (0.25 + rand(m))
    if kind != "coupled":
        b[:, 1 + n :] = 0
    y = -(0.25 + rand(m)) * active
    c = y @ a - x * d
    upstream = rand(n) - 0.5

    # Full saddle system on the planted rows, with identities for unused duals.
    kkt = a.new_zeros(batch, n + m, n + m)
    kkt[:, :n, :n] = d.diag()
    kkt[:, n:, :n] = a * active.unsqueeze(2)
    kkt[:, :n, n:] = -kkt[:, n:, :n].mT
    kkt[:, n:, n:].diagonal(dim1=1, dim2=2).copy_(~active)
    rhs = torch.cat((-upstream, torch.zeros_like(b)), 1)
    adj = torch.linalg.solve(kkt, rhs.unsqueeze(2)).squeeze(2)
    return c, b, upstream, (x, adj[:, :n], adj[:, n:])


def cvx_layer(a, d):
    import cvxpy as cp
    from cvxpylayers.torch import CvxpyLayer

    m, n = a.shape
    x, c, b = cp.Variable(n), cp.Parameter(n), cp.Parameter(m)
    objective = 0.5 * cp.sum_squares(cp.multiply(d.sqrt().numpy(), x)) + c @ x
    constraints = [a[:1].numpy() @ x == b[:1], a[1:].numpy() @ x <= b[1:]]
    problem = cp.Problem(cp.Minimize(objective), constraints)
    solve = CvxpyLayer(problem, parameters=[c, b], variables=[x])
    options = {"eps": 1e-9, "n_jobs_forward": 1, "n_jobs_backward": 1, "mode": "dense"}
    return lambda c, b: solve(c, b, solver_args=options)[0]


def operators(a, d, previous):
    rows, cols = a.nonzero(as_tuple=True)
    ptr = torch.cat((rows.new_zeros(1), (a != 0).sum(1).cumsum(0)))
    args = (ptr, cols, a[rows, cols], d, d.new_zeros(len(a)))
    upper = torch.arange(len(a), device=a.device) != 0
    methods = {"jkopt": QuadraticLayer(*args, inequalities=upper)}
    if previous:
        from jkopt_previous import QuadraticLayer as Previous

        methods["previous"] = Previous(*args, inequalities=upper)
    qp = QPFunction(eps=1e-10, verbose=-1, check_Q_spd=False)
    q, g, eq = d.diag(), a[1:], a[:1]
    methods["qpth"] = lambda c, b: qp(q, c, g, b[:, 1:], eq, b[:, :1])
    if not a.is_cuda:
        methods["cvxpylayers"] = cvx_layer(a, d)
    return methods


def run_case(kind, batch, device, repeats, previous):
    a, d = geometry(kind)
    methods = operators(a.to(device), d.to(device), previous)
    gen = torch.Generator().manual_seed(123)
    records = {
        name: {"times_ms": [], "max_errors": dict.fromkeys(("x", "dc", "db"), 0.0)}
        for name in methods
    }
    for step in range(repeats + 2):
        c, b, upstream, expected = sample(kind, a, d, batch, gen)
        c, b = c.to(device).requires_grad_(), b.to(device).requires_grad_()
        upstream = upstream.to(device)
        expected = [t.to(device) for t in expected]
        names = list(methods)
        offset = step % len(names)
        for name in names[offset:] + names[:offset]:
            record = records[name]
            if "failure" in record:
                continue
            try:
                if device == "cuda":
                    torch.cuda.synchronize()
                start = time.perf_counter_ns()
                x = methods[name](c, b)
                dc, db = torch.autograd.grad(x, (c, b), upstream)
                if device == "cuda":
                    torch.cuda.synchronize()
                ms = (time.perf_counter_ns() - start) / 1e6
                errors = record["max_errors"]
                for key, got, ref in zip(errors, (x, dc, db), expected, strict=True):
                    error = (got.detach() - ref).abs().max().item()
                    if not error <= TOLERANCE:
                        raise ArithmeticError(f"{key} max absolute error {error}")
                    errors[key] = max(errors[key], error)
                if step >= 2:
                    record["times_ms"].append(ms)
            except (ArithmeticError, RuntimeError, ValueError) as exc:
                records[name] = {"failure": f"step {step}: {exc}"[:240]}
    for record in records.values():
        if "failure" not in record:
            record["median_ms"] = statistics.median(record["times_ms"])
    return {
        "case": kind,
        "batch": batch,
        "rows": len(a),
        "columns": len(d),
        "results": records,
    }


def benchmark(device, repeats, previous):
    torch.set_num_threads(1)
    packages = ["qpth", "numpy"]
    if device == "cpu":
        packages.extend(("cvxpylayers", "cvxpy", "diffcp", "scs"))
    return {
        "torch": str(torch.__version__),
        "versions": {name: importlib.metadata.version(name) for name in packages},
        "device": torch.cuda.get_device_name() if device == "cuda" else "cpu",
        "tolerance": TOLERANCE,
        "cases": [run_case(*case, device, repeats, previous) for case in CASES],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument(
        "--previous", action="store_true", help="Include jkopt_previous from PYTHONPATH"
    )
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("positive repeats required")
    report = benchmark(args.device, args.repeats, args.previous)
    print(json.dumps(report, indent=2))
    if any(
        "failure" in row for case in report["cases"] for row in case["results"].values()
    ):
        raise SystemExit(1)
