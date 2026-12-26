# /// script
# requires-python = ">=3.14,<3.15"
# dependencies = [
#     "clarabel==0.11.1", "ecos==2.0.14", "numpy==2.5.5", "scipy==1.18.1", "scs==3.3.2",
# ]
# ///
"""Compare fresh one-thread CBLIB conic solves with one independent check in CBF units.

Every solver returns a primal x and constraint multipliers y in the CBF convention:
minimize c'x + c0 subject to A x + b in K and x in Kx, with y in K* and c - A'y in Kx*.
The check measures the linear-row and cone violations of A x + b and x, the dual cone
violations of y and c - A'y, and the relative gap between c'x and -b'y.
"""

import argparse
import csv
import gzip
import hashlib
import io
import math
import multiprocessing
import os
import re
import subprocess
import sys
import tempfile
from functools import cache
from importlib.metadata import version
from itertools import islice
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import NamedTuple

import bench_binary
import cbf
import large_socp
import numpy as np
from scipy import sparse

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / ".cache/benchmarks/cblib"
SOLVERS = ("jkopt", "clarabel", "scs", "ecos")
GRACE = 1.0  # seconds past the limit before a solver without a time limit is killed
HALF = math.sqrt(0.5)


class Model(NamedTuple):
    """A CBF model in minimization form with dense vectors and a CSR matrix."""

    sign: float  # 1 for MIN, -1 for MAX: original objective = sign * minimization objective
    c: np.ndarray
    c0: float
    a: sparse.csr_matrix
    b: np.ndarray
    var_cones: list[tuple[str, int]]
    con_cones: list[tuple[str, int]]


def model(raw):
    sign = 1.0 if raw.sense == "MIN" else -1.0
    c = np.zeros(raw.n)
    for j, value in raw.c:
        c[j] += value
    b = np.zeros(raw.m)
    for i, value in raw.b:
        b[i] += value
    rows, cols, values = zip(*raw.a) if raw.a else ((), (), ())
    a = sparse.csr_matrix((values, (rows, cols)), shape=(raw.m, raw.n))
    a.sum_duplicates()
    return Model(sign, sign * c, sign * raw.c0, a, b, raw.var_cones, raw.con_cones)


def large_model(source):
    """Read the matrix directly into compact arrays, keeping CBF semantics elsewhere."""
    lines = (line.strip() for line in source)
    lines = (line for line in lines if line and not line.startswith("#"))
    metadata = []
    entries = None
    for line in lines:
        if line != "ACOORD":
            metadata.append(line)
            continue
        if entries is not None:
            raise ValueError("duplicate ACOORD")
        count = int(next(lines))
        # The largest input has over 120 million triples. Avoid Python tuple lists.
        entries = np.loadtxt(islice(lines, count), dtype="i4,i4,f8", ndmin=1)
        if len(entries) != count:
            raise ValueError("truncated ACOORD")
    m = model(cbf.read("\n".join(metadata)))
    if entries is None:
        raise ValueError("missing ACOORD")
    matrix = sparse.csr_matrix((entries["f2"], (entries["f0"], entries["f1"])), shape=m.a.shape)
    return m._replace(a=matrix)


def load(case):
    path = CACHE / f"{case['name']}.cbf.gz"
    if "crc32" in case:
        large_socp.validate(path, case)
        with gzip.open(path, "rt") as handle:
            return large_model(handle)
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != case["sha256"]:
            raise ValueError(f"{path.name} differs from the pinned CBLIB archive")
        source.seek(0)
        with gzip.open(source, "rt") as handle:
            return model(cbf.read(handle.read()))


def blocks(cones):
    start = 0
    for kind, size in cones:
        yield kind, slice(start, start + size)
        start += size


def rotate(v):
    """Map a rotated cone point to the Lorentz cone; the map is orthogonal and symmetric."""
    v = np.array(v, dtype=float)
    v[0], v[1] = HALF * (v[0] + v[1]), HALF * (v[0] - v[1])
    return v


def lorentz_distance(v):
    head, tail = v[0], np.linalg.norm(v[1:])
    if tail <= head:
        return 0.0
    if tail <= -head:
        return math.hypot(head, tail)
    return (tail - head) * HALF


def distance(kind, v):
    """Euclidean distance from v to the cone; every cone here is self-dual except F and L=."""
    if kind == "F":
        return 0.0
    if kind == "L+":
        return np.linalg.norm(np.minimum(v, 0))
    if kind == "L-":
        return np.linalg.norm(np.maximum(v, 0))
    if kind == "L=":
        return np.linalg.norm(v)
    return lorentz_distance(rotate(v) if kind == "QR" else v)


DUAL = {"F": "L=", "L=": "F", "L+": "L+", "L-": "L-", "Q": "Q", "QR": "QR"}


class Score(NamedTuple):
    status: str
    claimed: bool
    seconds: float
    primal: float
    cone: float
    dual: float
    gap: float
    objective: float
    objective_error: float
    kkt_pass: bool
    bound_error: float | None
    verified: bool


def check(m, x, y):
    """Primal linear and cone residuals, dual cone residual, gap and the original objective."""
    if x is None or y is None:
        return (math.inf,) * 4 + (math.nan,)
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != m.c.shape or y.shape != m.b.shape:
        raise ValueError("wrong point dimensions")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        return (math.inf,) * 4 + (math.nan,)
    r = m.a @ x + m.b
    s = m.c - m.a.T @ y
    linear, cone, dual = [], [], []
    for values, duals, cones in ((r, y, m.con_cones), (x, s, m.var_cones)):
        for kind, block in blocks(cones):
            (linear if kind in cbf.LINEAR else cone).append(distance(kind, values[block]))
            dual.append(distance(DUAL[kind], duals[block]))
    norm = np.linalg.norm
    primal_scale, dual_scale = 1 + norm(m.b), 1 + norm(m.c)
    p, d = m.c @ x + m.c0, -m.b @ y + m.c0
    return (norm(linear) / primal_scale, norm(cone) / primal_scale, norm(dual) / dual_scale,
            abs(p - d) / (1 + abs(p) + abs(d)), m.sign * p)


def standard(m):
    """Rows P [A x + b; x] in zero, nonnegative and Lorentz cone order.

    Returns (G, h, zero, nonnegative, lorentz, P) for G x + s = h with s in the cones. A
    solver's multipliers z map back to CBF multipliers by y = (P' z)[:m].
    """
    z_rows, l_rows, q_rows, q_dims = [], [], [], []
    size = m.b.size
    for offset, cones in ((0, m.con_cones), (size, m.var_cones)):
        for kind, block in blocks(cones):
            index = np.arange(block.start, block.stop) + offset
            if kind == "L=":
                z_rows += [{i: 1.0} for i in index]
            elif kind == "L+":
                l_rows += [{i: 1.0} for i in index]
            elif kind == "L-":
                l_rows += [{i: -1.0} for i in index]
            elif kind == "Q":
                q_rows += [{i: 1.0} for i in index]
                q_dims.append(len(index))
            elif kind == "QR":
                first, second = index[:2]
                q_rows += [{first: HALF, second: HALF}, {first: HALF, second: -HALF}]
                q_rows += [{i: 1.0} for i in index[2:]]
                q_dims.append(len(index))
    rows = z_rows + l_rows + q_rows
    entries = [(r, i, v) for r, row in enumerate(rows) for i, v in row.items()]
    r_idx, c_idx, values = zip(*entries) if entries else ((), (), ())
    p = sparse.csr_matrix((values, (r_idx, c_idx)), shape=(len(rows), size + m.c.size))
    stacked = sparse.vstack((m.a, sparse.eye(m.c.size)), format="csc")
    g = (-(p @ stacked)).tocsc()
    h = p @ np.r_[m.b, np.zeros(m.c.size)]
    return g, h, len(z_rows), len(l_rows), q_dims, p


def clarabel_solver(m, tol, limit):
    import clarabel

    g, h, zero, nonnegative, lorentz, p = standard(m)
    cones = ([clarabel.ZeroConeT(zero)] if zero else []) + (
        [clarabel.NonnegativeConeT(nonnegative)] if nonnegative else []) + [
        clarabel.SecondOrderConeT(dim) for dim in lorentz]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.time_limit = limit
    settings.tol_feas = settings.tol_gap_abs = settings.tol_gap_rel = tol
    n = m.c.size

    def run(*, timers=False):
        solver = clarabel.DefaultSolver(sparse.csc_matrix((n, n)), m.c, g, h, cones, settings)
        solution = solver.solve()
        if timers:
            solver.print_timers()
        return solution

    def point(solution):
        y = (p.T @ np.asarray(solution.z))[:m.b.size]
        return str(solution.status), solution.status == clarabel.SolverStatus.Solved, solution.x, y

    return run, point


def scs_solver(m, tol, limit):
    import scs

    g, h, zero, nonnegative, lorentz, p = standard(m)
    data = {"A": g, "b": h, "c": m.c}
    cone = {"z": zero, "l": nonnegative, "q": lorentz}
    settings = {"eps_abs": tol, "eps_rel": tol, "time_limit_secs": limit, "max_iters": 10**9,
                "verbose": False}

    def run():
        return scs.SCS(data, cone, **settings).solve()

    def point(result):
        status = result["info"]["status"]
        y = (p.T @ np.asarray(result["y"]))[:m.b.size]
        return status, status == "solved", result["x"], y

    return run, point


def ecos_solver(m, tol, limit):
    import ecos

    g, h, zero, nonnegative, lorentz, p = standard(m)
    dims = {"l": nonnegative, "q": lorentz, "e": 0}
    settings = {"feastol": tol, "abstol": tol, "reltol": tol, "verbose": False}
    equality = {"A": g[:zero], "b": h[:zero]} if zero else {}

    def run():
        return ecos.solve(m.c, g[zero:], h[zero:], dims, **equality, **settings)

    def point(result):
        info = result["info"]
        z = np.r_[result["y"] if zero else [], result["z"]]
        y = (p.T @ z)[:m.b.size]
        return info["infostring"], info["exitFlag"] == 0, result["x"], y

    return run, point


ADAPTERS = {"clarabel": clarabel_solver, "scs": scs_solver, "ecos": ecos_solver}


def solve(name, m, tol, limit, ready=lambda: None):
    """Time solver setup and solve; conversion to the solver's form stays outside."""
    run, point = ADAPTERS[name](m, tol, limit)
    ready()
    start = perf_counter()
    raw = run()
    seconds = perf_counter() - start
    status, ok, x, y = point(raw)
    return status, ok, seconds, np.asarray(x, dtype=float), np.asarray(y, dtype=float)


def serve(connection, name):
    os.environ["OMP_NUM_THREADS"] = "1"
    while (job := connection.recv()) is not None:
        case, tol, limit = job
        try:
            connection.send(solve(name, load(case), tol, limit, lambda: connection.send("ready")))
        except Exception as error:  # noqa: BLE001 - report any solver failure as a status
            connection.send((f"Error: {error}", False, math.inf, None, None))


class Worker:
    """A persistent child process per solver, killed when a solve overruns."""

    def __init__(self, name):
        self.name, self.process = name, None

    def start(self):
        self.connection, child = multiprocessing.Pipe()
        self.process = multiprocessing.get_context("spawn").Process(
            target=serve, args=(child, self.name), daemon=True)
        self.process.start()

    def stop(self):
        self.process.kill()
        self.process.join()
        self.process = None

    def solve(self, case, options):
        if self.process is None:
            self.start()
        try:
            self.connection.send((case, options.tolerance, options.time_limit))
            # Imports, model conversion and adapter setup precede the timer.
            # A failed worker must not block the remaining cases indefinitely.
            setup = 600 if "crc32" in case else 30
            if not self.connection.poll(3 * options.time_limit + setup):
                self.stop()
                return "SetupTimeout", False, math.inf, None, None
            message = self.connection.recv()
            if message != "ready":
                return message
            if not self.connection.poll(options.time_limit + GRACE):
                self.stop()
                return "Killed", False, math.inf, None, None
            return self.connection.recv()
        except (EOFError, OSError):
            self.stop()
            return "Crashed", False, math.inf, None, None


def rotation(cones, size):
    """The symmetric orthogonal map that sends each QR block of a stacked vector to Q."""
    values = [1.0] * size
    rows, cols = list(range(size)), list(range(size))
    for kind, block in blocks(cones):
        if kind == "QR":
            first, second = block.start, block.start + 1
            values[first], values[second] = HALF, -HALF
            rows += [first, second]
            cols += [second, first]
            values += [HALF, HALF]
    return sparse.csr_matrix((values, (rows, cols)), shape=(size, size))


def jkopt_input(m, *, output=None):
    """jkopt rows: linear CBF rows as bounds, cone blocks as affine cones, variable cones as rows.

    Returns the harness text and a function mapping jkopt multipliers to CBF multipliers.
    When output is given, stream the text to that file and return None in its place.
    """
    n, size = m.c.size, m.b.size
    lower, upper = np.full(n, -math.inf), np.full(n, math.inf)
    row_lo, row_hi = np.full(size, -math.inf), np.full(size, math.inf)
    turn = rotation(m.con_cones, size)
    offsets = {}
    for kind, block in blocks(m.con_cones):
        if kind == "L+":
            row_lo[block] = -m.b[block]
        elif kind == "L-":
            row_hi[block] = -m.b[block]
        elif kind == "L=":
            row_lo[block] = row_hi[block] = -m.b[block]
        elif kind in ("Q", "QR"):
            offsets[block.start] = block
    shift = turn @ m.b
    offsets = {first: shift[block] for first, block in offsets.items()}
    var_rows = []
    for kind, block in blocks(m.var_cones):
        if kind == "L+":
            lower[block] = 0
        elif kind == "L-":
            upper[block] = 0
        elif kind == "L=":
            lower[block] = upper[block] = 0
        elif kind in ("Q", "QR"):
            offsets[size + len(var_rows)] = np.zeros(block.stop - block.start)
            var_rows += range(block.start, block.stop)
    var_turn = rotation([(kind, size) for kind, size in m.var_cones if kind in ("Q", "QR")],
                        len(var_rows))
    picked = sparse.csr_matrix((np.ones(len(var_rows)), (range(len(var_rows)), var_rows)),
                               shape=(len(var_rows), n))
    matrix = sparse.vstack((turn @ m.a, var_turn @ picked)).tocoo()
    keep = matrix.data != 0
    rows = size + len(var_rows)
    stream = output if output is not None else io.StringIO()
    stream.write(f"{n} {rows} {keep.sum()} {len(offsets)}\n")
    stream.writelines(f"{c!r} {lo!r} {hi!r}\n"
                      for c, lo, hi in zip(m.c.tolist(), lower.tolist(), upper.tolist()))
    stream.writelines(f"{lo!r} {hi!r}\n" for lo, hi in zip(row_lo.tolist(), row_hi.tolist()))
    stream.write("-inf inf\n" * len(var_rows))
    # Limit temporary lists to one block of triples, even for the 120M-entry case.
    for first in range(0, matrix.nnz, 100_000):
        indices = np.flatnonzero(keep[first:first + 100_000]) + first
        triples = zip(matrix.row[indices].tolist(), matrix.col[indices].tolist(),
                      matrix.data[indices].tolist())
        stream.writelines(f"{i} {j} {v!r}\n" for i, j, v in triples)
    for first, offset in sorted(offsets.items()):
        stream.write(" ".join([str(first), *map(repr, offset.tolist())]) + "\n")
    text = stream.getvalue() if output is None else None
    return text, lambda y: turn @ np.asarray(y[:size], dtype=float)


def run_jkopt(binary, m, options, directory, *, counters=None):
    problem, point = directory / "problem.txt", directory / "point.txt"
    with problem.open("w") as output:
        _, multipliers = jkopt_input(m, output=output)
    point.unlink(missing_ok=True)
    command = [binary, problem, "--tolerance", str(options.tolerance), "--time-limit",
               str(options.time_limit), "--precision", options.precision,
               "--device", options.device, "--point", point]
    if options.method == "auto":
        command.extend(["--method", "auto"])
    if counters is not None:
        command = ["/usr/bin/time", "-l", *command]
    try:  # The harness enforces the limit; this only guards against a hang.
        result = subprocess.run(command, capture_output=True, text=True, check=False,
                                timeout=3 * options.time_limit + (600 if m.a.nnz > 5_000_000 else 30))
    except subprocess.TimeoutExpired:
        return "Killed", False, math.inf, None, None
    if counters is not None:
        for key, label in (("instructions", "instructions retired"), ("cycles", "cycles elapsed"),
                           ("rss", "maximum resident set size")):
            match = re.search(r"(\d+)\s+" + label, result.stderr)
            if not match:
                raise ValueError(f"macOS time did not report {label}")
            counters[key] = int(match[1])
    row = next(csv.DictReader(result.stdout.splitlines(), delimiter="\t"), None)
    if counters is not None and row:
        counters.update(iterations=row.get("iterations"), setup=row.get("setup_seconds"),
                        solve=row.get("seconds"))
    status = row["status"] if row else f"Exit {result.returncode}: {result.stderr.strip()[-200:]}"
    if not point.exists():
        return status, False, math.inf, None, None
    values = np.array([float(v) for v in point.read_text().split()])
    seconds, x, y = values[0], values[1:1 + m.c.size], values[1 + m.c.size:]
    return status, status == "Optimal", seconds, x, multipliers(y)


@cache
def objective_bounds():
    """Only apply independently checked bounds to the identical parsed input."""
    with (ROOT / "benchmarks/results/plates/bounds.tsv").open() as source:
        return {row["sha256"]: (float(row["lower"]), float(row["upper"]))
                for row in csv.DictReader(source, delimiter="\t")
                if row["coefficients"] == "binary64"}


def bound_error(objective, bounds):
    if bounds is None:
        return None
    if not math.isfinite(objective):
        return math.inf
    lower, upper = bounds
    nearest = min(upper, max(lower, objective))
    return float(abs(objective - nearest) / (1 + abs(objective) + abs(nearest)))


def score(m, case, result, options):
    status, ok, seconds, x, y = result
    primal, cone, dual, gap, objective = check(m, x, y)
    reference = float(case["objective"]) if case["objective"] else math.nan
    error = abs(objective - reference) / max(1, abs(reference))
    kkt_pass = (ok and 0 <= seconds <= options.time_limit
                and all(math.isfinite(v) and v <= options.tolerance
                        for v in (primal, cone, dual, gap)))
    distance = bound_error(objective, objective_bounds().get(case.get("sha256")))
    verified = kkt_pass and (distance is None or distance <= options.tolerance)
    return Score(status, ok, seconds, primal, cone, dual, gap, objective, error,
                 kkt_pass, distance, verified)


def sgm10(rows, limit):
    """Shifted geometric mean with a 10 s shift; a failure costs the time limit."""
    total = sum(math.log1p((row.seconds if row.verified else limit) / 10) for row in rows)
    return 10 * math.expm1(total / len(rows))


def summarize(samples, options):
    rounds = range(options.rounds)
    for name, cases in samples.items():
        per_round = [[rows[r] for rows in cases.values()] for r in rounds]
        numerical = [sum(row.kkt_pass for row in rows) for rows in per_round]
        counts = [sum(row.verified for row in rows) for rows in per_round]
        claims = [sum(row.claimed for row in rows) for rows in per_round]
        times = [sgm10(rows, options.time_limit) for rows in per_round]
        print(f"{name}: claimed {claims}, KKT {numerical}, verified {counts} of {len(cases)} per round, "
              f"SGM10 {[round(t, 4) for t in times]} s, median {median(times):.4f} s",
              file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large-socp", action="store_true",
                        help="select the 18 large Mittelmann SOCPs instead of the 41-model panel")
    parser.add_argument("--only", nargs="+", help="instance names")
    parser.add_argument("--method", choices=("pdhg", "auto"), default="pdhg", help="jkopt only")
    parser.add_argument("--direct", action="store_true",
                        help="build jkopt with the sparse solver for --method auto on CPU f64")
    parser.add_argument("--rounds", type=int, default=1)
    parser.add_argument("--counters", action="store_true",
                        help="include jkopt steps, stage times and macOS process counters")
    parser.add_argument("--time-limit", type=float, default=10.0)
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--device", choices=("cpu", "wgpu", "cuda"), default="cpu",
                        help="jkopt only, use --precision f32 on Metal")
    parser.add_argument("--precision", choices=("f64", "f32"), default="f64", help="jkopt only")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--solvers", nargs="+", choices=SOLVERS)
    group.add_argument("--jkopt-pair", nargs=2, type=Path, metavar=("BEFORE", "AFTER"),
                       help="alternate two prebuilt cblib harnesses on the same instances")
    options = parser.parse_args()
    binaries = {}
    if options.jkopt_pair:
        binaries = dict(zip(("before", "after"), (p.resolve() for p in options.jkopt_pair)))
        options.solvers = list(binaries)
    elif options.solvers is None:
        options.solvers = list(SOLVERS)
    if options.counters and (sys.platform != "darwin" or
                             (not binaries and options.solvers != ["jkopt"])):
        parser.error("--counters requires macOS and --jkopt-pair or --solvers jkopt")
    if options.direct and (options.jkopt_pair or "jkopt" not in options.solvers
                           or options.device != "cpu" or options.precision != "f64"
                           or options.method != "auto"):
        parser.error("--direct requires a local jkopt build with --method auto on CPU f64")
    if options.rounds < 1 or not all(math.isfinite(v) and v > 0
                                     for v in (options.time_limit, options.tolerance)):
        parser.error("rounds, time limit and tolerance must be positive and finite")
    if len(set(options.solvers)) != len(options.solvers):
        parser.error("duplicate solver")
    if options.large_socp:
        try:
            cases = large_socp.selection(options.only)
        except ValueError as error:
            parser.error(str(error))
    else:
        with (ROOT / "benchmarks/cblib.tsv").open() as handle:
            lines = (line for line in handle if not line.startswith("#"))
            cases = [case for case in csv.DictReader(lines, delimiter="\t")
                     if options.only is None or case["name"] in options.only]
        if options.only:
            missing = set(options.only) - {case["name"] for case in cases}
            if missing:
                parser.error(f"unknown instances {sorted(missing)}")
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "RAYON_NUM_THREADS"):
        os.environ[variable] = "1"  # Inherited by every solver process.
    versions = {name: version(name) for name in options.solvers if name in ADAPTERS}
    print(f"python {sys.version.split()[0]}, {versions}", file=sys.stderr)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    stages = ("iterations", "setup", "solve") if options.counters else ()
    work = ("instructions", "cycles", "rss") if options.counters else ()
    writer.writerow(["round", "solver", "name", "tolerance", "limit",
                     *stages, *Score._fields, *work])
    samples = {name: {case["name"]: [] for case in cases} for name in options.solvers}
    workers = {name: Worker(name) for name in versions}
    features = [] if options.device == "cpu" else [options.device]
    if options.direct:
        features.append("direct")
    label = {"jkopt": "-".join(["jkopt", *features, options.precision]) if features
             else "jkopt-f32" if options.precision == "f32" else "jkopt"}
    if options.method == "auto":
        label["jkopt"] += "-auto"
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if "jkopt" in options.solvers:
            binaries["jkopt"] = bench_binary.build(directory, "cblib", features)
        for trial in range(options.rounds):
            for index, case in enumerate(cases):
                m = load(case)
                shift = (trial + index) % len(options.solvers)
                for name in options.solvers[shift:] + options.solvers[:shift]:
                    counts = {}
                    if name in binaries:
                        result = run_jkopt(binaries[name], m, options, directory,
                                           counters=counts if options.counters else None)
                    else:
                        result = workers[name].solve(case, options)
                    row = score(m, case, result, options)
                    samples[name][case["name"]].append(row)
                    writer.writerow([trial + 1, label.get(name, name), case["name"],
                                     options.tolerance, options.time_limit,
                                     *map(counts.get, stages), *row, *map(counts.get, work)])
                    sys.stdout.flush()
    for worker in workers.values():
        if worker.process is not None:
            worker.connection.send(None)
            worker.process.join()
    summarize(samples, options)


if __name__ == "__main__":
    main()
