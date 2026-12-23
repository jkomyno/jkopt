"""Generate 200 deterministic optimization problems and check named solutions."""

import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generated_lps


@dataclass
class Case:
    path: Path
    family: str
    method: str
    cost: list[float]
    optimum: float
    # (sense, right hand side, sparse coefficients by variable index)
    rows: list[tuple[str, float, dict[int, float]]] = field(default_factory=list)
    binary: int = 0  # first k columns
    upper: float = math.inf
    # Lower triangle of the Hessian, in QPS column order.
    q: list[tuple[int, int, float]] = field(default_factory=list)

    def write(self):
        lines = [f"NAME {self.path.stem}", "ROWS", " N cost"]
        columns = [[f" x{j} cost {c}"] for j, c in enumerate(self.cost)]
        rhs = []
        for i, (sense, b, row) in enumerate(self.rows):
            lines.append(f" {sense} r{i}")
            rhs.append(f" B r{i} {b}")
            for j, value in row.items():
                columns[j].append(f" x{j} r{i} {value}")
        lines.append("COLUMNS")
        for column in columns:
            lines.extend(column)
        if rhs:
            lines.append("RHS")
            lines.extend(rhs)
        if self.binary or math.isfinite(self.upper):
            lines.append("BOUNDS")
            lines.extend(f" BV B x{j}" for j in range(self.binary))
            if math.isfinite(self.upper):
                lines.extend(f" UP B x{j} {self.upper}" for j in range(self.binary, len(columns)))
        if self.q:
            lines.append("QUADOBJ")
            lines.extend(f" x{j} x{i} {value}" for j, i, value in self.q)
        lines.append("ENDATA")
        self.path.write_text("\n".join(lines) + "\n", encoding="ascii")

    def validate(self, point: dict[str, float], objective: float):
        """Raise ValueError on a missing column, infeasible point or wrong cost."""
        if set(point) != {f"x{j}" for j in range(len(self.cost))}:
            raise ValueError("solution column names differ from input")
        x = [point[f"x{j}"] for j in range(len(self.cost))]
        tol = 1e-5
        for j, value in enumerate(x):
            if not math.isfinite(value) or not -tol <= value <= self.upper + tol:
                raise ValueError(f"x{j} violates bounds")
            if j < self.binary and min(abs(value), abs(1 - value)) > tol:
                raise ValueError(f"x{j} is not binary")
        for i, (sense, b, row) in enumerate(self.rows):
            error = math.fsum(a * x[j] for j, a in row.items()) - b
            violation = {"E": abs(error), "L": error, "G": -error}[sense]
            if violation > tol * (1 + abs(b)):
                raise ValueError(f"r{i} violates {sense} bound by {violation}")
        value = math.sumprod(self.cost, x) + math.fsum(
            a * x[i] * x[j] * (0.5 if i == j else 1) for j, i, a in self.q
        )
        if not math.isclose(objective, value, rel_tol=1e-9, abs_tol=1e-8):
            raise ValueError(f"reported {objective}, recomputed {value}")
        if not math.isclose(value, self.optimum, rel_tol=tol, abs_tol=tol):
            raise ValueError(f"solution costs {value}, optimum {self.optimum}")


def _lp(path, family, k, rng):
    n = 24 + 4 * k
    if family == "assignment":
        model = generated_lps.assignment(n // 2, rng, expanded=False)
    elif family == "packing":
        model = generated_lps.packing(n, rng)
    elif family == "narrow":
        model = generated_lps.narrow(n, rng)
    elif family == "balances":
        model = generated_lps.mixed(n, rng, signed=True)
    else:
        model = generated_lps.chains(16 * (k + 2), rng, cycles=True)
    senses, m, columns = model
    rng.shuffle(columns)
    # Choose c = A' y + r with feasible row prices y and complementary r.
    prices = [-rng.randint(1, 16) for _ in range(m)]
    rhs = [0] * m
    rows = [{} for _ in range(m)]
    cost = []
    for j, (x, entries) in enumerate(columns):
        cost.append(sum(prices[i] * a for i, a in entries) + (0 if x else rng.randint(1, 8)))
        for i, a in entries:
            rows[i][j] = a
            rhs[i] += a * x
    if len(senses) == 1:
        senses *= m
    return Case(path, family, "simplex", cost, math.sumprod(prices, rhs),
                list(zip(senses, rhs, rows, strict=True)))


def _milp(path, family, k, rng):
    if family == "knapsack":
        n = 12 + k
        weights = [rng.randint(2, 25) for _ in range(n)]
        profits = [rng.randint(1, 50) for _ in range(n)]
        capacity = sum(weights) // 2
        best = [0] * (capacity + 1)
        for w, profit in zip(weights, profits):
            for b in range(capacity, w - 1, -1):
                best[b] = max(best[b], best[b - w] + profit)
        return Case(path, family, "milp", [-p for p in profits], -best[-1],
                    [("L", capacity, dict(enumerate(weights)))], binary=n)
    if family == "vertex_cover":
        n = 13 + 2 * k
        weights = [rng.randint(5, 10) for _ in range(n)]
        rows = [("G", 1, {i: 1, (i + 1) % n: 1}) for i in range(n)]
        # Solve the cycle twice, with the first vertex fixed each way.
        opt = math.inf
        for first in (False, True):
            skip, take = (math.inf, weights[0]) if first else (0, math.inf)
            for w in weights[1:]:
                skip, take = take, min(skip, take) + w
            opt = min(opt, take, skip if first else math.inf)
        return Case(path, family, "milp", weights, opt, rows, binary=n)

    n = 5 + k // 3
    capacity = [rng.randint(5, 25) for _ in range(n)]
    fixed = [rng.randint(10, 70) for _ in range(n)]
    unit = sorted(rng.randint(1, 8) for _ in range(n))
    demand = sum(capacity) // 2
    rows = [("L", 0, {i: -capacity[i], n + i: 1}) for i in range(n)]
    rows.append(("E", demand, {n + i: 1 for i in range(n)}))
    # For each subset of open plants, dispatch cheapest production first.
    opt = math.inf
    for mask in range(1 << n):
        cost = 0
        left = demand
        for i in range(n):
            if mask & (1 << i):
                used = min(left, capacity[i])
                cost += fixed[i] + used * unit[i]
                left -= used
        if not left:
            opt = min(opt, cost)
    return Case(path, family, "milp", fixed + unit, opt, rows, binary=n)


def _qp(path, family, k, rng):
    n = (12 + 4 * k) if family == "covariance" else 128 * (k + 1)
    target = [rng.randint(1, 7) for _ in range(n)]
    q = []
    for j in range(n):
        q.append((j, j, rng.randint(4, 8)))
        if family == "smoothing" and j + 1 < n:
            q.append((j, j + 1, -1))
        if family == "covariance":
            q.extend((j, i, rng.choice((-1, 1)) / n) for i in range(j + 1, n))
    # Strict diagonal dominance makes Q positive definite. Set the linear
    # term to make the planted point stationary, including active constraints.
    cost = [0.0] * n
    for j, i, a in q:
        cost[j] -= a * target[i]
        if i != j:
            cost[i] -= a * target[j]
    optimum = 0.5 * math.sumprod(cost, target)
    rows = []
    if family == "budget":
        for start in range(0, n, 16):
            price = rng.randint(1, 4)
            group = range(start, start + 16)
            total = sum(target[j] for j in group)
            rows.append(("E", total, {j: 1 for j in group}))
            for j in group:
                cost[j] -= price
            optimum -= price * total
    if family == "box":
        for j, x in enumerate(target):
            if x == 7:
                cost[j] -= 3
                optimum -= 3 * x
    return Case(path, family, "pdhg", cost, optimum, rows, upper=7 if family == "box" else 10, q=q)


def generate(directory: Path):
    """Write all models to directory and yield their independent checks."""
    directory.mkdir(parents=True, exist_ok=True)
    for build, count, suffix, families in (
        (_lp, 16, "mps", ("assignment", "packing", "narrow", "balances", "chains")),
        (_milp, 16, "mps", ("knapsack", "vertex_cover", "fixed_charge")),
        (_qp, 18, "qps", ("box", "budget", "smoothing", "covariance")),
    ):
        for family in families:
            for k in range(count):
                path = directory / f"{family}-{k:02}.{suffix}"
                case = build(path, family, k, Random(path.stem))
                case.write()
                yield case
