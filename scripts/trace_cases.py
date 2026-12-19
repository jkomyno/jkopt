"""Small structured controls using the same generators as the focused comparisons."""

from fractions import Fraction
from hashlib import sha256


def quotas(teams, size, binary):
    lines = ["NAME quota", "ROWS", " N obj"]
    lines.extend(f" E g{i}" for i in range(teams))
    lines.append("COLUMNS")
    for j in range(teams * size):
        lines.append(f" x{j} obj {(j * 173 + 31) % size + 1} g{j // size} 1")
    lines.append("RHS")
    lines.extend(f" rhs g{i} {size // 2}" for i in range(teams))
    lines.append("BOUNDS")
    lines.extend(
        f" BV b x{j}" if binary else f" UP b x{j} 1" for j in range(teams * size)
    )
    return "\n".join([*lines, "ENDATA", ""]).encode()


def controls(directory):
    import check_flow
    import compare_assignment
    import compare_blocks
    import compare_capacity
    import compare_logic

    path = directory / "control.mps"

    def record(name, optimum, kind="milp"):
        case = {
            "name": name,
            "kind": kind,
            "status": "opt" if optimum is not None else "unkn",
            "objective": str(optimum) if optimum is not None else "",
            "sha256": sha256(path.read_bytes()).hexdigest(),
        }
        return case, path

    for teams, size in [(4, 32), (32, 64), (64, 128)]:
        k = size // 2
        for kind in ("lp", "milp"):
            path.write_bytes(quotas(teams, size, kind == "milp"))
            yield record(f"quota-{kind}-{teams * size}", teams * k * (k + 1) // 2, kind)

    for seed in range(4):
        model = check_flow.instance(seed)
        for sign in (1, -1):
            path.write_text(check_flow.mps(*model, sign))
            yield record(f"flow-{seed}-{sign}", check_flow.minimum(*model))
        for restricted in (False, True):
            optimum, *_ = compare_capacity.model(seed, 64, path, restricted)
            yield record(f"capacity-{seed}-{int(restricted)}", optimum)
        path.write_bytes(compare_assignment.generate(seed, 4))
        yield record(f"assignment-{seed}", 0)
        clauses, costs = compare_logic.instance(24, seed)
        path.write_bytes(compare_logic.mps(clauses, costs))
        yield record(f"logic-{seed}", compare_logic.minimum(clauses, costs))

    for links in (1, 2, 3):
        compare_blocks.generate(path, 8, links, 0)
        yield record(f"packing-{links}", None)
        compare_blocks.cycles(path, 8, links, 0)
        yield record(f"cycles-{links}", compare_blocks.cycle_optimum(8, links))


def portfolios(directory):
    """Plant primal and dual solutions for dense, strictly convex budget QPs."""
    import numpy as np

    path = directory / "portfolio.qps"
    for n in (65, 96, 128):
        for active in (0, n // 8, n // 3, 3 * n // 4):
            for seed in range(100, 103):
                rng = np.random.default_rng(seed)
                factors = rng.integers(-4, 5, size=(n, 8)).astype(float)
                q = factors @ factors.T + np.diag(rng.integers(10, 31, size=n))
                x = rng.random(n)
                x[rng.choice(n, active, replace=False)] = 0
                x /= x.sum()
                # Gradient 1 on free coordinates, strictly higher at zero.
                cost = 1 - q @ x + (x == 0) * rng.uniform(0.01, 1, size=n)
                lines = ["NAME portfolio", "ROWS", " N cost", " E budget", "COLUMNS"]
                lines.extend(f" x{i} cost {v} budget 1" for i, v in enumerate(cost))
                lines.extend(["RHS", " rhs budget 1", "BOUNDS"])
                lines.extend(f" UP b x{i} 1" for i in range(n))
                lines.append("QUADOBJ")
                for i in range(n):
                    lines.extend(
                        f" x{i} x{j} {q[i, j]}" for j in range(i, n) if q[i, j]
                    )
                data = "\n".join([*lines, "ENDATA", ""]).encode()
                path.write_bytes(data)
                yield (
                    {
                        "name": f"portfolio-{n}-{active}-{seed}",
                        "kind": "qp",
                        "planted": True,
                        "objective": str(cost @ x + 0.5 * x @ q @ x),
                        "sha256": sha256(data).hexdigest(),
                    },
                    path,
                )


def budgets(root):
    """Plant a dual price for a weighted sum of box-constrained variables."""
    import numpy as np

    path = root / "budget.qps"
    for n in (32, 96, 256, 512, 1024):
        for seed in range(100, 105):
            rng = np.random.default_rng(seed)
            q = rng.uniform(0.5, 3.0, n)
            a = rng.uniform(0.5, 1.5, n)
            cost = rng.normal(size=n)
            caps = rng.uniform(0.25, 2.0, n)
            price = rng.uniform(-0.2, 1.5)
            x = np.clip((price * a - cost) / q, 0.0, caps)
            b = a @ x
            data = "\n".join(
                [
                    "NAME budget",
                    "ROWS",
                    " N cost",
                    " E budget",
                    "COLUMNS",
                    *(f" x{i} cost {cost[i]} budget {a[i]}" for i in range(n)),
                    "RHS",
                    f" rhs budget {b}",
                    "BOUNDS",
                    *(f" UP b x{i} {caps[i]}" for i in range(n)),
                    "QUADOBJ",
                    *(f" x{i} x{i} {q[i]}" for i in range(n)),
                    "ENDATA",
                    "",
                ]
            ).encode()
            path.write_bytes(data)
            yield (
                {
                    "name": f"budget-{n}-{seed}",
                    "kind": "qp",
                    "planted": True,
                    "objective": str(cost @ x + 0.5 * (q * x) @ x),
                    "budget_data": (a, b, q, cost, caps),
                    "sha256": sha256(data).hexdigest(),
                },
                path,
            )


def budget_gap(data, x, y):
    """Recompute the normalized complementarity gap on the binary64 inputs exactly."""
    a, b, q, cost, caps = data
    price = Fraction(y[0])
    rhs = Fraction(float(b))
    activity = linear = quadratic = bound = slack = 0
    for terms in zip(a, q, cost, caps, x, strict=True):
        weight, d, c, cap, value = (Fraction(float(t)) for t in terms)
        activity += weight * value
        linear += c * value
        quadratic += d * value * value
        reduced = c + d * value - price * weight
        endpoint = 0 if reduced > 0 else cap
        bound += reduced * endpoint
        slack += abs(reduced * (value - endpoint))
    objective = linear + quadratic / 2
    bound += price * rhs - quadratic / 2
    numerator = slack + abs(price * (activity - rhs))
    return float(numerator / (1 + abs(objective) + abs(bound)))


def coupled(directory):
    """Plant active box bounds and equality prices on a cyclic, strictly convex QP."""
    import numpy as np

    path = directory / "coupled.qps"
    for n in (40, 96, 176, 224):
        for m in (n // 2, 3 * n // 4):
            for seed in range(840, 843):
                rng = np.random.default_rng(seed)
                q = np.eye(n) * 4
                for i in range(n):
                    j = (i + 1) % n
                    q[i, j] = q[j, i] = rng.integers(1, 5) / 8
                a = np.eye(m, n)
                for i in range(m):
                    indices = rng.choice(n, 5, replace=False)
                    a[i, indices] += rng.integers(-4, 5, size=5) / 8
                x = rng.integers(0, 9, size=n) / 8
                y = rng.integers(-12, 13, size=m) / 8
                # Positive gradient at zero, negative at one, zero in the interior.
                c = -q @ x + a.T @ y + np.where(x == 0, 1, np.where(x == 1, -1, 0))
                lines = ["NAME coupled", "ROWS", " N OBJ"]
                lines.extend(f" E R{i}" for i in range(m))
                lines.append("COLUMNS")
                for j in range(n):
                    lines.append(f" X{j} OBJ {c[j]}")
                    lines.extend(f" X{j} R{i} {a[i, j]}" for i in np.flatnonzero(a[:, j]))
                lines.append("RHS")
                lines.extend(f" RHS1 R{i} {v}" for i, v in enumerate(a @ x))
                lines.append("BOUNDS")
                lines.extend(f" UP BND1 X{i} 1" for i in range(n))
                lines.append("QUADOBJ")
                for i in range(n):
                    lines.extend(f" X{i} X{j} {q[i, j]}" for j in range(i, n) if q[i, j])
                data = "\n".join([*lines, "ENDATA", ""]).encode()
                path.write_bytes(data)
                yield {
                    "name": f"coupled-{n}-{m}-{seed}",
                    "tolerance": 1e-6,
                    "kind": "qp",
                    "objective": str((q @ x / 2 + c) @ x),
                    "planted": True,
                    "sha256": sha256(data).hexdigest(),
                }, path


def nested(_directory):
    """Independent quartic losses with a known constrained minimizer per block."""
    import random

    import cbf

    for count in (32, 256, 1024):
        # Seeds 185 and 186 exposed the curvature error. The other
        # two seeds were reserved for evaluation after the fix.
        for seed in (185, 186, 817, 818):
            rng = random.Random(seed)
            variables, cost, matrix, offsets = [], [], [], []
            optimum = 0.0
            for i in range(count):
                # min w*u, u >= t^2, t >= (x-a)^2 + (x-b)^2, x >= l.
                # All data and the exact optimum are small binary fractions.
                a = rng.randrange(-8, 9) / 8
                b = a + rng.randrange(2, 10) / 8
                lower = (a + b) / 2 + rng.choice((-3, -1, 1, 3)) / 8
                weight = rng.randrange(1, 9) / 4
                x = max(lower, (a + b) / 2)
                optimum += weight * ((x - a) ** 2 + (x - b) ** 2) ** 2

                # Free x, t and u, followed by two rotated cones.
                variables.extend([("F", 3), ("QR", 4), ("QR", 3)])
                j, r = 10 * i, 7 * i
                cost.append((j + 2, weight))
                for k, shift in enumerate((0.5, 0, -a, -b, 0.5, 0, 0)):
                    if shift:
                        offsets.append((r + k, shift))
                    matrix.append((r + k, j + 3 + k, -1.0))
                for k, col in ((1, 1), (2, 0), (3, 0), (5, 2), (6, 1)):
                    matrix.append((r + k, j + col, 1.0))
                matrix.append((7 * count + i, j, 1.0))
                offsets.append((7 * count + i, -lower))
            case = {
                "name": f"nested-{count}-{seed}",
                "kind": "socp",
                "status": "opt",
                "planted": True,
                "objective": optimum,
                "tolerance": 1e-6,
            }
            yield case, cbf.Cbf(
                "MIN", 10 * count, 8 * count, variables,
                [("L=", 7 * count), ("L+", count)], cost, 0., matrix, offsets,
            )
