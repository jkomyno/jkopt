"""Small structured controls using the same generators as the focused comparisons."""

from hashlib import sha256

import check_flow
import compare_assignment
import compare_blocks
import compare_capacity
import compare_logic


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
                        "objective": str(cost @ x + 0.5 * x @ q @ x),
                        "sha256": sha256(data).hexdigest(),
                    },
                    path,
                )
