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
    lines.extend(f" BV b x{j}" if binary else f" UP b x{j} 1" for j in range(teams * size))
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
