"""Audit switched continuous flows against exact enumeration and fractional knapsack."""

import argparse
import csv
import itertools
import math
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import NamedTuple


class Flow(NamedTuple):
    group: int
    weight: int
    upper: int
    reward: int


class Group(NamedTuple):
    switch: int
    on: int
    limit: int


def instance(seed):
    rng = random.Random(seed)
    costs = [rng.randrange(-20, 41) for _ in range(8)]
    groups, flows = [], []
    for i in range(12):
        # Several flows can share or complement the same binary switch.
        group = Group(i % len(costs), rng.randrange(2), rng.randrange(3, 24))
        groups.append(group)
        for _ in range(1 + (i % 2 if seed % 2 else 0)):
            flows.append(
                Flow(i, rng.randrange(1, 6), rng.randrange(1, 9), rng.randrange(1, 12))
            )
    return costs, groups, flows, rng.randrange(10, 60)


def minimum(costs, groups, flows, capacity):
    """For fixed switches, consume resource units in descending reward order.

    Each unit draws on just one group and the shared budget. Moving a unit to
    a higher-reward flow with slack in both limits cannot hurt. All budgets in
    these units are integral even when the optimal flow values are fractional.
    """
    ordered = sorted(flows, key=lambda f: -f.reward)
    best = math.inf
    for z in itertools.product((0, 1), repeat=len(costs)):
        if sum(z[::2]) - sum(z[1::2]) < -1:
            continue
        room = [g.limit if z[g.switch] == g.on else 0 for g in groups]
        left = capacity
        cost = sum(c * v for c, v in zip(costs, z))
        for g, weight, upper, reward in ordered:
            used = min(left, room[g], weight * upper)
            cost -= used * reward
            room[g] -= used
            left -= used
        best = min(best, cost)
    return best


def mps(costs, groups, flows, capacity, sign):
    sense = "L" if sign == 1 else "G"
    lines = ["NAME flow", "ROWS", " N cost", " G balance", f" {sense} total"]
    lines.extend(f" {sense} g{i}" for i in range(len(groups)))
    lines.append("COLUMNS")
    for j, cost in enumerate(costs):
        lines.append(f" z{j} cost {cost} balance {1 - 2 * (j % 2)}")
        for i, g in enumerate(groups):
            if g.switch == j:
                lines.append(f" z{j} g{i} {sign * (1 - 2 * g.on) * g.limit}")
    for j, f in enumerate(flows):
        lines.append(f" x{j} cost {-f.reward * f.weight}")
        lines.append(f" x{j} total {sign * f.weight} g{f.group} {sign * f.weight}")
    lines.extend(["RHS", f" b balance -1 total {sign * capacity}"])
    lines.extend(f" b g{i} {sign * g.limit}" for i, g in enumerate(groups) if not g.on)
    lines.append("BOUNDS")
    lines.extend(f" BV b z{j}" for j in range(len(costs)))
    lines.extend(f" UP b x{j} {f.upper}" for j, f in enumerate(flows))
    return "\n".join([*lines, "ENDATA", ""])


def feasible(point, objective, costs, groups, flows, capacity):
    values = dict(line.split() for line in point.read_text().splitlines())
    z = [float(values[f"z{j}"]) for j in range(len(costs))]
    x = [float(values[f"x{j}"]) for j in range(len(flows))]
    if not all(v in (0, 1) for v in z) or sum(z[::2]) - sum(z[1::2]) < -1:
        return False
    usage = [0.0] * len(groups)
    cost = sum(c * v for c, v in zip(costs, z))
    for f, v in zip(flows, x):
        if not -1e-8 <= v <= f.upper + 1e-8:
            return False
        usage[f.group] += v * f.weight
        cost -= v * f.weight * f.reward
    return (
        abs(cost - objective) <= 1e-8
        and sum(usage) <= capacity + 1e-8
        and all(
            u <= g.limit * (z[g.switch] == g.on) + 1e-8 for g, u in zip(groups, usage)
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--seeds", type=int, default=100)
    parser.add_argument("--start", type=int, default=0)
    args = parser.parse_args()
    if args.seeds <= 0:
        parser.error("expected a positive seed count")
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        ["seed", "sign", "optimum", "status", "objective", "bound", "nodes", "outcome"]
    )
    failed = False
    with tempfile.TemporaryDirectory() as tmp:
        path, point = Path(tmp) / "case.mps", Path(tmp) / "solution"
        for seed in range(args.start, args.start + args.seeds):
            model = instance(seed)
            optimum = minimum(*model)
            for sign in (1, -1):
                path.write_text(mps(*model, sign))
                point.unlink(missing_ok=True)
                run = subprocess.run(
                    [
                        args.binary.resolve(),
                        "solve",
                        path,
                        "--method",
                        "milp",
                        "--time-limit",
                        "1",
                        "--tolerance",
                        "1e-8",
                        "--solution",
                        point,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=5,
                    check=False,
                )
                if run.returncode not in (0, 1):
                    raise RuntimeError(f"seed {seed} failed: {run.stderr}")
                fields = dict(
                    line.rsplit(maxsplit=1) for line in run.stdout.splitlines()
                )
                status = fields["status"]
                cost = float(fields.get("objective", "inf"))
                bound = float(fields.get("best bound", "-inf"))
                if (
                    status in ("Infeasible", "Unbounded")
                    or not bound <= optimum + 1e-8
                    or not cost >= optimum - 1e-8
                    or ("objective" in fields and not feasible(point, cost, *model))
                ):
                    outcome = "wrong"
                elif status == "Optimal":
                    outcome = "verified" if cost - bound <= 1e-8 else "wrong"
                else:
                    outcome = "unresolved"
                failed |= outcome != "verified"
                out.writerow(
                    [seed, sign, optimum, status, cost, bound, fields["nodes"], outcome]
                )
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
