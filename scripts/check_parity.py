"""Compare MILP proofs on parity systems with known feasible and infeasible sides."""

import argparse
import csv
import random
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def instance(n, seed):
    rng = random.Random(seed)
    edges = [(i, (i + 1) % n) for i in range(n)]
    order = list(range(n))
    rng.shuffle(order)
    edges.extend(zip(order[::2], order[1::2], strict=True))
    rng.shuffle(edges)
    rhs = [0] * n
    for i, j in edges:
        if rng.randrange(2):
            rhs[i] ^= 1
            rhs[j] ^= 1
    return edges, rhs


def mps(edges, rhs):
    vertices = range(len(rhs))
    lines = ["NAME parity", "ROWS", " N cost"]
    lines.extend(f" E v{i}" for i in vertices)
    lines.append("COLUMNS")
    lines.extend(f" x{k} v{i} 1 v{j} 1" for k, (i, j) in enumerate(edges))
    lines.extend(f" z{i} v{i} -2" for i in vertices)
    lines.append("RHS")
    lines.extend(f" rhs v{i} {b}" for i, b in enumerate(rhs))
    lines.append("BOUNDS")
    lines.extend(f" BV b x{k}" for k in range(len(edges)))
    lines.extend(f" BV b z{i}" for i in vertices)
    return "\n".join([*lines, "ENDATA", ""])


def verify(point, edges, rhs):
    values = {k: float(v) for k, v in map(str.split, point.read_text().splitlines())}
    if any(v not in (0, 1) for v in values.values()):
        raise ValueError("nonbinary point")
    activity = [-2 * values[f"z{i}"] for i in range(len(rhs))]
    for k, (i, j) in enumerate(edges):
        activity[i] += values[f"x{k}"]
        activity[j] += values[f"x{k}"]
    if activity != rhs:
        raise ValueError("point violates a parity equation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        ["vertices", "seed", "conflict", "build", "status", "nodes", "iterations"]
    )
    builds = [("before", args.before), ("after", args.after)]
    with TemporaryDirectory() as tmp:
        model = Path(tmp) / "model.mps"
        point = Path(tmp) / "point.tsv"
        for n in (256, 512, 1024, 2048):
            for seed in range(5):
                edges, rhs = instance(n, seed)
                for conflict in (0, 1):
                    # The sum of all left sides is even. Flip one vertex
                    # to contradict it after checking the planted system.
                    rhs[0] ^= conflict
                    model.write_text(mps(edges, rhs))
                    for label, binary in builds:
                        point.unlink(missing_ok=True)
                        result = subprocess.run(
                            [
                                binary.resolve(),
                                "solve",
                                model,
                                "--method",
                                "milp",
                                "--threads",
                                "1",
                                "--node-limit",
                                "64",
                                "--time-limit",
                                "5",
                                "--tolerance",
                                "1e-8",
                                "--solution",
                                point,
                            ],
                            check=False,
                            capture_output=True,
                            text=True,
                            timeout=10,
                        )
                        fields = dict(
                            line.split(maxsplit=1)
                            for line in result.stdout.splitlines()
                        )
                        status = fields.get("status")
                        expected = "Infeasible" if conflict else "Optimal"
                        if result.returncode not in (0, 1) or status not in (
                            expected,
                            "NodeLimit",
                            "TimeLimit",
                        ):
                            raise ValueError((n, seed, label, status, result.stderr))
                        if (
                            point.exists()
                            or status == "Optimal"
                            or "objective" in fields
                        ):
                            verify(point, edges, rhs)
                            if float(fields["objective"]) != 0:
                                raise ValueError(
                                    "nonzero cost on a feasibility problem"
                                )
                        writer.writerow(
                            [
                                n,
                                seed,
                                conflict,
                                label,
                                status,
                                fields["nodes"],
                                fields["iterations"],
                            ]
                        )
                builds.reverse()


if __name__ == "__main__":
    main()
