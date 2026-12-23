"""Replay a small set of Blood CLI answers with jkopt's existing Lean verifier."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verification"))
import replay


def main():
    binary = HERE / "jkopt"
    problems = {
        "Linear": (replay.LP, replay.Problem((1,), (((-1,), -1),)), ["x"]),
        "Quadratic": (replay.QP, replay.Problem((-2,), (((-1,), 0),), ((0, 0, 2),)), ["x"]),
        "Coupled": (
            replay.COUPLED,
            replay.Problem(
                (-4, -6),
                (((-1, 0), 0), ((0, -1), 0)),
                ((0, 0, 2), (0, 1, 2), (1, 1, 2)),
            ),
            ["x", "y"],
        ),
    }
    proofs = {}
    for name, (text, problem, columns) in problems.items():
        point, cost = replay.solve(binary, text, "f64", columns)
        witness = replay.recover(problem, point, replay.EPS)
        proofs[name] = replay.emit(problem, witness, cost)
    proofs["MixedInteger"] = replay.mixed_integer_answer(binary)
    source = "import Jkopt\nopen Jkopt\n"
    names = ["Jkopt.certify", "Jkopt.errorBound", "Jkopt.splitBound", "Jkopt.impossible"]
    for name, proof in proofs.items():
        source += f"\nnamespace {name}\n{proof}\nend {name}\n"
        names.extend([f"{name}.result", f"{name}.report"])
    replay.check(source, names)
    print("Lean verified Blood points and reported costs for", ", ".join(proofs))


if __name__ == "__main__":
    main()
