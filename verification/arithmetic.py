"""Replay sparse CPU row observations against their original binary64 inputs."""

import subprocess
from fractions import Fraction as F

from certificate import Word, number

# Count, exact row value, and the only stage allowed to lose that value.
# Steps are zero-based. Every other operation has a zero error budget.
ROWS = {
    "Cast": (2, 1, (0, "cast")),
    "Product": (2, F(1, 2**46), (0, "multiply")),
    "Sum32": (3, 1, (1, "add")),
    "Sum64": (3, 1, (1, "add")),
    "Tiny": (1, F(1, 2**150), (0, "cast")),
}


def row_proof(terms, expected, loss):
    """Check every local absolute error before composing the final bound."""
    ideal = previous = radius = "0"
    proof = ["  have s0 : |(0:ℝ) - 0| ≤ 0 := by norm_num"]
    for i, term in enumerate(terms):
        a, x, b, y, p, out = map(number, term)
        c, m, s = (
            number(expected if loss == (i, stage) else 0)
            for stage in ("cast", "multiply", "add")
        )
        proof += [
            f"  have p{i} : |{a} * {x} - {p}| ≤ {c} + {m} := by",
            f"    apply productError (b := {b}) (y := {y})",
            "    all_goals norm_num [scalar, abs_eq_max_neg, max_def]",
            f"  have s{i + 1} := reductionError s{i} p{i}",
            f"    (show |{previous} + {p} - {out}| ≤ {s} by norm_num [scalar, abs_eq_max_neg, max_def])",
        ]
        ideal = f"({ideal} + {a} * {x})"
        radius = f"({radius} + ({c} + {m}) + {s})"
        previous = out
    total = number(expected if loss else 0)
    proof += [
        f"  rw [show ({total} : ℝ) = {radius} by norm_num]",
        f"  exact s{len(terms)}",
    ]
    steps = "\n".join(proof)
    return f"""
noncomputable def ideal : ℝ := {ideal}
noncomputable def observed : ℝ := {previous}
theorem result : |ideal - observed| ≤ {total} := by
{steps}
theorem values : ideal = {number(expected)} ∧ observed = {number(0 if loss else expected)} := by
  norm_num [ideal, observed, scalar]
"""


def row_answers(binary):
    run = subprocess.run(
        [binary.parent / "examples" / "lean_rows"],
        text=True,
        capture_output=True,
        timeout=10,
        check=True,
    )
    cases = ((label, fmt) for label in ROWS for fmt in ("f32", "f64"))
    for (label, fmt), line in zip(cases, run.stdout.splitlines(), strict=True):
        count, expected, loss = ROWS[label]
        name, precision, *data = line.split()
        if (name, precision) != (label, fmt) or len(data) != 6 * count:
            raise ValueError("unexpected sparse row trace")
        words = [
            Word("f64" if i % 6 < 2 else fmt, int(v, 16)) for i, v in enumerate(data)
        ]
        terms = [words[i : i + 6] for i in range(0, len(words), 6)]
        if fmt == "f64" and label != "Sum64":
            loss = None
        yield f"Row{label}{fmt}", row_proof(terms, expected, loss)
