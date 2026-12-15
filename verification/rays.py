"""Exact proofs for linear termination witnesses on the original upper rows."""

from certificate import hypothesis, number


def dot(coefficients, values):
    return (
        "("
        + " + ".join(
            f"{number(a)} * {x}" for a, x in zip(coefficients, values, strict=True)
        )
        + ")"
    )


def model(problem):
    if not problem.linear or problem.quadratic or problem.integers or problem.cones:
        raise ValueError("expected a continuous linear model")
    variables = [f"x {i}" for i in range(len(problem.linear))]
    slacks = [f"({number(b)} - {dot(a, variables)})" for a, b in problem.rows]
    conditions = " ∧ ".join([*(f"0 ≤ {r}" for r in slacks), "True"])
    feasible = (
        f"def feasible ({'x' if slacks else '_x'} : ℕ → ℝ) : Prop := {conditions}"
    )
    return feasible, slacks, variables


def infeasible(problem, prices):
    """Use jkopt's nonpositive upper-row multipliers. Include bounds as rows."""
    feasible, slacks, _ = model(problem)
    total, constant, proof = "0", "0", "le_refl 0"
    for i, (slack, (_, rhs), price) in enumerate(
        zip(slacks, problem.rows, prices, strict=True)
    ):
        weight = f"(-{number(price)})"
        total = f"({weight} * {slack} + {total})"
        constant = f"({weight} * {number(rhs)} + {constant})"
        proof = (
            f"add_nonneg (mul_nonneg (by norm_num [scalar]) {hypothesis(i)}) ({proof})"
        )
    return f"""
{feasible}
theorem result : ¬ ∃ x, feasible x := by
  rintro ⟨x, h⟩
  have pos : 0 ≤ {total} := {proof}
  have id : {total} = ({constant} : ℝ) := by
    norm_num [scalar]
    ring1
  rw [id] at pos
  norm_num [scalar] at pos
"""


def unbounded(problem, base, direction):
    """Prove every point on the exported ray feasible and its slope negative."""
    feasible, slacks, variables = model(problem)
    if len(base) != len(variables) or len(direction) != len(variables):
        raise ValueError("invalid ray dimension")
    values = list(map(number, base))
    steps = list(map(number, direction))
    path = "".join(
        f"if i = {i} then {v} + t * {steps[i]} else " for i, v in enumerate(values)
    )
    conditions = (
        ["    refine ⟨" + ", ".join(["?_"] * len(slacks) + ["trivial"]) + "⟩"]
        if slacks
        else ["    trivial"]
    )
    for a, b in problem.rows:
        rhs = f"({number(b)} - {dot(a, values)})"
        slope = f"(-{dot(a, steps)})"
        conditions.extend(
            [
                f"    · have hp : 0 ≤ {rhs} + t * {slope} :=",
                "        add_nonneg (by norm_num [scalar]) (mul_nonneg ht (by norm_num [scalar]))",
                "      convert hp using 1",
                "      dsimp [path, scalar]",
                "      ring1",
            ]
        )
    rows = "\n".join(conditions)
    return f"""
{feasible}
noncomputable def cost (x : ℕ → ℝ) : ℝ := {number(problem.offset)} + {dot(problem.linear, variables)}
noncomputable def path (t : ℝ) (i : ℕ) : ℝ := {path}0
theorem result : ∀ bound : ℝ, ∃ x, feasible x ∧ cost x < bound := by
  apply unboundedRay path {dot(problem.linear, steps)}
  · intro t ht
{rows}
  · intro t
    dsimp [cost, path, scalar]
    ring1
  · norm_num [scalar]
"""
