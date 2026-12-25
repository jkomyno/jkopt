"""Exact proofs for infeasibility and unboundedness in original coordinates."""

from certificate import cone_terms, hypothesis, linear_form, number, objective


def dot(coefficients, values):
    return (
        "("
        + " + ".join(
            f"{number(a)} * {x}" for a, x in zip(coefficients, values, strict=True)
        )
        + ")"
    )


def row_slacks(problem):
    n = len(problem.linear)
    if not n or problem.integers:
        raise ValueError("expected a continuous model")
    return [f"({number(b)} - {linear_form(a, n)})" for a, b in problem.rows]


def infeasible(problem, prices, *, dual_cones=()):
    """Combine nonpositive upper-row prices and dual Lorentz vectors."""
    slacks = row_slacks(problem)
    conditions = [f"0 ≤ {r}" for r in slacks]
    total, proof = "0", "le_refl 0"
    for i, (slack, price) in enumerate(zip(slacks, prices, strict=True)):
        weight = f"(-{number(price)})"
        total = f"({weight} * {slack} + {total})"
        proof = (
            f"add_nonneg (mul_nonneg (by norm_num [scalar]) {hypothesis(i)}) ({proof})"
        )
    for condition, term, positive in cone_terms(problem, dual_cones):
        conditions.append(condition)
        total = f"({term} + {total})"
        proof = f"add_nonneg {positive} ({proof})"
    constraints = " ∧ ".join([*conditions, "True"])
    return f"""
def feasible (x : ℕ → ℝ) : Prop := {constraints}
theorem result : ¬ ∃ x, feasible x := by
  rintro ⟨x, h⟩
  let total (x : ℕ → ℝ) : ℝ := {total}
  have pos : 0 ≤ total x := {proof}
  have id : total x = total (fun _ => 0) := by
    norm_num [total, pairing, scalar, Finset.sum_range_succ]
    ring1
  rw [id] at pos
  norm_num [total, pairing, scalar, Finset.sum_range_succ] at pos
"""


def unbounded(problem, base, direction):
    """Prove every point on the exported ray feasible and its slope negative."""
    if problem.cones:
        raise ValueError("expected linear constraints on a ray")
    slacks = row_slacks(problem)
    constraints = " ∧ ".join([*(f"0 ≤ {r}" for r in slacks), "True"])
    if len(base) != len(problem.linear) or len(direction) != len(problem.linear):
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
def feasible ({"x" if slacks else "_x"} : ℕ → ℝ) : Prop := {constraints}
noncomputable def cost (x : ℕ → ℝ) : ℝ := {objective(problem)}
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
