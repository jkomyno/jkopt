module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring

@[expose] public section

namespace Jkopt

/-- Interchange layouts with an implicit leading bit and reserved all-ones exponent. -/
inductive Format where
  | f16 | bf16 | f32 | f64

def Format.widths : Format → ℕ × ℕ
  | .f16 => (5, 10)
  | .bf16 => (8, 7)
  | .f32 => (8, 23)
  | .f64 => (11, 52)

/-- Exact finite value of a packed word. Reject excess bits, infinities and NaNs.
    The two zeros coincide as real numbers. No host float arithmetic is used. -/
def decode (fmt : Format) (word : ℕ) : Option ℚ :=
  let (e, m) := fmt.widths
  let sign := word / 2^(e+m)
  let exp := word / 2^m % 2^e
  let frac := word % 2^m
  if sign > 1 ∨ exp = 2^e - 1 then none else
    let sig := if exp = 0 then frac else 2^m + frac
    let bias := 2^(e-1) - 1
    let mag := (sig : ℚ) * 2^(max exp 1) / 2^(bias+m)
    some (if sign = 0 then mag else -mag)

/-- Carry the decoding proof with every word in a generated problem. -/
def scalar (fmt : Format) (word : ℕ) (q : ℚ) (_ : decode fmt word = some q) : ℝ := q

/-- The upper bound is attained. Every feasible objective lies above the lower
    bound, even for an infinite feasible set. ε is absolute in objective units. -/
def Certified {X : Type} (feasible : X → Prop) (cost : X → ℝ)
    (point : X) (lower ε : ℝ) : Prop :=
  feasible point ∧ (∀ x, feasible x → lower ≤ cost x) ∧ cost point - lower ≤ ε

/-- A polynomial identity plus nonnegative slacks and squares proves a global
    lower bound. This also handles singular quadratic forms and LPs. -/
theorem certify {X : Type} {feasible : X → Prop} {cost : X → ℝ}
    {point : X} {lower ε : ℝ} (surplus : X → ℝ)
    (primal : feasible point)
    (identity : ∀ x, cost x = lower + surplus x)
    (positive : ∀ x, feasible x → 0 ≤ surplus x)
    (gap : cost point - lower ≤ ε) :
    Certified feasible cost point lower ε := by
  refine ⟨primal, fun x hx => ?_, gap⟩
  rw [identity]
  exact le_add_of_nonneg_right (positive x hx)

theorem errorBound {X : Type} {feasible : X → Prop} {cost : X → ℝ}
    {point : X} {lower ε : ℝ} (h : Certified feasible cost point lower ε)
    (x : X) (hx : feasible x) : cost point - cost x ≤ ε :=
  (sub_le_sub_left (h.2.1 x hx) _).trans h.2.2

/-- Transfer a certificate from a compressed relaxation. The caller must
    establish feasibility in the original model, containment of the original
    feasible set and one-sided cost errors in the two required directions. -/
theorem transfer {X : Type} {original relaxed : X → Prop} {cost approx : X → ℝ}
    {point : X} {lower ε down up : ℝ}
    (h : Certified relaxed approx point lower ε)
    (primal : original point)
    (contains : ∀ x, original x → relaxed x)
    (below : ∀ x, original x → approx x - down ≤ cost x)
    (above : cost point ≤ approx point + up) :
    Certified original cost point (lower - down) (ε + up + down) := by
  refine ⟨primal, fun x hx => ?_, ?_⟩
  · exact (sub_le_sub_right (h.2.1 x (contains x hx)) down).trans (below x hx)
  · calc
      _ ≤ approx point + up - (lower - down) := sub_le_sub_right above _
      _ = approx point - lower + up + down := by ring
      _ ≤ _ := add_le_add_left (add_le_add_left h.2.2 up) down

end Jkopt
