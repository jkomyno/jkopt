module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.Order.BigOperators.Ring.Finset
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring

@[expose] public section

namespace Jkopt

/-- A real-valued solver column restricted to the integers. -/
def Integral (x : ℝ) : Prop := ∃ z : ℤ, x = z

/-- Both children together cover every integer value. The directions are
    nonnegative slacks so a leaf can reuse the same price check as an LP. -/
theorem splitBound {x value lower : ℝ} (k : ℤ) (h : Integral x)
    (left : 0 ≤ (k:ℝ) - x → lower ≤ value)
    (right : 0 ≤ x - ((k:ℝ) + 1) → lower ≤ value) : lower ≤ value := by
  obtain ⟨z, rfl⟩ := h
  by_cases le : z ≤ k
  · exact left (sub_nonneg.mpr (Int.cast_le.mpr le))
  · apply right
    rw [sub_nonneg, ← Int.cast_one (R := ℝ), ← Int.cast_add, Int.cast_le]
    omega

/-- A nonnegative linear combination of feasible slacks cannot equal -1. -/
theorem impossible {s : ℝ} (identity : (-1:ℝ) = s) (positive : 0 ≤ s) : False := by
  rw [← identity] at positive
  norm_num at positive


/-- A feasible ray with negative slope beats every proposed lower bound. -/
theorem unboundedRay {X : Type} {feasible : X → Prop} {cost : X → ℝ}
    (path : ℝ → X) (slope : ℝ)
    (valid : ∀ t, 0 ≤ t → feasible (path t))
    (linear : ∀ t, cost (path t) = cost (path 0) + t * slope)
    (improves : slope < 0) :
    ∀ bound : ℝ, ∃ x, feasible x ∧ cost x < bound := by
  intro bound
  let offset := cost (path 0) - bound
  let step := max 0 offset + 1
  have larger : offset < step := lt_of_le_of_lt (le_max_right _ _) (lt_add_one _)
  have positive : 0 < step := add_pos_of_nonneg_of_pos (le_max_left _ _) zero_lt_one
  have down := neg_pos.mpr improves
  refine ⟨_, valid (step / -slope) (div_pos positive down).le, ?_⟩
  rw [linear, ← neg_neg slope, mul_neg, neg_neg (-slope), div_mul_cancel₀ _ down.ne', ← sub_eq_add_neg]
  exact sub_lt_comm.mp larger

/-- Lorentz membership without a floating-point norm or square root. -/
def Lorentz (n : ℕ) (t : ℝ) (v : ℕ → ℝ) : Prop :=
  0 ≤ t ∧ ∑ i ∈ Finset.range n, (v i)^2 ≤ t^2

def pairing (n : ℕ) (t : ℝ) (v : ℕ → ℝ) (s : ℝ) (w : ℕ → ℝ) : ℝ :=
  t*s + ∑ i ∈ Finset.range n, v i * w i

/-- A primal affine cone block paired with a dual Lorentz vector contributes
    a nonnegative term to the lower-bound identity in any dimension. -/
theorem coneNonneg {n : ℕ} {t s : ℝ} {v w : ℕ → ℝ}
    (h : Lorentz n t v) (g : Lorentz n s w) : 0 ≤ pairing n t v s w := by
  have cs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.range n) v w
  have le := cs.trans (mul_le_mul h.2 g.2
    (Finset.sum_nonneg fun i _ => sq_nonneg (w i)) (sq_nonneg t))
  rw [← mul_pow] at le
  unfold pairing
  rw [add_comm, ← neg_le_iff_add_nonneg]
  exact (abs_le_of_sq_le_sq' le (mul_nonneg h.1 g.1)).1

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

/-- Features can be coordinates, constants or products such as xᵢ xⱼ.
    The finite index set may list only the nonzero terms of a sparse model. -/
noncomputable def weighted {ι X : Type} (terms : Finset ι)
    (c : ι → ℝ) (feature : X → ι → ℝ) (x : X) : ℝ :=
  ∑ i ∈ terms, c i * feature x i

noncomputable def compressionError {ι : Type} (terms : Finset ι)
    (original compressed radius : ι → ℝ) : ℝ :=
  ∑ i ∈ terms, |original i - compressed i| * radius i

theorem weightedError {ι X : Type} {terms : Finset ι}
    (a b : ι → ℝ) {radius : ι → ℝ} {feature : X → ι → ℝ} {x : X}
    (bounds : ∀ i ∈ terms, |feature x i| ≤ radius i) :
    |weighted terms a feature x - weighted terms b feature x| ≤
      compressionError terms a b radius := by
  unfold weighted compressionError
  rw [← Finset.sum_sub_distrib]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [← sub_mul, abs_mul]
  exact mul_le_mul_of_nonneg_left (bounds i hi) (abs_nonneg _)

/-- An outward shift by the weighted coefficient errors preserves every
    original feasible point of a less-than-or-equal row. -/
theorem relaxRow {ι X : Type} {terms : Finset ι}
    {a : ι → ℝ} (b : ι → ℝ) {radius : ι → ℝ} {feature : X → ι → ℝ}
    {x : X} {rhs : ℝ}
    (bounds : ∀ i ∈ terms, |feature x i| ≤ radius i)
    (row : weighted terms a feature x ≤ rhs) :
    weighted terms b feature x ≤ rhs + compressionError terms a b radius := by
  have h := (abs_sub_le_iff.mp (weightedError a b bounds)).2
  exact (sub_le_iff_le_add'.mp h).trans (add_le_add_left row _)

/-- Bound coefficient changes on all feasible points, but charge only
    the actual signed cost difference at the candidate. -/
theorem transferWeighted {ι X : Type} {terms : Finset ι} {original relaxed : X → Prop}
    (a : ι → ℝ) {b radius : ι → ℝ} {feature : X → ι → ℝ}
    {point : X} {lower ε : ℝ}
    (h : Certified relaxed (weighted terms b feature) point lower ε)
    (primal : original point)
    (contains : ∀ x, original x → relaxed x)
    (bounds : ∀ x, original x → ∀ i ∈ terms, |feature x i| ≤ radius i) :
    Certified original (weighted terms a feature) point
      (lower - compressionError terms a b radius)
      (ε + (weighted terms a feature point - weighted terms b feature point)
        + compressionError terms a b radius) := by
  apply transfer h primal contains
  · intro x hx
    exact sub_le_comm.mp (abs_sub_le_iff.mp (weightedError a b (bounds x hx))).2
  · rw [add_sub_cancel]

/-- Separate input compression from product rounding. The obligations can
    use observed words and absolute error, including underflow to zero. -/
theorem productError {a x b y p castError mulError : ℝ}
    (cast : |a * x - b * y| ≤ castError)
    (mul : |b * y - p| ≤ mulError) :
    |a * x - p| ≤ castError + mulError :=
  (abs_sub_le _ _ _).trans (add_le_add cast mul)

/-- Combine two independently bounded subtrees with a checked addition.
    The shape and order of the reduction are unrestricted. -/
theorem reductionError {a b l r out el er localError : ℝ}
    (left : |a - l| ≤ el) (right : |b - r| ≤ er)
    (step : |l + r - out| ≤ localError) :
    |a + b - out| ≤ el + er + localError := by
  apply (abs_sub_le _ (l + r) _).trans
  apply add_le_add _ step
  rw [show a + b - (l + r) = (a - l) + (b - r) by ring]
  exact (abs_add_le _ _).trans (add_le_add left right)

/-- Safe decisions for an upper inequality. If neither premise holds,
    the numerical estimate alone leaves feasibility undecided. -/
theorem rowDecision {ideal observed radius : ℝ}
    (bound : |ideal - observed| ≤ radius) (rhs : ℝ) :
    (observed + radius ≤ rhs → ideal ≤ rhs) ∧
    (rhs < observed - radius → rhs < ideal) := by
  have h := abs_sub_le_iff.mp bound
  exact ⟨fun ok => (sub_le_iff_le_add'.mp h.1).trans ok,
    fun bad => bad.trans_le (sub_le_comm.mp h.2)⟩

private def signed (s : ℕ) (v : ℚ) := if s = 0 then v else -v

/-- Normalize a nonzero significand by shifting it left. At most k shifts
    remain and the exponent has enough headroom to stay normal throughout. -/
private theorem normalize (fmt : Format) (a p : ℕ) (widths : fmt.widths = (a, p))
    (s : ℕ) (hs : s ≤ 1) (k e m : ℕ) (he : k < e) (he' : e < 2^a - 1)
    (hm : 2^p ≤ m * 2^k) (hm' : m < 2^p * 2) :
    ∃ w, decode fmt w = some (signed s (m * (2:ℚ)^e / 2^(2^(a-1)-1+p))) := by
  induction k generalizing e m with
  | zero | succ k ih =>
    by_cases h : 2^p ≤ m
    · let w := 2^p * (2^a * s + e) + (m - 2^p)
      have hfrac : m - 2^p < 2^p := by omega
      have hexp : e < 2^a := by omega
      have high : w / 2^p = 2^a * s + e := by
        unfold w
        rw [Nat.mul_add_div (Nat.two_pow_pos p),
            Nat.div_eq_of_lt hfrac, Nat.add_zero]
      have sign : w / 2^(a+p) = s := by
        rw [Nat.add_comm, pow_add, ← Nat.div_div_eq_div_mul, high,
            Nat.mul_add_div (Nat.two_pow_pos a), Nat.div_eq_of_lt hexp, Nat.add_zero]
      have exp : w / 2^p % 2^a = e := by
        rw [high, Nat.mul_add_mod, Nat.mod_eq_of_lt hexp]
      have frac : w % 2^p = m - 2^p := by
        unfold w
        rw [Nat.mul_add_mod, Nat.mod_eq_of_lt hfrac]
      have hi : ¬ s > 1 := by omega
      have he0 : e ≠ 0 := by omega
      refine ⟨w, ?_⟩
      simp only [decode, widths, sign, exp, frac, hi, ne_of_lt he',
        or_self, ite_false, he0, Nat.add_sub_of_le h, max_eq_left (show e ≥ 1 by omega)]
      rfl
    · first
      | simp only [pow_zero, mul_one] at hm; exact False.elim (h hm)
      | have shifted : 2^p ≤ (m * 2) * 2^k := by rw [pow_succ' 2 k, ← mul_assoc] at hm; exact hm
        obtain ⟨w, hw⟩ := ih (e-1) (m*2) (by omega) (by omega) shifted (by omega)
        refine ⟨w, hw.trans ?_⟩
        rw [Nat.cast_mul, Nat.cast_ofNat, mul_assoc, ← pow_succ', Nat.sub_add_cancel (by omega : 1 ≤ e)]

/-- Every finite binary16 value, including each subnormal, has an exact
    binary32 representation. This is a format theorem, independent of hardware. -/
theorem widenHalf (word : ℕ) (q : ℚ) (h : decode .f16 word = some q) :
    ∃ w, decode .f32 w = some q := by
  let s := word / 2^15
  let e := word / 2^10 % 2^5
  let m := if e = 0 then word % 2^10 else 2^10 + word % 2^10
  change (if s > 1 ∨ e = 31 then none else
    some (signed s (m * (2:ℚ)^(max e 1) / 2^25))) = some q at h
  split at h
  · contradiction
  rename_i finite
  have he : e < 32 := Nat.mod_lt _ (by decide)
  have hm : m < 2^11 := by
    have := Nat.mod_lt word (by decide : 0 < 2^10)
    unfold m
    split <;> omega
  rw [← Option.some.inj h]
  by_cases zero : m = 0
  · refine ⟨0, ?_⟩
    simp [zero, signed]
    decide +kernel
  have eq : (m : ℚ) * 2^(max e 1) / 2^25 = m * 2^(max e 1 + 125) / 2^150 := by
    rw [pow_add, ← mul_assoc, show 150 = 25+125 by rfl, pow_add (2:ℚ) 25,
        mul_div_mul_right _ _ (pow_ne_zero 125 (by decide : (2:ℚ) ≠ 0))]
  rw [eq]
  exact normalize .f32 8 23 rfl s (by omega) 23 _ _ (by omega) (by omega) (by omega) (by omega)

/-- Every finite binary32 value, including each subnormal, has an exact
    binary64 representation. This is a format theorem, independent of hardware. -/
theorem widenSingle (word : ℕ) (q : ℚ) (h : decode .f32 word = some q) :
    ∃ w, decode .f64 w = some q := by
  let s := word / 2^31
  let e := word / 2^23 % 2^8
  let m := if e = 0 then word % 2^23 else 2^23 + word % 2^23
  change (if s > 1 ∨ e = 255 then none else
    some (signed s (m * (2:ℚ)^(max e 1) / 2^150))) = some q at h
  split at h
  · contradiction
  rename_i finite
  have he : e < 256 := Nat.mod_lt _ (by decide)
  have hm : m < 2^24 := by
    have := Nat.mod_lt word (by decide : 0 < 2^23)
    unfold m
    split <;> omega
  rw [← Option.some.inj h]
  by_cases zero : m = 0
  · refine ⟨0, ?_⟩
    simp [zero, signed]
    decide +kernel
  have eq : (m : ℚ) * 2^(max e 1) / 2^150 = m * 2^(max e 1 + 925) / 2^1075 := by
    rw [pow_add, ← mul_assoc, show 1075 = 150+925 by rfl, pow_add (2:ℚ) 150,
        mul_div_mul_right _ _ (pow_ne_zero 925 (by decide : (2:ℚ) ≠ 0))]
  rw [eq]
  exact normalize .f64 11 52 rfl s (by omega) 52 _ _ (by omega) (by omega) (by omega) (by omega)

/-- Padding a bfloat16 payload with sixteen low bits of zero is exact,
    including agreement on which words are rejected. -/
theorem widenBfloat (w : ℕ) : decode .f32 (w * 65536) = decode .bf16 w := by
  have sign : w * 65536 / 2^31 = w / 2^15 := by omega
  have exp : w * 65536 / 2^23 = w / 2^7 := by omega
  have frac : w * 65536 % 2^23 = w % 2^7 * 65536 := by omega
  have sig (x : ℕ) : 2^23 + x * 65536 = (2^7 + x) * 65536 := by omega
  have scale (x e : ℕ) :
      ((x * 65536 : ℕ) : ℚ) * 2^e / 2^150 = (x : ℚ) * 2^e / 2^134 := by
    rw [Nat.cast_mul, mul_right_comm, show 150 = 134+16 by rfl, pow_add (2:ℚ) 134,
        show ((65536 : ℕ) : ℚ) = 2^16 by norm_num,
        mul_div_mul_right _ _ (pow_ne_zero 16 (by decide : (2:ℚ) ≠ 0))]
  simp only [decode, Format.widths, show 8 + 23 = 31 by rfl, show 8 + 7 = 15 by rfl,
    sign, exp, frac, sig, show 2^(8-1)-1+23 = 150 by rfl,
    show 2^(8-1)-1+7 = 134 by rfl]
  by_cases h : w / 2^7 % 2^8 = 0 <;> simp only [h, ite_true, ite_false, scale]

/-- Any finite supported storage word has an equal binary64 value. This
    preserves real values, so the two signed zeros may map to the same word. -/
theorem widenToDouble (fmt : Format) (word : ℕ) (q : ℚ) (h : decode fmt word = some q) :
    ∃ w, decode .f64 w = some q := by
  cases fmt with
  | f16 =>
    obtain ⟨w, hw⟩ := widenHalf word q h
    exact widenSingle w q hw
  | bf16 => exact widenSingle _ q ((widenBfloat word).trans h)
  | f32 => exact widenSingle word q h
  | f64 => exact ⟨word, h⟩

end Jkopt
