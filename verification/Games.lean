import Jkopt

-- The two forecasts give lower bounds on the same epigraph variable.
theorem flightMinimax (a z : ℝ) (left : a^2 ≤ z) (right : (a-2)^2 ≤ z) :
    11/10 ≤ z + a^2/10 := by
  have h := add_le_add (mul_le_mul_of_nonneg_left left (show (0:ℝ) ≤ 9/20 by norm_num))
    (mul_le_mul_of_nonneg_left right (show (0:ℝ) ≤ 11/20 by norm_num))
  calc
    (11:ℝ)/10 ≤ 11/10 + 11/10 * (a-1)^2 :=
      le_add_of_nonneg_right (mul_nonneg (by norm_num) (sq_nonneg _))
    _ = (9/20 * a^2 + 11/20 * (a-2)^2) + a^2/10 := by ring
    _ ≤ (9/20 * z + 11/20 * z) + a^2/10 := add_le_add_left h _
    _ = z + a^2/10 := by ring

theorem flightWitness : (1:ℝ)^2 ≤ 1 ∧ ((1:ℝ)-2)^2 ≤ 1 ∧
    (1:ℝ) + 1^2/10 = 11/10 := by norm_num

-- One runner's trace after each move. Safety takes priority over contact.
-- The contact bit is the disjunction over all opposing pieces.
def tagScore (distinct : Bool) : List (Bool × Bool) → ℕ
  | [] => 0
  | (true, _) :: _ => 0
  | (false, true) :: tail => if distinct then 1 else tagScore distinct tail + 1
  | (false, false) :: tail => tagScore distinct tail

theorem tagBound (trace : List (Bool × Bool)) :
    tagScore true trace ≤ 1 ∧ tagScore true trace ≤ tagScore false trace ∧
    tagScore false trace ≤ trace.length := by
  induction trace with
  | nil => simp [tagScore]
  | cons head tail ih =>
    obtain ⟨safe, hit⟩ := head
    cases safe <;> cases hit <;> simp [tagScore] <;> omega

theorem safeSuffix (before tail : List (Bool × Bool)) (hit distinct : Bool) :
    tagScore distinct (before ++ (true, hit) :: tail) = tagScore distinct before := by
  induction before with
  | nil => simp [tagScore]
  | cons head rest ih =>
    obtain ⟨safe, contact⟩ := head
    cases safe <;> cases contact <;> simp [tagScore, ih]

-- A guarantee against every pure response holds against every mixture.
theorem mixedBounds {n : ℕ} (p score : Fin n → ℝ) (lo hi : ℝ)
    (weights : ∀ i, 0 ≤ p i) (unit : ∑ i, p i = 1)
    (lower : ∀ i, lo ≤ score i) (upper : ∀ i, score i ≤ hi) :
    lo ≤ ∑ i, p i * score i ∧ ∑ i, p i * score i ≤ hi := by
  constructor
  · calc
      lo = ∑ i, p i * lo := by rw [← Finset.sum_mul, unit, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (lower i) (weights i)
  · calc
      _ ≤ ∑ i, p i * hi := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (upper i) (weights i)
      _ = hi := by rw [← Finset.sum_mul, unit, one_mul]

-- The two-corridor game has payoff one on a match and zero otherwise.
theorem corridorValue (x : ℝ) :
    (1/2:ℝ) * x + (1 - 1/2) * (1-x) = 1/2 ∧
    x * (1/2:ℝ) + (1-x) * (1-1/2) = 1/2 := by constructor <;> ring

-- Bernstein interpolation of squared chord distances.
theorem chordClearance (aa ab bb limit t : ℝ)
    (start : limit ≤ aa) (middle : limit ≤ ab) (finish : limit ≤ bb)
    (lo : 0 ≤ t) (hi : t ≤ 1) :
    limit ≤ (1-t)^2 * aa + 2*t*(1-t)*ab + t^2*bb := by
  calc
    limit = (1-t)^2 * limit + 2*t*(1-t)*limit + t^2*limit := by ring
    _ ≤ _ := add_le_add (add_le_add
      (mul_le_mul_of_nonneg_left start (sq_nonneg _))
      (mul_le_mul_of_nonneg_left middle
        (mul_nonneg (mul_nonneg (by norm_num) lo) (sub_nonneg.mpr hi))))
      (mul_le_mul_of_nonneg_left finish (sq_nonneg _))

-- The lower response bound is computed down columns and the upper one
-- across rows. The expected payoff lies in the same interval for any sizes.
theorem gameSecurity {n m : ℕ} (a : Fin n → Fin m → ℝ)
    (p : Fin n → ℝ) (q : Fin m → ℝ) (lo hi : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ j, 0 ≤ q j)
    (sp : ∑ i, p i = 1) (sq : ∑ j, q j = 1)
    (lower : ∀ j, lo ≤ ∑ i, p i * a i j)
    (upper : ∀ i, ∑ j, q j * a i j ≤ hi) :
    lo ≤ ∑ i, p i * ∑ j, q j * a i j ∧
    ∑ i, p i * ∑ j, q j * a i j ≤ hi := by
  constructor
  · calc
      lo = ∑ j, q j * lo := by rw [← Finset.sum_mul, sq, one_mul]
      _ ≤ ∑ j, q j * ∑ i, p i * a i j :=
        Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (lower j) (hq j)
      _ = ∑ i, p i * ∑ j, q j * a i j := by
        simp only [Finset.mul_sum]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun i _ =>
          Finset.sum_congr rfl fun j _ => mul_left_comm _ _ _
  · calc
      _ ≤ ∑ i, p i * hi := Finset.sum_le_sum fun i _ =>
        mul_le_mul_of_nonneg_left (upper i) (hp i)
      _ = hi := by rw [← Finset.sum_mul, sp, one_mul]

-- The evader fixes one action. Each pursuer response must have a sampled
-- proxy covering both the interval minimum and the remaining horizon.
theorem hjiResponseBound {n : ℕ} {Response : Type}
    (chord future : Fin n → ℝ) (actualChord actualFuture : Response → ℝ)
    (lower error : ℝ)
    (samples : ∀ i, lower ≤ min (chord i) (future i))
    (near : ∀ u, ∃ i, chord i ≤ actualChord u + error ∧ future i ≤ actualFuture u + error) :
    ∀ u, lower - error ≤ min (actualChord u) (actualFuture u) := by
  intro u
  obtain ⟨i, hchord, hfuture⟩ := near u
  obtain ⟨left, right⟩ := le_min_iff.mp (samples i)
  exact le_min (sub_le_iff_le_add.mpr (left.trans hchord))
    (sub_le_iff_le_add.mpr (right.trans hfuture))

-- The cover includes the outer edge of every cell whose centre lower
-- bound might fall to zero within the cell. Beyond the grid, reach is
-- the capture radius plus an upper bound on relative travel.
theorem hjiGridEscape {n : ℕ} (lower edge : Fin n → ℝ)
    (margin cover reach distance value : ℝ)
    (covers : ∀ i, lower i ≤ margin → edge i ≤ cover)
    (enclosure : (∃ i, distance ≤ edge i ∧ lower i - margin ≤ value) ∨
      (reach < distance ∧ distance - reach ≤ value))
    (outside : cover < distance) : 0 < value := by
  rcases enclosure with ⟨i, cell, sound⟩ | ⟨far, sound⟩
  · have safe : margin < lower i := lt_of_not_ge fun h =>
      (not_le_of_gt outside) (cell.trans (covers i h))
    exact lt_of_lt_of_le (sub_pos.mpr safe) sound
  · exact lt_of_lt_of_le (sub_pos.mpr far) sound
