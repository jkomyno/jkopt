import Jkopt

open Jkopt

-- First subnormal, last subnormal and first normal meet at the same spacing.
theorem halfBoundary :
    decode .f16 1 = some (1/2^24) ∧
    decode .f16 0x03ff = some (1023/2^24) ∧
    decode .f16 0x0400 = some (1/2^14) ∧
    decode .f16 0xfbff = some (-65504) ∧
    decode .f16 0x7c00 = none ∧ decode .f16 0x7e00 = none ∧
    decode .f16 0x10000 = none := by decide +kernel

theorem bfloatBoundary :
    decode .bf16 1 = some (1/2^133) ∧
    decode .bf16 0x007f = some (127/2^133) ∧
    decode .bf16 0x0080 = some (1/2^126) ∧
    decode .bf16 0x7f7f = some (255*2^120) ∧
    decode .bf16 0xff80 = none ∧ decode .bf16 0x7fc1 = none := by decide +kernel

theorem singleBoundary :
    decode .f32 1 = some (1/2^149) ∧
    decode .f32 0x007fffff = some ((2^23-1)/2^149) ∧
    decode .f32 0x00800000 = some (1/2^126) ∧
    decode .f32 0x7f7fffff = some ((2^24-1)*2^104) ∧
    decode .f32 0x7f800000 = none ∧ decode .f32 0x7fffffff = none ∧
    decode .f32 0x80000000 = some 0 := by decide +kernel

theorem doubleBoundary :
    decode .f64 1 = some (1/2^1074) ∧
    decode .f64 0x000fffffffffffff = some ((2^52-1)/2^1074) ∧
    decode .f64 0x0010000000000000 = some (1/2^1022) ∧
    decode .f64 0x7fefffffffffffff = some ((2^53-1)*2^971) ∧
    decode .f64 0xfff0000000000000 = none ∧ decode .f64 0x7ff8000000000000 = none ∧
    decode .f64 0x8000000000000000 = some 0 := by decide +kernel

-- A coefficient can disappear on narrowing even though the point is unchanged.
theorem narrowingLoss :
    decode .f64 0x4170000010000000 = some 16777217 ∧
    decode .f32 0x4b800000 = some 16777216 := by decide +kernel

-- A rounded coefficient cancels another one. At x = 1 the compressed
-- objective attains its minimum, yet the original objective misses by one.
private def box (x : ℝ) := 0 ≤ x ∧ x ≤ 1
private def original (x : ℝ) :=
  (scalar .f64 0x4170000010000000 16777217 narrowingLoss.1 - 16777216) * x
private def rounded (x : ℝ) :=
  (scalar .f32 0x4b800000 16777216 narrowingLoss.2 - 16777216) * x

theorem compressionGap :
    Certified box original 1 0 1 ∧ ¬ Certified box original 1 0 0 := by
  have h : Certified box rounded 1 0 0 := by
    norm_num [Certified, box, rounded, scalar]
  have bounds := transfer (original := box) (cost := original) (down := 0) (up := 1)
    h h.1 (fun _ hx => hx)
    (fun x hx => by norm_num [rounded, original, scalar]; exact hx.1)
    (by norm_num [rounded, original, scalar])
  constructor
  · simpa using bounds
  · intro wrong
    have := wrong.2.2
    norm_num [original, scalar] at this

-- The least binary16 subnormal is 2^-24. This smaller binary32 coefficient
-- can be lost entirely. The compressed LP picks zero on the unit interval.
theorem smallCoefficient :
    decode .f32 0xb2800000 = some (-1/2^26) ∧ decode .f16 0x8000 = some 0 := by
  decide +kernel

private noncomputable def sourceWeight (_ : ℕ) : ℝ :=
  scalar .f32 0xb2800000 (-1/2^26) smallCoefficient.1

private noncomputable def storedWeight (_ : ℕ) : ℝ :=
  scalar .f16 0x8000 0 smallCoefficient.2

private def coordinate (x : ℝ) (_ : ℕ) := x

theorem smallCoefficientGap :
    Certified box (weighted {0} sourceWeight coordinate) 0 (-1/2^26) (1/2^26) ∧
    weighted {0} sourceWeight coordinate 1 = -1/2^26 := by
  have h : Certified box (weighted {0} storedWeight coordinate) 0 0 0 := by
    norm_num [Certified, box, weighted, storedWeight, scalar]
  have bounds (x : ℝ) (hx : box x) : |x| ≤ 1 := by
    rw [abs_of_nonneg hx.1]
    exact hx.2
  have h' := transferWeighted (original := box) (radius := fun _ => 1)
    sourceWeight h h.1 (fun _ hx => hx) (fun x hx _ _ => bounds x hx)
  constructor
  · norm_num [weighted, compressionError, sourceWeight, storedWeight, scalar, coordinate] at h' ⊢
    exact h'
  · norm_num [weighted, sourceWeight, scalar, coordinate]

-- Keeping the original right side would reject a feasible point.
theorem compressedRowLoss :
    ¬ weighted {0} storedWeight coordinate 1 ≤ -1/2^26 ∧
    weighted {0} storedWeight coordinate 1 ≤ -1/2^26 +
      compressionError {0} sourceWeight storedWeight (fun _ => 1) := by
  constructor
  · norm_num [weighted, storedWeight, scalar]
  · apply relaxRow
    · norm_num [coordinate]
    · exact le_of_eq smallCoefficientGap.2
