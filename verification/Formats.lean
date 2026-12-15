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
