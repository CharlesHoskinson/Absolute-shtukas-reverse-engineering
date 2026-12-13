import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

/-! The exponent lemma for the interior Hodge grid. The five coordinates
are the log radical contributions of exact multiplicities 1,2,3,4 and ≥5. -/
namespace GridExponent

structure Blocks where
  one : ℝ
  two : ℝ
  three : ℝ
  four : ℝ
  tail : ℝ

namespace Blocks

def rad (x : Blocks) := x.one + x.two + x.three + x.four + x.tail
def low (x : Blocks) := x.one + 2*x.two + 3*x.three + 4*x.four

def valid (x : Blocks) : Prop :=
  0 ≤ x.one ∧ 0 ≤ x.two ∧ 0 ≤ x.three ∧ 0 ≤ x.four ∧ 0 ≤ x.tail ∧
    x.low + 5*x.tail ≤ 1

def free (x y : Blocks) :=
  max (max (x.one + y.one) (x.two + y.two)) (max (x.three + y.three) (x.four + y.four))

theorem free_bounds (x y : Blocks) :
    x.one + y.one ≤ x.free y ∧ x.two + y.two ≤ x.free y ∧
    x.three + y.three ≤ x.free y ∧ x.four + y.four ≤ x.free y := by
  unfold free
  exact ⟨le_max_of_le_left (le_max_left _ _), le_max_of_le_left (le_max_right _ _),
    le_max_of_le_right (le_max_left _ _), le_max_of_le_right (le_max_right _ _)⟩

def wins (base released cost gain : ℝ) : Prop :=
  base + cost - released ≤ 7/9 ∧ base - gain ≤ 7/9

/-- Free the largest common block, or combine squares with fourth powers. -/
def available (x y z : Blocks) : Prop :=
  let b := x.rad + y.rad
  let s := x.free y
  let e := x.four + y.four
  let m := x.two + y.two + e
  wins b s z.two z.two ∨
  wins b s z.three (2*z.three) ∨
  wins b s z.four (3*z.four) ∨
  wins b s z.tail (1 - z.low - z.tail) ∨
  wins b m z.three (2*z.three - e)

end Blocks
open Blocks

set_option maxHeartbeats 6000000 in
theorem sevenNinths (x y z : Blocks) (hx : x.valid) (hy : y.valid) (hz : z.valid)
    (hxy : x.rad ≤ y.rad) (hyz : y.rad ≤ z.rad) :
    x.rad + y.rad ≤ 7/9 ∨ 3 - x.rad - 2*y.rad - 2*z.rad ≤ 7/9 ∨
    x.available y z ∨ x.available z y ∨ y.available z x := by
  unfold available valid wins rad low at *
  have h₁ := free_bounds x y
  have h₂ := free_bounds x z
  have h₃ := free_bounds y z
  grind -ring (splits := 80)

end GridExponent

#print axioms GridExponent.Blocks.free_bounds
#print axioms GridExponent.sevenNinths
