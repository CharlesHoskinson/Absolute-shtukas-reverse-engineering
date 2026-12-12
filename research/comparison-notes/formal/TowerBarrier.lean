import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.Order.Ring.Abs

namespace TowerBarrier
variable {R : Type*} [CommRing R]

def pair (x : R) : ℕ → R × R
| 0 => (0,1)
| n+1 => let a := pair x n
         (a.2,x*a.2-a.1)

def c (x : R) (n : ℕ) := 2*(pair x n).2-x*(pair x n).1

theorem pell (x : R) (n : ℕ) :
    c x n ^ 2 + (4-x^2)*(pair x n).1^2 = 4 := by
  induction n with
  | zero => simp [c, pair]; ring
  | succ n ih =>
    unfold c at *
    simp only [pair]
    calc
      _ = (2*(pair x n).2-x*(pair x n).1)^2 +
          (4-x^2)*(pair x n).1^2 := by ring
      _ = 4 := ih

theorem incompatible (x : R) (n : ℕ) (h : (4:R) ≠ 0)
    (a : c x n = 0) (b : (pair x n).1 = 0) : False := by
  have t := pell x n
  rw [a,b] at t
  exact h (by simpa using t.symm)

theorem gap {x : ℝ} (a : 0 < x) (b : x < 2) : |x-1| < 1 := by
  rw [abs_lt]
  constructor <;> linarith

#print axioms pell
#print axioms incompatible
#print axioms gap
end TowerBarrier

namespace TowerBarrier

theorem sumBound {m j h a D : ℝ}
    (hj : 0 ≤ j) (hj' : j ≤ m) (ha : 0 ≤ a) (ha' : a ≤ 2*m*h)
    (est : D ≤ 4*j*a) (small : 16*m^2*h < 1) : D < 1 := by
  calc
    D ≤ 4*j*a := est
    _ ≤ 4*m*a := by nlinarith
    _ ≤ 4*m*(2*m*h) := by
      have hm := hj.trans hj'
      nlinarith [mul_le_mul_of_nonneg_left ha' hm]
    _ < 1 := by linarith

#print axioms sumBound
end TowerBarrier
