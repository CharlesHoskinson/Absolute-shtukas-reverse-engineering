import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OrdinaryBarrier

noncomputable def cubic (s : ℝ) := (36*s^3 + 9*s + 1)/2

theorem squareBlock (s : ℝ) :
    4*(cubic s ^ 3 + 1) = 3*(cubic s + 1)*(1+3*s^2)*(12*s^2+1)^2 := by
  unfold cubic
  ring

theorem traceMetric (u v : ℝ) :
    ((u+v)/2)^2 + ((u-v)/2)^2 = (u^2+v^2)/2 := by ring

-- Variables are log sizes. E absorbs all fixed constants.
theorem obstruction {h L r a c g t E : ℝ}
    (ht : 0 ≤ t)
    (height : 9*t ≤ 2*h+E) (size : g ≤ 3*t+E)
    (rad : 2*r ≤ g+a) (triv : r ≤ g) (block : c ≤ 5*t+E)
    (cost : 2*h ≤ 2*L+2*r+max 0 (c-a)+E) :
    t ≤ 2*L+4*E := by
  rcases le_total 0 (c-a) with p|p
  · rw [max_eq_right p] at cost
    linarith
  · rw [max_eq_left p] at cost
    linarith

#print axioms squareBlock
#print axioms traceMetric
#print axioms obstruction
end OrdinaryBarrier
