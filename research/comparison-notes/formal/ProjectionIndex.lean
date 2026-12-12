import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ProjectionIndex

theorem determinant (m s M : ℤ) :
    m*s-(s*m-M) = M := by ring

theorem embedding (m s M x y : ℝ) :
    (m+x)*(s*(m+y)-M)-(m+y)*(s*(m+x)-M) = M*(y-x) := by ring

theorem hadamard (a b c d : ℝ) :
    (a*d-b*c)^2 ≤ (a^2+b^2)*(c^2+d^2) := by
  nlinarith [sq_nonneg (a*c+b*d)]

theorem tail (h c y loss : ℝ) (hh : 0 ≤ h) (hc : 0 ≤ c)
    (hy : 1+h ≤ y) (hl : y*loss ≤ c*h) :
    loss ≤ c := by
  by_contra! hn
  nlinarith

#print axioms determinant
#print axioms embedding
#print axioms hadamard
#print axioms tail
end ProjectionIndex
