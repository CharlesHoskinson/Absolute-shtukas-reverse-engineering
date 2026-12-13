import Mathlib.LinearAlgebra.Matrix.Diagonal
import Mathlib.Tactic.Ring

namespace FourierCorner
open Matrix

theorem isolate {ι : Type*} [Fintype ι] [DecidableEq ι] {K : Type*} [Field K]
    (A B L R P : Matrix ι ι K) (h : B * A = 1) :
    B * ((A * L * B) * P * (A * R * B)) * A = L * (B * P * A) * R := by
  simp only [← Matrix.mul_assoc, h, Matrix.one_mul]
  rw [Matrix.mul_assoc _ B A, h, Matrix.mul_one]

theorem ratio {ι : Type*} [Fintype ι] [DecidableEq ι] {K : Type*} [Field K]
    (E : Matrix ι ι K) (l r : ι → K) (i j : ι) (a c : K)
    (hs : E i j = E j i) (hn : E j i ≠ 0) (hc : c ≠ 0)
    (li : l i = a) (lj : l j = 1) (ri : r i = 1) (rj : r j = a) :
    (c • (diagonal l * E * diagonal r)) i j /
    (c • (diagonal l * E * diagonal r)) j i = a^2 := by
  simp only [Matrix.smul_apply, smul_eq_mul, Matrix.mul_diagonal, Matrix.diagonal_mul,
    hs, li, lj, ri, rj, one_mul, mul_one]
  apply (div_eq_iff (mul_ne_zero hc hn)).2
  ring

end FourierCorner
#print axioms FourierCorner.isolate
#print axioms FourierCorner.ratio
