import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Tactic.Ring

namespace HorizontalDegree
open Polynomial

theorem degree_sum {K : Type*} [Field K] [CharZero K] (x y z : K[X])
    (hx : x.natDegree ≠ 0) (hy : y.natDegree ≠ 0)
    (h : derivative z = x * derivative y) :
    z.natDegree = x.natDegree + y.natDegree := by
  have nx : x ≠ 0 := by
    intro he
    simp [he] at hx
  have hd := congrArg natDegree h
  rw [natDegree_derivative, natDegree_mul nx (derivative_ne_zero.mpr hy),
    natDegree_derivative] at hd
  omega

theorem collision_value {K : Type*} [Field K] (m : ℕ) (t s : K)
    (hs : s = t^m) (h : s^m = 2*t + 2) :
    2*(m:K)*t^(m+1) - (s^(m+1) - 2*((m:K)+1)*s) =
      2*t^m*(((m:K)-1)*t + (m:K)) := by
  rw [pow_succ s, h, hs, pow_succ t]
  ring

theorem stationary {K : Type*} [Field K] [CharZero K] (f g : K[X]) (a : K)
    (h : (derivative f).eval a = (derivative g).eval a)
    (v : (f-g).natDegree ≠ 0) :
    (derivative (f-g)).eval a = 0 ∧ derivative (f-g) ≠ 0 ∧
    (derivative (f-g)).natDegree < (f-g).natDegree := by
  refine ⟨?_, derivative_ne_zero.mpr v, natDegree_derivative_lt v⟩
  rw [map_sub, eval_sub, h, sub_self]

end HorizontalDegree
#print axioms HorizontalDegree.degree_sum
#print axioms HorizontalDegree.collision_value
#print axioms HorizontalDegree.stationary
