import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Tactic.Ring

namespace QuinticChart
open Polynomial
variable {K : Type} [Field K]

theorem partitions (p q r : ℕ) (pos : 1 ≤ p) (pq : p ≤ q) (qr : q ≤ r)
    (pair : q+r ≤ 5) (total : 6 ≤ p+q+r) :
    (p=1 ∧ q=1 ∧ r=4) ∨ (p=1 ∧ q=2 ∧ r=3) ∨
    (p=2 ∧ q=2 ∧ r=2) ∨ (p=2 ∧ q=2 ∧ r=3) := by omega

theorem critical (f g : K[X]) (k : K) :
    derivative (f-C k*g)*g-(f-C k*g)*derivative g =
      derivative f*g-f*derivative g := by
  rw [derivative_sub, derivative_mul, derivative_C]
  ring

theorem remainder (d f g a b : K[X]) (k : K)
    (hf : d ∣ f-a) (hg : d ∣ g-b) (h : d ∣ f-C k*g) :
    d ∣ a-C k*b := by
  obtain ⟨s,hs⟩ := hf
  obtain ⟨t,ht⟩ := hg
  obtain ⟨v,hv⟩ := h
  refine ⟨v-s+C k*t, ?_⟩
  calc
    a-C k*b = (f-C k*g)-(f-a)+C k*(g-b) := by ring
    _ = _ := by rw [hs,ht,hv]; ring

theorem determinant (a b c d k : K) (h : a=k*c) (j : b=k*d) :
    a*d-b*c=0 := by rw [h,j]; ring

theorem strictRatio (d r : ℕ) (large : 3 ≤ d) (four : d ≠ 4)
    (order : r ≤ 2) (three : d=3 → r ≤ 1) (five : d=5 → r ≤ 1) :
    3*r ≤ d := by omega

end QuinticChart
