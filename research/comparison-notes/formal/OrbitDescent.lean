import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OrbitDescent

theorem invariant (f n m : ℤ) :
    (f*m-n)^2-f*((f-1)*m-n)*((f*m-n)-((f-1)*m-n)) = n^2-f*m*(n-m) := by
  ring

theorem descent (f n m : ℤ) (hf : 4 ≤ f) (hn : 2*m ≤ n)
    (hi : n < (f-1)*m) (hp : f*m*(n-m) < n^2) :
    0 < (f-1)*m-n ∧ (f-1)*m-n < m ∧ 2*((f-1)*m-n) ≤ f*m-n := by
  have b : (f-2)*m < n := by
    by_contra! h
    have u := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hn) (sub_nonpos.mpr h)
    have v := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hf) (sq_nonneg m)
    linarith [show n^2-f*m*(n-m) = (n-2*m)*(n-(f-2)*m)+(4-f)*m^2 by ring]
  constructor
  · exact sub_pos.mpr hi
  constructor <;> linarith

theorem support (f x y : ℤ) (hf : 4 ≤ f) (h : 2*y ≤ x) (k : 0 ≤ y) :
    2*(x-y) ≤ (f-1)*x-f*y ∧ 0 ≤ x-y := by
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr hf) (show 0 ≤ x-y by omega)]
  · omega

theorem transfer (f a h d t : ℤ) :
    a*(d-t)-h*(f*(d-t)-d) = (f*h-a)*t-((f-1)*h-a)*d := by
  ring

end OrbitDescent
#print axioms OrbitDescent.invariant
#print axioms OrbitDescent.descent
#print axioms OrbitDescent.support
#print axioms OrbitDescent.transfer
