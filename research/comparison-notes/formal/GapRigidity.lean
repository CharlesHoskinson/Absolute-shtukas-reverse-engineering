import Mathlib.Algebra.Polynomial.Div
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace GapRigidity
open Polynomial

theorem jacobian {K : Type*} [CommRing K] (a b c u v i j w : K)
    (ha : (a+b)*b*i = (a+b-c)*w)
    (hb : (a+b)*a*j = -c*w) :
    (a+b)*a*b*(i*v-j*u) = w*((a+b-c)*a*v+c*b*u) := by
  linear_combination a*v*ha - b*u*hb

theorem pole {K : Type*} [CommRing K] (a b c u v : K) :
    (a+b-c)*a*v+c*b*u = (a+b)*(a*v+c*u)-c*a*(u+v) := by
  ring

theorem rigid {K : Type*} [Field K] (l j w n : K[X]) (hl : l ≠ 0)
    (he : l * j = w * n) (hn : l ∣ n) (hd : j.natDegree < w.natDegree) :
    j = 0 := by
  obtain ⟨q, rfl⟩ := hn
  rw [mul_left_comm w l] at he
  have h : w ∣ j := ⟨q, mul_left_cancel₀ hl he⟩
  by_contra hj
  exact hd.not_ge (natDegree_le_of_dvd h hj)

end GapRigidity

#print axioms GapRigidity.jacobian
#print axioms GapRigidity.pole
#print axioms GapRigidity.rigid
