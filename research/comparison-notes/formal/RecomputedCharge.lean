import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace RecomputedCharge

theorem normIdentity (b T p : ℤ) :
    (8*p^2-b)^2 + (4*T^2-b^2) = 4*(T^2-4*b*p^2+16*p^4) := by ring

theorem dyadic (a b t : ℤ) (ha : a^2 = -b*a-t^2) :
    (a+1)^2 - a = (1-b)*a + (1-t^2) := by linarith

theorem loss : (3:ℝ)*(1/6+1/20+(1/4-(1/4)^2/2+(1/4)^3/3)/2) < 1 := by
  norm_num

theorem sieveError : (1:ℝ)/32 + 3/100 + 18/100 < 1/2 := by norm_num

theorem rationalCase (k j z : ℕ) (low : k ≤ j+z) (high : j+1 ≤ k) :
    1 ≤ z := by omega

theorem complexCase (k p a j z s c : ℝ) (hk : 0 < k)
    (hn : a ≤ j+z+k*p) (hj : j = 2*k*c) (hz : z ≤ 2*k*s) :
    (a-k*p)/(2*k) ≤ c+s := by
  apply (div_le_iff₀ (by linarith : 0 < 2*k)).mpr
  linarith

#print axioms normIdentity
#print axioms dyadic
#print axioms loss
#print axioms sieveError
#print axioms rationalCase
#print axioms complexCase
end RecomputedCharge
