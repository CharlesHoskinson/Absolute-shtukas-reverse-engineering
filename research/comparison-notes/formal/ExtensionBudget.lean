import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ExtensionBudget

theorem balanced (X Y b T : ℝ) (hb : b^2 ≤ T^2) :
    X^2 + T^2 * Y^2 ≤ 2*(X^2 - b*X*Y + T^2*Y^2) := by
  nlinarith [sq_nonneg (X-b*Y), mul_le_mul_of_nonneg_right hb (sq_nonneg Y)]

theorem lower (P a c b T : ℝ) (hb : b^2 ≤ T^2)
    (ha : 1 ≤ a^2) (hc : 1 ≤ c^2) :
    min (P^2) (T^2) ≤ (P*a)^2 - b*(P*a)*c + T^2*c^2 := by
  have h := balanced (P*a) c b T hb
  have ha' : P^2 ≤ (P*a)^2 := by
    rw [mul_pow]
    exact le_mul_of_one_le_right (sq_nonneg P) ha
  have hc' : T^2 ≤ T^2*c^2 := le_mul_of_one_le_right (sq_nonneg T) hc
  linarith [min_le_left (P^2) (T^2), min_le_right (P^2) (T^2)]

theorem normForm (P a c b T : ℝ) :
    (2*P*a-b*c)^2+(4*T^2-b^2)*c^2 =
    4*((P*a)^2-b*(P*a)*c+T^2*c^2) := by ring

theorem smallDisc (g L h delta eps n C : ℝ)
    (hn : 0 < n) (hd : delta ≤ 2*h) (hh : 0 ≤ h)
    (budget : 2 ≤ n*eps) (base : g ≤ eps*h/2+C)
    (bound : 2*n*(L-g) ≤ delta) : L ≤ eps*h+C := by
  have h1 := mul_le_mul_of_nonneg_right budget hh
  have h2 := mul_le_mul_of_nonneg_left base hn.le
  apply le_of_mul_le_mul_left _ hn
  linarith

#print axioms balanced
#print axioms lower
#print axioms normForm
#print axioms smallDisc
end ExtensionBudget
