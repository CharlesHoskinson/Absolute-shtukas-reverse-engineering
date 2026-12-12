import Mathlib.Tactic.Linarith
import Mathlib.Basic.Real.Basic

namespace TraceVisibility

/-- If doubling has not crossed e, update the complementary valuation. -/
theorem nextVal {a e q : ℕ} (h : 2 * (q * a) ≤ e) :
    2 * (e - q * a) - e = e - 2 * (q * a) := by omega

theorem crossing {a e q : ℕ} (h : q * a ≤ e) :
    2 * (e - q * a) < e ↔ e < 2 * (q * a) := by omega

/-- Each first crossing receives at least this fraction of its input. -/
theorem weight {a e q w : ℝ} (hq : 0 < q) (ha : q * a ≤ e)
    (hw : 1 ≤ 2 * q * w) (he : 0 ≤ e) : a ≤ 2 * e * w := by
  apply le_of_mul_le_mul_left _ hq
  nlinarith [mul_le_mul_of_nonneg_left hw he]

/-- A weighted average of the dyadic losses, with a free tangent parameter. -/
theorem tangent {x y b t : ℝ} (h : x^2 ≤ 4*y + b^2) :
    2*t*x ≤ 4*y + b^2 + t^2 := by
  nlinarith [sq_nonneg (x-t)]
end TraceVisibility
#print axioms TraceVisibility.nextVal
#print axioms TraceVisibility.crossing
#print axioms TraceVisibility.weight
#print axioms TraceVisibility.tangent
