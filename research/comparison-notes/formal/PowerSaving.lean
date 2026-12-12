import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace PowerSaving

/-- Scalar elimination with an explicit common additive slack. -/
theorem eliminate (H A q t R M δ x E : ℝ)
    (hp : q ≤ t + E) (hpairs : q ≤ R - M + E)
    (hm : R ≤ 3*M) (ha : R+δ ≤ A)
    (hx : x ≤ R+M+2*δ-2*q+E)
    (hb : 6*t-33*x ≤ 3*H-R) :
    105*q ≤ 3*H+65*R+66*δ+72*E ∧
    213*q ≤ 6*H+132*A+147*E := by
  constructor <;> linarith

theorem saving (L W α : ℝ) (h : 3 < (2*L/3+1)*α) :
    3+2*W*α < (L+3*W+3/2)*(2*α/3) := by
  linarith

theorem diagonal (r x b c M : ℝ) (hr : r ≤ M) (hc : c ≤ M) :
    r-x+b+max (r+c) (2*c) ≤ r+b+c+M-x := by
  rcases le_total (r+c) (2*c) with h|h
  · rw [max_eq_right h]; linarith
  · rw [max_eq_left h]; linarith

end PowerSaving
#print axioms PowerSaving.eliminate
#print axioms PowerSaving.saving
#print axioms PowerSaving.diagonal
