import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace MinimalLayer

theorem coefficient {ι : Type} (s : Finset ι) (v : ι → ℂ)
    (B : ℝ) (m : ℕ) (h : ∀ i ∈ s, ‖v i‖ ≤ B) :
    ‖(∑ i ∈ s, v i) / (m : ℂ)‖ ≤ (s.card : ℝ)*B/m := by
  rw [norm_div, Complex.norm_natCast]
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  exact (norm_sum_le _ _).trans ((Finset.sum_le_sum h).trans_eq (by simp))

theorem marked (e d : ℤ) (hd : e-1 ≤ d) :
    -1 ≤ d-e := by linarith

theorem transfer (e d a : ℤ) (hd : e-1 ≤ d)
    (ha : 0 ≤ a) (f : ℤ) (hf : f = 0 ∨ f = 1)
    (cover : f = 0 → 1 ≤ a) :
    -f ≤ a+d-e := by
  rcases hf with h|h
  · have := cover h
    linarith
  · linarith

theorem rigidity (n ram marked missing : ℤ) (hr : ram ≤ 2*n-2)
    (hm : marked ≤ 3) (count : missing+marked=3*n-ram)
    (space : missing ≤ n-1) :
    ram = 2*n-2 ∧ marked = 3 ∧ missing = n-1 := by
  constructor
  · linarith
  constructor <;> linarith

theorem logistic (x y : ℤ) :
    y^2-4*x*(y-x)=(y-2*x)^2 := by ring

#print axioms coefficient
#print axioms marked
#print axioms transfer
#print axioms rigidity
#print axioms logistic
end MinimalLayer
