import DyadicWindow
import Formula

namespace DyadicWindow
open Finset

Theorem read_drop. For all i : Nat,
  ⟬0 ≤ weight (i+1) ∧ weight (i+1) ≤ weight i⟭ is true.
Proof. By [exact @«drop»].

Theorem read_window. ⟬∀ (d : ℕ → ℝ) (R : ℝ) (j : ℕ),
  (∀ n ≤ j, ∑ i ∈ range n, d i ≤ n*R) →
  ∑ i ∈ range j, weight i * d i ≤ R * cap j⟭ is true.
Proof. By [exact @«window»].

end DyadicWindow
