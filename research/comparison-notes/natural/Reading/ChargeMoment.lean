import ChargeMoment
import Formula

namespace ChargeMoment
open Finset
Theorem read_pair. ⟬∀ {ι : Type*} [DecidableEq ι]
    (s : Finset ι)
    (w : ι → ℝ)
    (_h : 2 ≤ s.card),
    ∃ i ∈ s, ∃ j ∈ s, i ≠ j ∧ (s.card : ℝ) * (w i + w j) ≤ 2 * ∑ a ∈ s, w a⟭ is true.
Proof. By [exact @«pair»].

Theorem read_tail. ⟬∀ {α : Type*}
    (s : Finset α)
    (z : α → ℝ)
    (b : ℝ)
    (_h : ∀ a ∈ s, z a ≤ b),
    (s.card : ℝ) * Real.exp (-b) ≤ ∑ a ∈ s, Real.exp (-z a)⟭ is true.
Proof. By [exact @«tail»].

end ChargeMoment
