import OrderMass
import Formula

namespace OrderMass
variable {I : Type} [DecidableEq I]

Theorem read_surviving. ⟬∀ (s bad : Finset I)
    (w mass : I → ℝ) (cap target : ℝ) (_sub : bad ⊆ s)
    (_thin : ∀ i ∈ bad, w i ≤ cap)
    (_total : target ≤ ∑ i ∈ s, w i)
    (_keep : ∀ i ∈ s \ bad, w i ≤ 2 * mass i),
    target ≤ (bad.card : ℝ) * cap + 2 * ∑ i ∈ s \ bad, mass i⟭ is true.
Proof. By [exact «surviving»].

end OrderMass
