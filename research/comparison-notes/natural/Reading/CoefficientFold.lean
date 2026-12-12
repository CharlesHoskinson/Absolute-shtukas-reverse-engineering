import CoefficientFold
import Formula

namespace CoefficientFold
open Finset
variable {ι κ : Type*} [DecidableEq κ]
Theorem read_fiberBound. ⟬∀
    (s : Finset ι)
    (t : Finset κ)
    (f : ι → κ)
    (a : ι → ℝ)
    (b : κ → ℝ)
    (_h : ∀ i ∈ s, f i ∈ t)
    (_hb : ∀ j ∈ t, b j ≤ ∑ i ∈ s with f i = j, a i),
    ∑ j ∈ t, b j ≤ ∑ i ∈ s, a i⟭ is true.
Proof. By [exact «fiberBound»].

Theorem read_supportBound. ⟬∀
    (s : Finset ι)
    (a : ι → ℝ)
    (L : ℝ)
    (_hL : 0 ≤ L)
    (_lower : L ≤ ∑ i ∈ s, a i),
    L ^ 2 ≤ (s.card : ℝ) * ∑ i ∈ s, a i ^ 2⟭ is true.
Proof. By [exact «supportBound»].

end CoefficientFold
