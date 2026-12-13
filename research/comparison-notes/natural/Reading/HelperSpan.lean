import HelperSpan
import Formula

namespace HelperSpan

Theorem read_local_factor. ⟬∀ {R ι : Type} [CommRing R] [Fintype ι] [DecidableEq ι]
    (M : Matrix ι ι R) (i : ι) (u v : ι → R) (a : R),
    (M.updateRow i u).det = 0 → M i = u + a • v → a ∣ M.det⟭ is true.
Proof. By [exact @«local_factor»].

Theorem read_separate. ⟬∀ {K ι κ : Type} [Field K] (rows : Finset ι) (tests : Finset κ)
    (c : ι → K) (f : ι → κ → K) (t : κ → K),
    (∀ i ∈ rows, ∃ j ∈ tests, f i j = 0) →
    (∀ j ∈ tests, t j ≠ 0) →
    (∏ j ∈ tests, t j) ≠ ∑ i ∈ rows, c i * ∏ j ∈ tests, f i j⟭ is true.
Proof. By [exact @«separate»].

end HelperSpan
