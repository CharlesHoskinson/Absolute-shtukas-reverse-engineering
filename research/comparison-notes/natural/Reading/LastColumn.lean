import LastColumn
import Formula

namespace LastColumn

Theorem read_visible. ⟬∀ {K A : Type} [Field K] [Ring A] [Module K A]
    (V : Submodule K A) (moves : List (A × A)),
    (∀ m ∈ moves, m.1 * m.2 ∈ V) → change moves ∈ V⟭ is true.
Proof. By [exact @«visible»].

Theorem read_recover. ⟬∀ {K A : Type} [Field K] [Ring A] [Module K A]
    (V : Submodule K A) (moves : List (A × A)) (x y : A) (c : K),
    c ≠ 0 → (∀ m ∈ moves, m.1 * m.2 ∈ V) → y ∈ V →
    change moves - y = c • x → x ∈ V⟭ is true.
Proof. By [exact @«recover»].

end LastColumn
