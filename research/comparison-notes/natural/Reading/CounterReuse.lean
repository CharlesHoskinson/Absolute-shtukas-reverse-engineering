import CounterReuse
import Formula

namespace CounterReuse

Theorem read_isolate. ⟬∀ {I R : Type*} [DecidableEq I] [Ring R] [Nontrivial R],
    (-1 : R) ≠ 1 → ∀ {a b c d : I}, a ≠ b →
    jump (R := R) a b = jump c d → a = c ∧ b = d⟭ is true.
Proof. By [exact @«isolate»].

Theorem read_common. ⟬∀ {I K : Type*} [Fintype I] [DecidableEq I] [Field K]
    (W : Matrix I I K) (A B C D : Matrix I I K) (x y : K),
    W * A = x • A → W * B = y • B →
    A * C = 1 → B * D = 1 → ∀ [Nonempty I], x = y⟭ is true.
Proof. By [exact @«common»].

end CounterReuse
