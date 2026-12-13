import FourierCorner
import Formula

namespace FourierCorner
open Matrix

Theorem read_isolate. ⟬∀ {ι : Type*} [Fintype ι] [DecidableEq ι] {K : Type*} [Field K]
    (A B L R P : Matrix ι ι K), B * A = 1 →
    B * ((A * L * B) * P * (A * R * B)) * A = L * (B * P * A) * R⟭ is true.
Proof. By [exact @«isolate»].

Theorem read_ratio. ⟬∀ {ι : Type*} [Fintype ι] [DecidableEq ι] {K : Type*} [Field K]
    (E : Matrix ι ι K) (l r : ι → K) (i j : ι) (a c : K),
    E i j = E j i → E j i ≠ 0 → c ≠ 0 →
    l i = a → l j = 1 → r i = 1 → r j = a →
    (c • (diagonal l * E * diagonal r)) i j /
    (c • (diagonal l * E * diagonal r)) j i = a ^ 2⟭ is true.
Proof. By [exact @«ratio»].

end FourierCorner
