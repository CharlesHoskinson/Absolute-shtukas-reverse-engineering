import MenuContact
import Formula

namespace MenuContact
open Polynomial

Theorem read_slope. ⟬∀ {R : Type*} [Field R] (K : Subfield R) (t f w v : R)
    (_ht : t ∈ K) (_hf : f ∈ K) (_hw : w ^ 2 ∉ K)
    (_h : (1 + 1) * t * (1 - t) * v = t * (1 - t) + (f - t) ^ 2 + w ^ 2),
    v ∉ K⟭ is true.
Proof. By [exact @«slope»].

Theorem read_proportional. ⟬∀ {R : Type*} [Field R] (a : R) (d : ℕ) (p q : R[X])
    (_hp : p ≠ 0) (_dp : p.natDegree ≤ d) (_dq : q.natDegree ≤ d)
    (_vp : (X - C a) ^ d ∣ p) (_vq : (X - C a) ^ d ∣ q),
    ∃ c : R, q = C c * p⟭ is true.
Proof. By [exact @«proportional»].

end MenuContact
