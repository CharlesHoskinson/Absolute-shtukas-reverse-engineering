import JetCutoff
import Formula

namespace JetCutoff

Theorem read_threshold. ⟬∀ m s t P : ℕ, 0 < P →
    ((2*m*s+2)*P ≤ 2*t*P ↔ m*s+1 ≤ t)⟭ is true.
Proof. By [exact @«threshold»].

Theorem read_gap. ⟬∀ d : ℕ, 0 < d →
    2*d+2 ≤ 4*((d+2)/2) ∧ 2*((d+2)/2) < 2*d+2⟭ is true.
Proof. By [exact @«gap»].

end JetCutoff
