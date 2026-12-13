import FiveCut
import Formula

namespace FiveCut

Theorem read_schedule. ⟬∀ b s q : ℤ, 0 < s → 3*s ≤ 2*b →
    4*s*q ≤ 2*b-s → 2*b-s < 4*s*(q+1) →
    0 ≤ q ∧ 2*q*s < b ∧ 3*s ≤ 2*tailDim b s q ∧ 2*tailDim b s q < 7*s⟭ is true.
Proof. By [exact @«schedule»].

Theorem read_smaller. ⟬∀ h s : ℤ, 0 < s → 3*s ≤ 2*h → 2*h < 7*s →
    s < h ∧ h ^ 2 < 5*s*(h-s)⟭ is true.
Proof. By [exact @«smaller»].

Theorem read_outside. ⟬∀ b s : ℤ, 0 < b → 2*b < 3*s →
    (2*s+b) ^ 2 < 5*s*(s+b)⟭ is true.
Proof. By [exact @«outside»].

Theorem read_mirrorIndex. ⟬∀ q j : ℕ, q-1 ≤ j → j < 2*q-1 →
    2*q-2-j ≤ j ∧ (j=q-1 ∨ 2*q-2-j < q-1) ∧
    (j=q-1 ∨ (2*q-2-j)+1=2*q-2-(j-1))⟭ is true.
Proof. By [exact @«mirrorIndex»].

end FiveCut
