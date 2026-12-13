import Mathlib.Data.Nat.Basic

namespace DyadicDescent

-- E = be. The bit s records the parity of e, so b*s is either 0 or b.
theorem thresholds (E b d t x y : ℕ)
    (ht : t = 0 ∨ t = b) (hb : b ≤ E) (hd : b ≤ d + 1)
    (hpar : E % 2 = t % 2)
    (hodd : d < E → d % 2 = 0)
    (hy : E ≤ 1 + d + 2*y)
    (hx : E ≤ 2*x ∨ b + 2*y ≤ 2*x) :
    E + t ≤ 2*(x + d/2) ∧ E ≤ t + 2*(y + d/2) := by
  rcases ht with h | h <;> omega

#print axioms thresholds
end DyadicDescent
