import Mathlib.Data.Nat.Basic

namespace JetCutoff

theorem threshold (m s t P : ℕ) (pos : 0 < P) :
    (2*m*s+2)*P ≤ 2*t*P ↔ m*s+1 ≤ t := by
  rw [Nat.mul_le_mul_right_iff pos, Nat.mul_assoc]
  omega

theorem gap (d : ℕ) (hd : 0 < d) :
    2*d+2 ≤ 4*((d+2)/2) ∧ 2*((d+2)/2) < 2*d+2 := by
  omega

end JetCutoff
#print axioms JetCutoff.threshold
#print axioms JetCutoff.gap
