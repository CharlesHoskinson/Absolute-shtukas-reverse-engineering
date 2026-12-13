import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Data.Int.Basic

namespace MovingDepth

def det (a b c d e f g h i : ℤ) : ℤ :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

theorem factorColumns (s t a b c d e f g h i : ℤ) :
    det (s*a) b (t*c) (s*d) e (t*f) (s*g) h (t*i) =
    s*t*det a b c d e f g h i := by
  unfold det
  ring

theorem replaceLift (k j a b c d e f g h i : ℤ) :
    det a b (c-k*a-j*b) d e (f-k*d-j*e) g h (i-k*g-j*h) =
    det a b c d e f g h i := by
  unfold det
  ring

theorem forceZero (q z : ℤ) (hd : q ∣ z) (hl : -q < z) (hu : z < q) :
    z = 0 := by
  obtain ⟨k, rfl⟩ := hd
  have hq : 0 < q := by linarith
  rcases lt_trichotomy k 0 with h | h | h
  · have hk : k ≤ -1 := by omega
    nlinarith
  · rw [h, mul_zero]
  · have hk : 1 ≤ k := by omega
    nlinarith

end MovingDepth
