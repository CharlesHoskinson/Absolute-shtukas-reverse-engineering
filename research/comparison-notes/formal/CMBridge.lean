import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

namespace CMBridge

def C {R : Type*} [CommRing R] (x : R) : ℕ → R
| 0 => 2
| 1 => x
| n+2 => x * C x (n+1) - C x n

theorem trace {R : Type*} [CommRing R] (z w : R) (h : z*w=1) (n : ℕ) :
    C (z+w) n = z^n+w^n := by
  induction n using Nat.twoStepInduction with
  | zero => simp [C]; ring
  | one => simp [C]
  | more n a b =>
    rw [C, b, a]
    calc
      _ = z^(n+2)+w^(n+2)+(z*w-1)*(z^n+w^n) := by ring
      _ = _ := by rw [h]; ring

theorem flat {p a v : ℝ}
    (h : (a+p*v=0 ∧ v<0) ∨ (a-p*v=0 ∧ 0<v)) :
    p*|v|=a := by
  rcases h with ⟨e,h⟩ | ⟨e,h⟩
  · rw [abs_of_neg h]; linarith
  · rw [abs_of_pos h]; linarith

theorem last_peak {p : ℝ} (hp : 1 ≤ p) :
    1 < (10*p+12)*(4/(2*p-1)) := by
  rw [← mul_div_assoc, lt_div_iff₀ (by linarith : 0 < 2*p-1)]
  linarith

#print axioms trace
#print axioms flat
#print axioms last_peak
end CMBridge
