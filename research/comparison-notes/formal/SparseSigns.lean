import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
namespace SparseSigns

theorem dyadic (A B : ℕ → ℤ) (step : ∀ n, B (n+1) = 2 * A n * B n) (n : ℕ) :
    (2:ℤ)^n ∣ B n := by
  induction n with
  | zero => simp
  | succ n ih =>
    obtain ⟨t,ht⟩ := ih
    refine ⟨A n * t, ?_⟩
    rw [step, ht]
    ring

theorem squareStep (a b D x y t : ℤ)
    (hu : a - b = t*x) (hv : a + b = 2*y) :
    a^2 + D*(t*x)^2 - b^2 = 2*t*x*y+D*t^2*x^2 := by
  calc
    _ = (a-b)*(a+b)+D*t^2*x^2 := by ring
    _ = _ := by rw [hu,hv]; ring

theorem extraction (L h l B E : ℝ)
    (cost : h + l ≤ L + E + B/2) :
    h + l - B/2 - E ≤ L := by linarith

theorem threshold (L h l B E : ℝ)
    (cost : h + l ≤ L + E + B/2) (barrier : h/9 ≤ h+l+E) :
    2*h/9 - 2*L - 4*E ≤ B := by linarith

#print axioms dyadic
#print axioms squareStep
#print axioms extraction
#print axioms threshold
end SparseSigns

namespace SparseSigns

theorem pell (v w : ℤ) :
    (7*v+24*w)^2 - 12*(2*v+7*w)^2 = v^2-12*w^2 := by ring

theorem block (g w : ℤ) (h : (2*g-1)^2 - 12*w^2 = -3) :
    4*(g^3+1)=12*(g+1)*w^2 := by
  calc
    _ = ((2*g-1)^2+3)*(g+1) := by ring
    _ = _ := by rw [show (2*g-1)^2+3=12*w^2 by linarith]; ring

theorem endpoint (L h l b g E : ℝ)
    (height : 3*g ≤ 2*h+E) (minimum : 0 ≤ l+g+E)
    (cost : h+l ≤ L+b/2+E) :
    h/3 ≤ L + b/2 + 7*E/3 := by linarith

#print axioms pell
#print axioms block
#print axioms endpoint
end SparseSigns
