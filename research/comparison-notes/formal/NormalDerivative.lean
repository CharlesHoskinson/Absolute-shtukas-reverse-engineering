module

public import Mathlib.Algebra.CharP.Invertible
public import Mathlib.Algebra.CharP.Basic
public import Mathlib.Tactic.Ring

/-! The ordinary derivative on coefficient sequences, and two
algebraic steps for the ambiguity of the normal derivative. -/
@[expose] public section
namespace Shtuka.NormalDerivative
variable {R : Type} [CommRing R]

def coeffDeriv (f : ℕ → R) (i : ℕ) : R := ((i+1 : ℕ) : R) * f (i+1)

theorem deriv_image [Nontrivial R] (p : ℕ) [CharP R p] (hp : p.Prime)
    (g : ℕ → R) : (∃ f, coeffDeriv f = g) ↔ ∀ i, p ∣ i+1 → g i = 0 := by
  constructor
  · rintro ⟨f, rfl⟩ i hi
    rw [coeffDeriv, (CharP.cast_eq_zero_iff R p _).mpr hi, zero_mul]
  · intro h
    have solve : ∀ i : ℕ, ∃ a : R, ((i+1 : ℕ) : R) * a = g i := by
      intro i
      by_cases hi : p ∣ i+1
      · exact ⟨0, by rw [mul_zero, h i hi]⟩
      · have hu : IsUnit ((i+1 : ℕ) : R) := (CharP.isUnit_natCast_iff hp).mpr hi
        obtain ⟨b, hb⟩ := hu.exists_right_inv
        exact ⟨b * g i, by rw [← mul_assoc, hb, one_mul]⟩
    choose a ha using solve
    exact ⟨fun i => a (i-1), funext fun i => by simpa [coeffDeriv] using ha i⟩

theorem shift_kills (p t a : R) (v : ℕ) (kill : p^(v+1)*t=0) :
    p^v * (p*t) * a = 0 := by
  rw [← mul_assoc, ← pow_succ, kill, zero_mul]

theorem small_inverse (N : R → R) (lin : ∀ a b, N (a-b) = N a - N b)
    (small : ∀ a, N (N a) = 0) (a : R) :
    (a - N a) + N (a - N a) = a := by
  rw [lin, small]
  ring

end Shtuka.NormalDerivative
#print axioms Shtuka.NormalDerivative.deriv_image
#print axioms Shtuka.NormalDerivative.shift_kills
#print axioms Shtuka.NormalDerivative.small_inverse
