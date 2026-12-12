module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Algebra.Ring.Divisibility.Basic

/-!
# The arithmetic of the AT-1 correction at 17

All finite Tate and global existence inputs are external hypotheses.
-/

@[expose] public section
namespace Shtuka.ToricTest

/-- Valuation four of the toric Frobenius difference. -/
theorem valuation : (17:ℤ)^5-1 = 16*88741 ∧ ¬ 32 ∣ (17:ℤ)^5-1 := by decide

/-- Failure through sixteen singles out the last invariant factor. -/
theorem forced (a b : ℤ) (other : 8 ∣ b) (bad : ¬ 16 ∣ 8*a+b*2) :
    ¬ 2 ∣ a := by
  rintro ⟨k,rfl⟩
  obtain ⟨j,rfl⟩ := other
  exact bad ⟨k+j,by ring⟩

/-- A correction at 17 has one possible parity at level seven. -/
theorem correction (d b q : ℤ) :
    128 ∣ 8*(8*d)+64*(2*q)+64*b ↔ 2 ∣ d+b := by
  constructor
  · rintro ⟨k,h⟩
    exact ⟨k-q,by linarith⟩
  · rintro ⟨k,h⟩
    exact ⟨k+q,by linarith⟩

/-- A dyadic error of scale 64 reads the kernel digit at precision 512. -/
theorem coefficient (v q : ℤ) :
    512 ∣ 8*(32*v)+64*(4*q) ↔ 2 ∣ v+q := by
  constructor <;> rintro ⟨k,h⟩ <;> exact ⟨k,by linarith⟩

/-- One level earlier neither parity is constrained on this column. -/
theorem earlier (v q : ℤ) : 256 ∣ 8*(32*v)+64*(4*q) :=
  ⟨v+q,by ring⟩

/-- Eliminate the three integral triangular coefficients at binary precision. -/
theorem combine (z w t a c h bz bw q : ℤ)
    (hz : 2 ∣ z+bz) (hw : 2 ∣ w+bw) (ht : 2 ∣ t+q) :
    2 ∣ (z-t*(w-2*a*h)-2*c*h) - (bz+q*bw) := by
  obtain ⟨i,hi⟩ := hz
  obtain ⟨j,hj⟩ := hw
  obtain ⟨k,hk⟩ := ht
  rw [show z = 2*i-bz by linarith, show w = 2*j-bw by linarith,
      show t = 2*k-q by linarith]
  exact ⟨i-bz-(2*k-q)*(j-a*h)+(k-q)*bw-c*h,by ring⟩

end Shtuka.ToricTest
#print axioms Shtuka.ToricTest.valuation
#print axioms Shtuka.ToricTest.forced
#print axioms Shtuka.ToricTest.correction
#print axioms Shtuka.ToricTest.coefficient
#print axioms Shtuka.ToricTest.earlier
#print axioms Shtuka.ToricTest.combine
