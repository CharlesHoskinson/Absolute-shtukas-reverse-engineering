import Mathlib.RingTheory.Derivation.Basic

namespace FrobeniusImage
variable {U C M : Type*} [CommRing U] [CommRing C] [Algebra U C]
  [AddCommGroup M] [Module U M] [Module C M]

def generators (C : Type*) [CommRing C] (p h : ℕ) : Set C :=
  {y | ∃ (t : ℕ) (x : C), t ≤ h ∧ y = (p^(h-t) : ℕ) • (x^(p^t))}

theorem differential (D : Derivation U C M) (x : C) (p h t : ℕ) (ht : t ≤ h) :
    D ((p^(h-t) : ℕ) • (x^(p^t))) =
      (p^h : ℕ) • ((x^(p^t-1)) • D x) := by
  rw [map_nsmul, D.leibniz_pow, ← mul_smul, ← pow_add, Nat.sub_add_cancel ht]

theorem factors (D : Derivation U C M) (p h : ℕ) :
    Submodule.span U (generators C p h) ≤ D.toLinearMap.ker ↔
      ∀ x : C, (p^h : ℕ) • D x = 0 := by
  rw [Submodule.span_le]
  constructor
  · intro hyp x
    have hx : D ((p^(h-0) : ℕ) • (x^(p^0))) = 0 :=
      hyp (show (p^(h-0) : ℕ) • (x^(p^0)) ∈ generators C p h from
        ⟨0,x,Nat.zero_le h,rfl⟩)
    simpa only [map_nsmul, pow_zero, pow_one, Nat.sub_zero] using hx
  · rintro hD _ ⟨t,x,ht,rfl⟩
    change D _ = 0
    rw [differential D x p h t ht, smul_comm, hD, smul_zero]
#print axioms differential
#print axioms factors
end FrobeniusImage
