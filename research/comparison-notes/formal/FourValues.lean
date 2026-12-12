module

public import Mathlib.Algebra.Ring.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Algebra.Order.Ring.Int

/-! Four-value criterion after division by a common power of two.
The domain and parity hypotheses are explicit. -/
@[expose] public section
namespace Shtuka.FourValues

variable {R : Type*} [CommRing R]

def Member (z t w f : R) : Prop :=
  ∃ a b c d : R, z-t = a*w + b*f + c*(2*t) + d*(2*z)

theorem scale (z t w f u : R)
    (cancel : ∀ x y : R, u*x = u*y → x=y) :
    Member (u*z) (u*t) (u*w) (u*f) ↔ Member z t w f := by
  constructor
  · rintro ⟨a,b,c,d,h⟩
    refine ⟨a,b,c,d,cancel _ _ ?_⟩
    calc
      _ = u*z-u*t := by ring
      _ = _ := by rw [h]; ring
  · rintro ⟨a,b,c,d,h⟩
    exact ⟨a,b,c,d,by rw [← mul_sub,h]; ring⟩

theorem leading (z t w f : R)
    (odd : ∀ x : R, ¬ (2:R) ∣ x → ∃ y : R, y*x=1)
    (primitive : ¬ ((2:R) ∣ z ∧ (2:R) ∣ t ∧ (2:R) ∣ w ∧ (2:R) ∣ f)) :
    Member z t w f ↔ (¬ (2:R) ∣ w) ∨ (¬ (2:R) ∣ f) ∨ (2:R) ∣ z-t := by
  constructor
  · rintro ⟨a,b,c,d,h⟩
    by_cases hw : (2:R) ∣ w
    · by_cases hf : (2:R) ∣ f
      · obtain ⟨i,hi⟩ := hw
        obtain ⟨j,hj⟩ := hf
        exact Or.inr (Or.inr ⟨a*i+b*j+c*t+d*z,by rw [h,hi,hj]; ring⟩)
      · exact Or.inr (Or.inl hf)
    · exact Or.inl hw
  · intro h
    by_cases hw : (2:R) ∣ w
    · by_cases hf : (2:R) ∣ f
      · obtain ⟨s,hs⟩ := (h.resolve_left (fun g => g hw)).resolve_left (fun g => g hf)
        have ht : ¬ (2:R) ∣ t := by
          rintro ⟨q,hq⟩
          apply primitive
          exact ⟨⟨s+q,by rw [← sub_add_cancel z t,hs,hq]; ring⟩,⟨q,hq⟩,hw,hf⟩
        obtain ⟨i,hi⟩ := odd t ht
        refine ⟨0,0,s*i,0,?_⟩
        calc
          _ = 2*s*(i*t) := by rw [hi,mul_one,hs]
          _ = _ := by ring
      · obtain ⟨i,hi⟩ := odd f hf
        refine ⟨0,(z-t)*i,0,0,?_⟩
        rw [mul_assoc, hi]
        ring
    · obtain ⟨i,hi⟩ := odd w hw
      refine ⟨(z-t)*i,0,0,0,?_⟩
      rw [mul_assoc, hi]
      ring

theorem discrepancy (x v : ℤ) (h : x=8+16*v) :
    x+8=16*(v+1) := by linarith

theorem shift (x y s : R) (h : x-y = 2*s) :
    ∀ a b : R, a*x+b*y = (a+b)*y + 2*a*s := by
  intro a b
  rw [← sub_add_cancel x y, h]
  ring

end Shtuka.FourValues
#print axioms Shtuka.FourValues.scale
#print axioms Shtuka.FourValues.leading
#print axioms Shtuka.FourValues.discrepancy
#print axioms Shtuka.FourValues.shift
