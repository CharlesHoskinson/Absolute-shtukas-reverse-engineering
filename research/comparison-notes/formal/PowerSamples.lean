module

public import Mathlib.Algebra.Prime.Defs
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Arithmetic steps for the two families of powers. The interval theorem,
prime estimates and character comparison are written inputs. -/
@[expose] public section
namespace Shtuka.PowerSamples

theorem shiftPower (x p : ℤ) (n : ℕ) :
    p^3 ∣ (x+p^2)^(n+1)-x^(n+1)-p^2*((n:ℤ)+1)*x^n := by
  induction n with
  | zero => exact ⟨0, by simp⟩
  | succ n ih =>
    obtain ⟨a,ha⟩ := ih
    refine ⟨a*(x+p^2)+p*((n:ℤ)+1)*x^n, ?_⟩
    push_cast
    linear_combination (x+p^2)*ha

theorem chooseLift (p a b y t : ℤ) (hp : p ≠ 0)
    (ht : ¬p ∣ t) (h : p^3 ∣ b-a-p^2*t) :
    ¬p^3 ∣ a-y ∨ ¬p^3 ∣ b-y := by
  by_cases ha : p^3 ∣ a-y
  · right
    intro hb
    have he : p^3 ∣ p^2*t := by
      obtain ⟨u,hu⟩ := ha
      obtain ⟨v,hv⟩ := hb
      obtain ⟨w,hw⟩ := h
      refine ⟨v-u-w,?_⟩
      linear_combination hv - hu - hw
    obtain ⟨q,hq⟩ := he
    apply ht
    refine ⟨q, mul_left_cancel₀ (pow_ne_zero 2 hp) ?_⟩
    linear_combination hq
  · exact Or.inl ha

theorem noZeroCollision (d e i j : ℤ) (hd : Prime d)
    (he : ¬d ∣ e) (hi : ¬d ∣ i) : e*i ≠ d*j := by
  intro h
  exact hi ((hd.dvd_or_dvd (show d ∣ e*i from ⟨j,h⟩)).resolve_left he)

theorem oneClass (d k a p q j l : ℤ) (hd : Prime d) (hk : ¬d ∣ k)
    (hp : a-d*j = k*(p-1)) (hq : a-d*l = k*(q-1)) :
    d ∣ p-q := by
  have h : d ∣ k*(p-q) := by
    refine ⟨l-j,?_⟩
    linear_combination hq - hp
  exact (hd.dvd_or_dvd h).resolve_left hk

theorem frequency (m e i j : ℤ) (hm : ¬m ∣ e*(i-j)) :
    ¬m ∣ e*i-e*j := by rwa [mul_sub] at hm

end Shtuka.PowerSamples
#print axioms Shtuka.PowerSamples.shiftPower
#print axioms Shtuka.PowerSamples.chooseLift
#print axioms Shtuka.PowerSamples.noZeroCollision
#print axioms Shtuka.PowerSamples.oneClass
#print axioms Shtuka.PowerSamples.frequency
