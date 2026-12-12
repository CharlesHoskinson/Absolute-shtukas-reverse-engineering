import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace DyadicFrobenius

theorem rankStep (e d t prev next : ℝ)
    (ih : (2*e-d)*t ≤ 2*prev)
    (h : e*t + 2*prev - (d-e)*t ≤ 2*next) :
    (2*e-d)*(2*t) ≤ 2*next := by
  linarith

theorem expensive (e d t next : ℝ) (ht : 0 ≤ t)
    (hd : 3*e ≤ 2*d) (h : e*t ≤ 2*next) :
    (2*e-d)*(2*t) ≤ 2*next := by
  nlinarith [mul_le_mul_of_nonneg_right hd ht]

theorem price (e d N total : ℝ)
    (h : (2*e-d)*(N-1) ≤ 2*total) :
    2*(e*(N-1)-total) + d ≤ N*d := by
  linarith

theorem ramifiedStep (a b c x y D t : ℤ)
    (hs : b = a^2 + D*x^2) (hs' : c = b^2 + D*y^2)
    (hd : t ∣ b-a) (he : 2 ∣ b+a) (hx : t ∣ x) (hy : t ∣ y)
    (ht : 2 ∣ t) : 2*t ∣ c-b := by
  obtain ⟨m,hm⟩ := hd
  obtain ⟨n,hn⟩ := he
  obtain ⟨u,hu⟩ := hx
  obtain ⟨v,hv⟩ := hy
  obtain ⟨s,hs2⟩ := ht
  refine ⟨m*n + D*s*(v^2-u^2), ?_⟩
  calc
    c-b = (b-a)*(b+a)+D*(y^2-x^2) := by linarith
    _ = _ := by rw [hm, hn, hu, hv, hs2]; ring

#print axioms rankStep
#print axioms expensive
#print axioms price
#print axioms ramifiedStep
end DyadicFrobenius
