import Mathlib.Tactic.Ring

namespace PellResidue

theorem shift (b h t v : ℤ) :
    (t-2*v)*(4*b^2-3*h^2)-b*h^2 =
    t*(4*b^2-3*h^2)-b*h^2-2*v*(4*b^2-3*h^2) := by ring

theorem endpoint (b h : ℤ) :
    b*(4*b^2-3*h^2)-b*h^2 = 4*b*(b-h)*(b+h) := by ring

theorem cancel (d s j a b : ℤ) (unit : a*s+b*d=1)
    (hit : d ∣ s*j) : d ∣ j := by
  obtain ⟨k,hk⟩ := hit
  refine ⟨a*k+b*j, ?_⟩
  calc
    j = (a*s+b*d)*j := by rw [unit, one_mul]
    _ = a*(s*j)+b*d*j := by ring
    _ = d*(a*k+b*j) := by rw [hk]; ring

theorem detect (d s j a b c : ℤ) (unit : a*s+b*d=1) :
    d ∣ c*d-s*j ↔ d ∣ j := by
  constructor
  · rintro ⟨k,hk⟩
    apply cancel d s j a b unit
    refine ⟨c-k, ?_⟩
    rw [mul_sub, ← hk]
    ring
  · rintro ⟨k,rfl⟩
    exact ⟨c-s*k, by ring⟩

end PellResidue
