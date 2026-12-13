import Mathlib.Tactic.Ring

namespace QuotientResidue

theorem raw (b h t : ℤ) :
    512*b^3 - 576*b*h^2 - (8*b-12*t)*16*(4*b^2-3*h^2) =
      192*(t*(4*b^2-3*h^2)-b*h^2) := by ring

theorem cubic (b h t : ℤ) :
    2*(3*t-b)*(3*t^2-2*b*t-h^2)-3*(t^2-h^2)*(t-b) =
      t*(4*b^2-3*h^2)-b*h^2 + 15*t^2*(t-b) := by ring

theorem square (d s t b h i j : ℤ) (unit : i*s+j*d=1)
    (cut : d ∣ h^4) (hit : d ∣ t*s-b*h^2) : d ∣ t^2 := by
  obtain ⟨k, hk⟩ := cut
  obtain ⟨l, hl⟩ := hit
  have he : t = i*b*h^2 + d*(i*l+j*t) := by
    calc
      t = t*(i*s+j*d) := by rw [unit, mul_one]
      _ = i*b*h^2 + d*(i*l+j*t) := by
        rw [show d*(i*l+j*t) = i*(d*l)+d*j*t by ring, ← hl]
        ring
  let z := i*l+j*t
  refine ⟨(i*b)^2*k + 2*i*b*h^2*z + d*z^2, ?_⟩
  calc
    t^2 = (i*b*h^2+d*z)^2 := congrArg (fun x : ℤ => x^2) he
    _ = (i*b)^2*h^4 + d*(2*i*b*h^2*z+d*z^2) := by ring
    _ = _ := by rw [hk]; ring

theorem transfer (d s t b h i j a : ℤ) (unit : i*s+j*d=1)
    (cut : d ∣ h^4) (hit : d ∣ t*s-b*h^2) :
    d ∣ t*(s+a*t)-b*h^2 := by
  have hd := dvd_mul_of_dvd_right (square d s t b h i j unit cut hit) a
  rw [show t*(s+a*t)-b*h^2 = t*s-b*h^2+a*t^2 by ring]
  obtain ⟨x, hx⟩ := hit
  obtain ⟨y, hy⟩ := hd
  exact ⟨x+y, by rw [hx, hy, mul_add]⟩

end QuotientResidue
