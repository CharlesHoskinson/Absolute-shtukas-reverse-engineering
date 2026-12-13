import Mathlib.Tactic.Ring

namespace PellOrder

theorem realShift (z j m s : ℤ) :
    z^2-8*(j-s*m)^2 = (z^2-8*j^2)+16*j*s*m-8*(s*m)^2 := by ring

theorem orderSquare (z p s g m : ℤ) (hz : g ∣ z) (hp : g ∣ p-s) :
    g^2 ∣ z^2-8*(p*m-s*m)^2 := by
  obtain ⟨a,ha⟩ := hz
  obtain ⟨b,hb⟩ := hp
  refine ⟨a^2-8*(b*m)^2, ?_⟩
  rw [ha, ← sub_mul, hb]
  ring

theorem twoFactors (x y z j : ℤ) :
    x*(z*x-4*j*y)-2*y*(z*y-2*j*x) = z*(x^2-2*y^2) := by ring

theorem pellExpansion (x y z j r : ℤ) :
    (z-2*r*j)*(x+r*y) = (z*x-4*j*y)+r*(z*y-2*j*x)-2*(r^2-2)*j*y := by ring

end PellOrder
