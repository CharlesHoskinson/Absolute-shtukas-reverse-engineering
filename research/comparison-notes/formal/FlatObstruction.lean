module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Linarith

/-!
# Integer identities for the horizontal obstruction
This verifies algebraic steps only. The Tate comparison, descent search,
and Subspace Theorem application are external.
-/

@[expose] public section
namespace Shtuka.Flat

def cubic (l h u : ℤ) : ℤ :=
  5*(h+l-3*u)^3-3*(h+l-3*u)*(h^2-h*l+l^2)-(h+l)*(2*h-l)*(h-2*l)

theorem symmetric (l h u : ℤ) :
    cubic l h u = -18*(u+(u-l)+(u-h))*(u*(u-l)+u*(u-h)+(u-l)*(u-h))
      +27*u*(u-l)*(u-h) := by unfold cubic; ring

theorem reflect (l h u : ℤ) : cubic (h-l) h (h-u) = -cubic l h u := by
  unfold cubic
  ring

theorem swap (l h u : ℤ) : cubic h l u = cubic l h u := by
  unfold cubic
  ring

theorem quartic (a b : ℚ)
    (h : (2*(a+b)-1)*(a*b) = -2*(a+b)*(a+b+1)) :
    ((2*(a+b)-1)*(a-b))^2 =
      (a+b)*(2*(a+b)-1)*(2*(a+b)^2+7*(a+b)+8) := by
  linear_combination -4*(2*(a+b)-1)*h

theorem transform (s y : ℚ)
    (h : y^2 = s*(2*s-1)*(2*s^2+7*s+8)) :
    64*y^2 = (16*s-8)*((16*s-8)^2-39*(16*s-8)*s+384*s^2)*s := by
  linear_combination 64*h

def F (x : ℤ) := (x^2-384)^2
def G (x : ℤ) := 4*x*(x^2-39*x+384)

theorem bezout (x : ℤ) :
    (4*x^2-104*x+20)*F x+(-x^3-13*x^2+640*x+9984)*G x=2949120 := by
  unfold F G
  ring

theorem descent_map (x z v : ℚ) (h : 4*x*v = v^2+78*v-15)
    (k : v*z = z^2-39*z+384) :
    4*x*z*(z^2-39*z+384)=(z^2-384)^2 := by
  linear_combination z^2*h + (v*z+(z^2-39*z+384)+78*z-4*x*z)*k

theorem contact (t : ℤ) :
    5*(1-24*t)^3 - 3*(1-24*t)*(1+240*t) - 2*(1-504*t)
      = t^2*(25920-69120*t) := by ring

theorem size (b p c : ℤ) (h : b^4 ∣ p) (nz : p ≠ 0) (upper : |p| ≤ c) :
    b^4 ≤ c := by
  apply le_trans _ upper
  apply Int.le_of_dvd (abs_pos.mpr nz)
  rcases le_total 0 p with hp|hp
  · rwa [abs_of_nonneg hp]
  · rw [abs_of_nonpos hp]
    obtain ⟨k,hk⟩ := h
    exact ⟨-k, by rw [hk]; ring⟩

end Shtuka.Flat
#print axioms Shtuka.Flat.symmetric
#print axioms Shtuka.Flat.reflect
#print axioms Shtuka.Flat.swap
#print axioms Shtuka.Flat.quartic
#print axioms Shtuka.Flat.transform
#print axioms Shtuka.Flat.bezout
#print axioms Shtuka.Flat.descent_map
#print axioms Shtuka.Flat.contact
#print axioms Shtuka.Flat.size
