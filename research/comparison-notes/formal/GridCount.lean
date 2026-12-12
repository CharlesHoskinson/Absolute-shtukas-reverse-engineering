module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Algebra.Ring.Divisibility.Basic
public import Mathlib.Tactic.Linarith

/-!
# Encoding the three simultaneous Frey congruences

The data x,y,z are the edge divisors and a,b,c the nonzero signed lift quotients.
The three residual edge factors are U,V,W. The counting estimates are separate.
-/

@[expose] public section
namespace Shtuka.GridCount

/-- The three normalized opposite edges. -/
def edges (x y z a b c U V W : ℤ) : Prop :=
  U = y*c-z*b ∧ V = z*a-x*c ∧ W = x*b-y*a

/-- The opposite-edge formula follows by subtracting the two incident lifts. -/
theorem edge (x y z b c U u v w : ℤ) (hx : x ≠ 0)
    (ev : u-v = z*x*b) (ew : u-w = x*y*c) (d : v-w = x*U) :
    U = y*c-z*b := by
  apply mul_left_cancel₀ hx
  linarith only [ev, ew, d]

/-- The residual factors and lift quotients are perpendicular. -/
theorem perp (x y z a b c U V W : ℤ) (e : edges x y z a b c U V W) :
    a*U+b*V+c*W = 0 := by
  obtain ⟨rfl, rfl, rfl⟩ := e
  ring

/-- Either sign can be used to obtain a fixed support integer. -/
theorem eliminants (x y z a b c U V W : ℤ) (e : edges x y z a b c U V W) :
    a*U+x*b*c = y*a*c-b*V ∧ x*b*c-a*U = c*W+z*a*b := by
  obtain ⟨rfl, rfl, rfl⟩ := e
  constructor <;> ring

/-- A prime divisor of a residual factor divides the matching support integer. -/
theorem support (x y z a b c U V W p : ℤ) (e : edges x y z a b c U V W) :
    (p ∣ V → p ∣ y → p ∣ a*U+x*b*c) ∧
    (p ∣ W → p ∣ z → p ∣ x*b*c-a*U) := by
  obtain ⟨h, k⟩ := eliminants x y z a b c U V W e
  rw [h, k]
  constructor
  · exact fun hv hy ↦ dvd_sub (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left hy _) _)
      (dvd_mul_of_dvd_right hv _)
  · exact fun hw hz ↦ dvd_add (dvd_mul_of_dvd_right hw _)
      (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left hz _) _)

/-- The two eliminated integers cannot simultaneously vanish. -/
theorem alternative (x a b c U : ℤ) (ha : a ≠ 0) (hu : U ≠ 0) :
    a*U+x*b*c ≠ 0 ∨ x*b*c-a*U ≠ 0 := by
  by_cases h : a*U+x*b*c = 0
  · right
    intro k
    exact mul_ne_zero ha hu (by linarith)
  · exact Or.inl h

/-- Either extra residual factor suffices to recover the two missing divisors. -/
theorem unique (x y z y' z' a b c U V W V' W' : ℤ)
    (e : edges x y z a b c U V W) (f : edges x y' z' a b c U V' W')
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (h : V = V' ∨ W = W') :
    y = y' ∧ z = z' := by
  obtain ⟨hu,hv,hw⟩ := e
  obtain ⟨hu',hv',hw'⟩ := f
  rcases h with h | h
  · have hz : z = z' := mul_right_cancel₀ ha (by linarith only [h, hv, hv'])
    subst z'
    exact ⟨mul_right_cancel₀ hc (by linarith only [hu, hu']), rfl⟩
  · have hy : y = y' := mul_right_cancel₀ ha (by linarith only [h, hw, hw'])
    subst y'
    exact ⟨rfl, mul_right_cancel₀ hb (by linarith only [hu, hu'])⟩

/-- For fixed edges and quotients the first divisor moves in steps divisible by a. -/
theorem spacing (x y z x' y' z' a b c U V W r s : ℤ)
    (e : edges x y z a b c U V W) (f : edges x' y' z' a b c U V W)
    (cop : r*U+s*V = 1) : a ∣ x'-x := by
  obtain ⟨hu,hv,hw⟩ := e
  obtain ⟨_,hv',hw'⟩ := f
  have db : (x'-x)*b = (y'-y)*a := by linarith only [hw, hw']
  have dc : (x'-x)*c = (z'-z)*a := by linarith only [hv, hv']
  refine ⟨r*(y*(z'-z)-z*(y'-y))+s*(z*(x'-x)-x*(z'-z)), ?_⟩
  calc
    x'-x = (r*U+s*V)*(x'-x) := by rw [cop, one_mul]
    _ = _ := by
      rw [hu, hv]
      linear_combination r*y*dc - r*z*db - s*x*dc

end Shtuka.GridCount

#print axioms Shtuka.GridCount.edge
#print axioms Shtuka.GridCount.perp
#print axioms Shtuka.GridCount.eliminants
#print axioms Shtuka.GridCount.support
#print axioms Shtuka.GridCount.alternative
#print axioms Shtuka.GridCount.unique
#print axioms Shtuka.GridCount.spacing
