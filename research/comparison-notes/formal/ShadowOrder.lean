module

public import Mathlib.Algebra.Polynomial.Degree.Domain
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination

/-! Arithmetic of the contact bound. The polynomial identity, root support
and Wronskian degree estimate are inputs from the written argument. -/
@[expose] public section
namespace Shtuka.ShadowOrder
open Polynomial
variable {K : Type} [Field K]

theorem eliminate (l r u t dl dr n : K[X])
    (h : t * (u * dl * r + (l+r-u)*dr*l) = n*l*r*(l+r)) :
    l*r*(n*(l+r)-t*(dl+dr)) = t*(u-l)*(dl*r-l*dr) := by
  linear_combination -h

theorem supported (h u t dh n : K[X]) (hs : h ∣ t*u*dh) :
    h ∣ (2*u-h)*(n*h-t*dh) := by
  obtain ⟨q,hq⟩ := hs
  use (2*u-h)*n+t*dh-2*q
  linear_combination -2*hq

theorem contact (l r h t b v w j : K[X]) (a c d : ℕ)
    (hl : l.natDegree = h.natDegree) (hr : r.natDegree = h.natDegree)
    (ht : t.natDegree = 1) (hb : b.natDegree + d ≤ h.natDegree)
    (hv : v.natDegree + c ≤ h.natDegree)
    (hw : w.natDegree + a + 1 ≤ 2*h.natDegree)
    (he : l*r*j = t*v*w) (hs : h ∣ b*j)
    (hn : t*v*w ≠ 0) (hbn : b ≠ 0) :
    a+c+d ≤ h.natDegree := by
  have hleft : l*r*j ≠ 0 := he.symm ▸ hn
  obtain ⟨hlr,hj⟩ := mul_ne_zero_iff.mp hleft
  obtain ⟨hln,hrn⟩ := mul_ne_zero_iff.mp hlr
  obtain ⟨htv,hwn⟩ := mul_ne_zero_iff.mp hn
  obtain ⟨htn,hvn⟩ := mul_ne_zero_iff.mp htv
  have hdeg := congrArg natDegree he
  rw [natDegree_mul hlr hj, natDegree_mul hln hrn,
      natDegree_mul htv hwn, natDegree_mul htn hvn] at hdeg
  have hdiv := natDegree_le_of_dvd hs (mul_ne_zero hbn hj)
  rw [natDegree_mul hbn hj] at hdiv
  omega

end Shtuka.ShadowOrder
#print axioms Shtuka.ShadowOrder.eliminate
#print axioms Shtuka.ShadowOrder.supported
#print axioms Shtuka.ShadowOrder.contact
