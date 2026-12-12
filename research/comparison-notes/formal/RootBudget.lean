module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination

/-! Algebraic consequences of the multiplicity estimates. The logarithmic
derivatives, root counts, and normalization hypotheses are written inputs. -/
@[expose] public section
namespace Shtuka.RootBudget

theorem divideOut {K : Type*} [CommRing K] (p q r i j k : K) :
    (i*p*r)*(k*p*q)*j = p^2*i*k*(j*q*r) := by ring

theorem conic {K : Type*} [CommRing K] (t z a : K)
    (h : t*(1-z) = a*z*(z-t)) :
    t*(1-z+a*z) = a*z^2 := by
  linear_combination h

theorem exceptional {K : Type*} [CommRing K] (c z dc dz b : K)
    (h : dc*(c-b+b*z)*(c+b*z) =
      -b*((c-b+2*b*z)*dz*c+b*z*(1-z)*dc)) :
    c*(c-b+2*b*z)*(dc+b*dz) = 0 := by
  linear_combination h

theorem localBound (p s l n₁ n₂ n₃ d ε : ℕ)
    (h₁ : n₁+l ≤ p+s) (h₂ : n₂+l+ε ≤ p+s) (h₃ : n₃+l ≤ p+s)
    (hd : 4*p ≤ d+3*n₁+2*n₂+n₃) :
    6*l+2*ε ≤ d+2*p+6*s := by omega

theorem jointBound (p q r s l d c : ℕ)
    (ha : 6*l+2 ≤ d+2*p+6*s)
    (hb : 6*l+2 ≤ d+2*q+6*s)
    (hc : 6*l ≤ c+2*r+6*s)
    (hdeg : c < d) (hs : s+2*(p+q+r)=3*d)
    (hr : d+l ≤ p+q+r) :
    52*l+5 ≤ 23*d := by omega

theorem strictSpacing (d r : ℕ)
    (h : 52*r+5 ≤ 23*d ∨ (5 ≤ d ∧ r ≤ 2) ∨ (d=3 ∧ r=1)) :
    52*r < 23*d := by omega

end Shtuka.RootBudget
#print axioms Shtuka.RootBudget.divideOut
#print axioms Shtuka.RootBudget.conic
#print axioms Shtuka.RootBudget.exceptional
#print axioms Shtuka.RootBudget.localBound
#print axioms Shtuka.RootBudget.jointBound
#print axioms Shtuka.RootBudget.strictSpacing
