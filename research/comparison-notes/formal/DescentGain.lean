module

public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Integer arithmetic of the SC3 comparison. Different and lattice inputs are external. -/
@[expose] public section
namespace Shtuka.DescentGain

theorem tower (a A b e d w D : ℤ) (h : b*a = e*A)
    (hw : d = w + e - 1) (ht : D + b*(a-1) = A*d + A-1) :
    D = A*w + b-1 := by
  linear_combination ht + A * hw - h

theorem ceilings (N h q r b j t : ℤ) (hh : h = N*q+r)
    (hj : b*r-1 = N*j+t) :
    b*h-1 = N*(b*q+j)+t := by
  linear_combination b * hh + hj

theorem correction (A w b q j D : ℤ) (ht : D = A*w+b-1) :
    D + (b*q+j+1) - b*(q+1) = A*w+j := by
  linear_combination ht

theorem bounds (N r b j t : ℤ) (hn : 0 < N) (hr : 1 ≤ r) (hr' : r ≤ N)
    (hb : 1 ≤ b) (ht : 0 ≤ t) (ht' : t < N) (hj : b*r-1 = N*j+t) :
    0 ≤ j ∧ j ≤ b-1 ∧ (j = 0 ↔ b*r ≤ N) := by
  have lo : 1 ≤ b*r := by nlinarith
  have hi : b*r ≤ b*N := by nlinarith
  refine ⟨?_, ?_, ?_⟩
  · by_contra! h
    have : j ≤ -1 := by omega
    nlinarith
  · by_contra! h
    have : b ≤ j := by omega
    nlinarith
  · constructor
    · intro hz
      subst j
      nlinarith
    · intro h
      rcases lt_trichotomy j 0 with h'|h'|h'
      · have : j ≤ -1 := by omega
        nlinarith
      · exact h'
      · have : 1 ≤ j := by omega
        nlinarith

theorem upper (A a b e w j : ℤ) (ha : 1 ≤ a) (hA : 1 ≤ A) (hb : 1 ≤ b)
    (_he : 1 ≤ e) (h : b*a = e*A) (hj : j ≤ b-1) (ha' : A ≤ a) :
    A*w + j ≤ A*(w+e-1) := by
  have : b ≤ e := by
    by_contra! h'
    nlinarith
  nlinarith

theorem quadratic (N r j t : ℤ) (hr : 1 ≤ r) (hr' : r ≤ N)
    (ht : 0 ≤ t) (ht' : t < N) (hj : 2*r-1 = N*j+t) :
    j = if 2*r ≤ N then 0 else 1 := by
  have h := bounds N r 2 j t (by omega) hr hr' (by decide) ht ht' hj
  split <;> omega

end Shtuka.DescentGain
#print axioms Shtuka.DescentGain.tower
#print axioms Shtuka.DescentGain.ceilings
#print axioms Shtuka.DescentGain.correction
#print axioms Shtuka.DescentGain.bounds
#print axioms Shtuka.DescentGain.upper
#print axioms Shtuka.DescentGain.quadratic
