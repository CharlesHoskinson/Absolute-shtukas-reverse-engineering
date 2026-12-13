import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FiveCut

def tailDim (b s q : ℤ) := if q = 0 then b else b-(2*q-1)*s

theorem schedule (b s q : ℤ) (hs : 0 < s) (hb : 3*s ≤ 2*b)
    (lo : 4*s*q ≤ 2*b-s) (hi : 2*b-s < 4*s*(q+1)) :
    0 ≤ q ∧ 2*q*s < b ∧ 3*s ≤ 2*tailDim b s q ∧ 2*tailDim b s q < 7*s := by
  have hq : 0 ≤ q := by
    by_contra! hn
    linarith [mul_nonpos_of_nonneg_of_nonpos hs.le (show q+1 ≤ 0 by omega)]
  unfold tailDim
  split <;> refine ⟨hq, ?_, ?_, ?_⟩ <;> subst_vars <;> linarith

theorem smaller (h s : ℤ) (hs : 0 < s) (lo : 3*s ≤ 2*h) (hi : 2*h < 7*s) :
    s < h ∧ h^2 < 5*s*(h-s) := by
  constructor
  · omega
  · nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi.le)]

theorem outside (b s : ℤ) (hb : 0 < b) (hs : 2*b < 3*s) :
    (2*s+b)^2 < 5*s*(s+b) := by
  nlinarith [mul_pos (sub_pos.mpr hs) (show 0 < 3*s+5*b by omega)]

theorem mirrorIndex (q j : ℕ) (lo : q-1 ≤ j) (hi : j < 2*q-1) :
    2*q-2-j ≤ j ∧ (j=q-1 ∨ 2*q-2-j < q-1) ∧
    (j=q-1 ∨ (2*q-2-j)+1=2*q-2-(j-1)) := by omega

end FiveCut
#print axioms FiveCut.schedule
#print axioms FiveCut.smaller
#print axioms FiveCut.outside
#print axioms FiveCut.mirrorIndex
