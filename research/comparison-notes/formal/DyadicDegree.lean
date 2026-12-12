import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace DyadicDegree

theorem overlap (r g s weight mass : ℝ) (hg : g ≤ r)
    (hs : r - g ≤ s) (hw : 0 ≤ weight) (hm : mass ≤ 2*weight) :
    mass*(r-g) ≤ 2*weight*s := by
  nlinarith [mul_le_mul_of_nonneg_right hm (sub_nonneg.mpr hg),
    mul_le_mul_of_nonneg_left hs hw]

theorem charge (r g b : ℝ) (hg : g ≤ r) (hb : 0 ≤ b) :
    g*b ≤ r*b := mul_le_mul_of_nonneg_right hg hb

theorem degree (e c d r P B H G : ℝ)
    (hc : 1 ≤ c) (he : 2*c ≤ e+1)
    (hb : B ≤ r*P) (hg : 2*B-r*P ≤ G)
    (hh : B+(c-1)*G-r*(c-e+d/2)*P ≤ H) :
    2*(e*B-H) ≤ r*d*P := by
  have h₁ := mul_le_mul_of_nonneg_left hg (sub_nonneg.mpr hc)
  have h₂ := mul_le_mul_of_nonneg_right he (sub_nonneg.mpr hb)
  linarith

theorem netLoss (e B H r d P : ℝ) (h : 2*(e*B-H) ≤ r*d*P) :
    r*d ≤ r*d*(P+1)-2*(e*B-H) := by linarith

#print axioms overlap
#print axioms charge
#print axioms degree
#print axioms netLoss
end DyadicDegree
