module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Arithmetic consequences of the Gaussian expansion, grid and compact-shape bounds. -/
@[expose] public section
namespace Shtuka.GaussianGap

theorem support {K : Type*} [Field K] (B Y T scale unit k : K)
    (hB : B ≠ 0) (hY : Y ≠ 0) (hs : scale ≠ 0) (hu : unit ≠ 0)
    (hexp : scale*T = unit*k) :
    B*T*Y = 0 ↔ k = 0 := by
  constructor
  · intro h
    have ht := (mul_eq_zero.mp ((mul_eq_zero.mp h).resolve_right hY)).resolve_left hB
    rw [ht, mul_zero] at hexp
    exact (mul_eq_zero.mp hexp.symm).resolve_left hu
  · intro h
    rw [h,mul_zero] at hexp
    rw [(mul_eq_zero.mp hexp).resolve_left hs, mul_zero, zero_mul]

theorem depth (r n v : ℕ) (h : v = n*r+1) : 2*v = 2*n*r+2 := by
  rw [h]; ring

theorem fixedFraction (k H P C : ℝ) (h : H ≤ k*(P+C)) :
    H - k*C ≤ k*P := by nlinarith

theorem mesh (b a b' a' : ℤ) (ha : a ∣ a') (hne : b*a' ≠ b'*a) :
    a ∣ b*a'-b'*a ∧ b*a'-b'*a ≠ 0 := by
  exact ⟨dvd_sub (dvd_mul_of_dvd_right ha _) (dvd_mul_left _ _), sub_ne_zero.mpr hne⟩

theorem branch (x y k u v b d δ : ℝ)
    (h : k*(y-x) ≤ u-v) (hk : 2 ≤ k)
    (hu : u+x ≤ b+δ) (hv : b-δ ≤ v+y)
    (hd : d ≤ y-x) :
    (k-1)*d ≤ 2*δ := by
  nlinarith

theorem logGap (T U C m : ℝ) (h : m*T ≤ U+C) (hc : 2*C ≤ m*T) :
    m*T ≤ 2*U := by linarith

theorem translated (R M q δ : ℝ) (hm : 0 < M) (hq : 1 ≤ |q|)
    (h : |R-q*M| ≤ δ) : M ≤ |R|+δ := by
  have h1 : M ≤ |q*M| := by rw [abs_mul,abs_of_pos hm]; nlinarith
  have h2 : |q*M| ≤ |R| + |R-q*M| := by
    simpa only [sub_sub_cancel] using abs_sub R (R-q*M)
  linarith

end Shtuka.GaussianGap
#print axioms Shtuka.GaussianGap.support
#print axioms Shtuka.GaussianGap.depth
#print axioms Shtuka.GaussianGap.fixedFraction
#print axioms Shtuka.GaussianGap.mesh
#print axioms Shtuka.GaussianGap.branch
#print axioms Shtuka.GaussianGap.logGap
#print axioms Shtuka.GaussianGap.translated
