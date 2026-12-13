import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FlagDescent

theorem reflect (f n m : ℤ) (hf : 5 ≤ f) (hm : 0 < m) (h : n^2 < f*m*(n-m)) (hx : f*m < 2*n) :
    m < f*m-n ∧ f*m-n < n ∧ (f*m-n)^2 < f*m*((f*m-n)-m) := by
  have hn : m < n := by
    by_contra! he
    have ht : 0 < f*m := by nlinarith
    nlinarith [mul_nonpos_of_nonneg_of_nonpos ht.le (show n-m ≤ 0 by omega)]
  have e : (f*m-n-m)*(n-m) = f*m*(n-m)-n^2+m^2 := by ring
  have hd : m < f*m-n := by
    by_contra! hb
    nlinarith [mul_nonpos_of_nonpos_of_nonneg (show f*m-n-m ≤ 0 by omega) (sub_nonneg.mpr hn.le)]
  exact ⟨hd, by omega, by linarith [show (f*m-n)^2-f*m*((f*m-n)-m)=n^2-f*m*(n-m) by ring]⟩

theorem lowerDegree (f n m : ℤ) (hf : 6 ≤ f) (hm : 0 < m) (hn : 2*m ≤ n)
    (h : 2*n ≤ f*m) : n^2 < (f-1)*m*(n-m) := by
  have e : (f-1)*m*(n-m)-n^2 =
      (n-m)*(f*m-2*n) + (n-2*m)*(n-m) - m^2 := by ring
  have u : 6*m ≤ f*m := by nlinarith
  by_cases h3 : 3*m ≤ n
  · nlinarith [mul_nonneg (show 0 ≤ n-m by omega) (show 0 ≤ f*m-2*n by omega),
       mul_le_mul_of_nonneg_right h3 (show 0 ≤ n-m by omega)]
  · nlinarith [mul_nonneg (show 0 ≤ n-m by omega) (show 0 ≤ f*m-6*m by omega),
       mul_nonneg (show 0 ≤ n-2*m by omega) (show 0 ≤ 3*m-n by omega)]

theorem checkpoint (f m s d k : ℤ) (hm : 0 < m) (hs : 0 ≤ s) (ht : s < m)
    (hd : m ≤ d) (hD : d < (f-1)*m)
    (lo : k*m ≤ s+d-m) (hi : s+d-m < (k+1)*m) :
    0 ≤ k ∧ k ≤ f-2 ∧ 0 ≤ s+(f-1-k)*m-(f*m-d) ∧ s+(f-1-k)*m-(f*m-d) < m := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · by_contra! h; nlinarith
  · by_contra! h; nlinarith [mul_le_mul_of_nonneg_right (show f-1 ≤ k by omega) hm.le]
  · linarith
  · linarith

end FlagDescent
#print axioms FlagDescent.reflect
#print axioms FlagDescent.lowerDegree
#print axioms FlagDescent.checkpoint
