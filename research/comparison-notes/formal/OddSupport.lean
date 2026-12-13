import Mathlib.NumberTheory.Multiplicity
import Mathlib.Tactic.Ring

namespace OddSupport

def cofactor (a b : ℤ) (k : ℕ) :=
  ∑ i ∈ Finset.range k, a ^ i * (-b) ^ (k - 1 - i)

theorem gaps (a b : ℤ) (k : ℕ) (hk : Odd k) :
    cofactor a b k * (a+b) = a^k+b^k := by
  simpa [cofactor, hk.neg_pow] using geom_sum₂_mul a (-b) k

theorem support (a b p : ℤ) (k : ℕ) (hd : p ∣ a+b) (he : p ∣ (k:ℤ)) :
    p ∣ cofactor a b k := by
  have h : p ∣ a - (-b) := by simpa using hd
  exact (dvd_geom_sum₂_iff_of_dvd_sub h).mpr (dvd_mul_of_dvd_left he _)

theorem node (a b : ℤ) (k : ℕ) (hk : Odd k) :
    a ∣ b^k - b*cofactor a b k ∧ b ∣ b^k - b*cofactor a b k := by
  have h := gaps a b k hk
  have hp : 0 < k := hk.pos
  constructor
  · rw [show b^k - b*cofactor a b k = a*cofactor a b k - a^k by
      calc
        _ = cofactor a b k * (a+b) - a^k - b*cofactor a b k := by rw [h]; ring
        _ = _ := by ring]
    exact dvd_sub (dvd_mul_right _ _) (dvd_pow_self _ hp.ne')
  · exact dvd_sub (dvd_pow_self _ hp.ne') (dvd_mul_right _ _)

end OddSupport
#print axioms OddSupport.gaps
#print axioms OddSupport.support
#print axioms OddSupport.node
