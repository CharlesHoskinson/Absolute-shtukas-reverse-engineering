import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.Algebra.Order.Ring.Abs
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace PlaneLift

theorem integral {R : Type*} [CommRing R] (l h u v : R) (k : ℕ)
    (hp : IsCoprime l h) (hz : h ^ k * u = l ^ k * v) :
    h ^ k ∣ v := by
  apply (hp.symm.pow_left (m := k) |>.pow_right (n := k)).dvd_of_dvd_mul_left
  exact ⟨u,hz.symm⟩

theorem bounded (h v c b : ℤ) (k : ℕ) (hp : 0 < h)
    (hz : v = h ^ k * c) (hv : |v| ≤ b * h ^ k) :
    |c| ≤ b := by
  have hk := pow_pos hp k
  rw [hz, abs_mul, abs_of_pos hk, mul_comm (h ^ k)] at hv
  exact le_of_mul_le_mul_right hv hk

theorem kernel (s t g k imageRank : ℕ)
    (hs : s + g = k + 1) (ht : t + g = 2*k + 1)
    (hc : imageRank + g + 1 ≤ t) :
    imageRank + 2 ≤ 2*s := by
  omega

end PlaneLift

#print axioms PlaneLift.integral
#print axioms PlaneLift.bounded
#print axioms PlaneLift.kernel
