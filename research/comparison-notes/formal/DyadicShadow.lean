import Mathlib.NumberTheory.Multiplicity

namespace DyadicShadow

theorem excluded (a b : ℤ) (k : ℕ) (ha : ¬ 2 ∣ a) (hb : ¬ 2 ∣ b)
    (hk : ¬ 2 ∣ (k : ℤ)) :
    ¬ 8 ∣ a * (∑ i ∈ Finset.range k, a ^ i * (-b) ^ (k - 1 - i)) := by
  have h : (2 : ℤ) ∣ a - (-b) := by omega
  have hp : Prime (2 : ℤ) := Int.prime_two
  intro hd
  have hm := dvd_trans (show (2 : ℤ) ∣ 8 by decide) hd
  have hc := (hp.dvd_mul.mp hm).resolve_left ha
  have he := (dvd_geom_sum₂_iff_of_dvd_sub h).mp hc
  have hw := (hp.dvd_mul.mp he).resolve_left hk
  exact hb (by have := hp.dvd_of_dvd_pow hw; omega)

end DyadicShadow
#print axioms DyadicShadow.excluded
