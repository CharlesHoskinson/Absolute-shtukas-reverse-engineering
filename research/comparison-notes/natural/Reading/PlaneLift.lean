import PlaneLift
import Formula

namespace PlaneLift

Theorem read_integral. ⟬∀ {R : Type*} [CommRing R] (l h u v : R) (k : ℕ)
    (_hp : IsCoprime l h) (_hz : h ^ k * u = l ^ k * v),
    h ^ k ∣ v⟭ is true.
Proof. By [exact @«integral»].

Theorem read_bounded. ⟬∀ (h v c b : ℤ) (k : ℕ) (_hp : 0 < h)
    (_hz : v = h ^ k * c) (_hv : |v| ≤ b * h ^ k),
    |c| ≤ b⟭ is true.
Proof. By [exact @«bounded»].

Theorem read_kernel. ⟬∀ (s t g k imageRank : ℕ)
    (_hs : s + g = k + 1) (_ht : t + g = 2*k + 1)
    (_hc : imageRank + g + 1 ≤ t),
    imageRank + 2 ≤ 2*s⟭ is true.
Proof. By [exact @«kernel»].

end PlaneLift
