import CMBridge
import Formula

namespace CMBridge
Theorem read_trace. ⟬∀ {R : Type*} [CommRing R] (z w : R) (_h : z*w=1) (n : ℕ), C (z+w) n = z ^ n+w ^ n⟭ is true.
Proof. By [exact @«trace»].

Theorem read_flat. ⟬∀ {p a v : ℝ} (_h : (a+p*v=0 ∧ v<0) ∨ (a-p*v=0 ∧ 0<v)), p*|v|=a⟭ is true.
Proof. By [exact @«flat»].

Theorem read_last_peak. ⟬∀ {p : ℝ} (_hp : 1 ≤ p), 1 < (10*p+12)*(4/(2*p-1))⟭ is true.
Proof. By [exact @«last_peak»].

end CMBridge
