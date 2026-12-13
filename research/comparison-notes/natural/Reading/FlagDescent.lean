import FlagDescent
import Formula

namespace FlagDescent

Theorem read_reflect. ⟬∀ f n m : ℤ, 5 ≤ f → 0 < m → n ^ 2 < f*m*(n-m) → f*m < 2*n →
    m < f*m-n ∧ f*m-n < n ∧ (f*m-n) ^ 2 < f*m*((f*m-n)-m)⟭ is true.
Proof. By [exact @«reflect»].

Theorem read_lowerDegree. ⟬∀ f n m : ℤ, 6 ≤ f → 0 < m → 2*m ≤ n →
    2*n ≤ f*m → n ^ 2 < (f-1)*m*(n-m)⟭ is true.
Proof. By [exact @«lowerDegree»].

Theorem read_checkpoint. ⟬∀ f m s d k : ℤ, 0 < m → 0 ≤ s → s < m →
    m ≤ d → d < (f-1)*m → k*m ≤ s+d-m → s+d-m < (k+1)*m →
    0 ≤ k ∧ k ≤ f-2 ∧ 0 ≤ s+(f-1-k)*m-(f*m-d) ∧ s+(f-1-k)*m-(f*m-d) < m⟭ is true.
Proof. By [exact @«checkpoint»].

end FlagDescent
