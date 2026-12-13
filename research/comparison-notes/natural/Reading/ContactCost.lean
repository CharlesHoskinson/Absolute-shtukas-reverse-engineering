import ContactCost
import Formula

namespace ContactCost

Theorem read_necessary. ⟬∀ (s a b e : ℤ) (_ha : e < a) (_hs : s ≤ -a)
    (_h : -e ≤ s + max 0 b), a - e ≤ b⟭ is true.
Proof. By [exact @«necessary»].

Theorem read_sufficient. ⟬∀ (a b e : ℤ) (_ha : e < a)
    (_h : a - e ≤ b), 0 < b ∧ -e ≤ -a + max 0 b⟭ is true.
Proof. By [exact @«sufficient»].

end ContactCost
