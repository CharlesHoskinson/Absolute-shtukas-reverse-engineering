import OddSupport
import Formula
namespace OddSupport

Theorem read_gaps. ⟬∀ a b : ℤ, ∀ k : ℕ, Odd k →
    cofactor a b k * (a+b) = a ^ k+b ^ k⟭ is true.
Proof. By [exact @«gaps»].

Theorem read_support. ⟬∀ a b p : ℤ, ∀ k : ℕ, p ∣ a+b → p ∣ (k:ℤ) →
    p ∣ cofactor a b k⟭ is true.
Proof. By [exact @«support»].

Theorem read_node. ⟬∀ a b : ℤ, ∀ k : ℕ, Odd k →
    a ∣ b ^ k - b*cofactor a b k ∧ b ∣ b ^ k - b*cofactor a b k⟭ is true.
Proof. By [exact @«node»].

end OddSupport
