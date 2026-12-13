import CubicRadical
import Formula
open UniqueFactorizationMonoid
namespace CubicRadical

Theorem read_recover. ⟬∀ n : ℕ, radical n * excess n = n⟭ is true.
Proof. By [exact @«recover»].

Theorem read_monotone. ⟬∀ a b : ℕ, a ∣ b → excess a ∣ excess b⟭ is true.
Proof. By [exact @«monotone»].

Theorem read_split. ⟬∀ a b : ℕ, Nat.Coprime a b → excess (a*b) = excess a * excess b⟭ is true.
Proof. By [exact @«split»].

Theorem read_cubic. ⟬∀ x z : ℕ, 4 ∣ x → Nat.Coprime 4 z → Nat.Coprime 3 z →
    Nat.Coprime x (3*z) → excess (4*x) * excess (4*z) = 8 * excess (x*(3*z))⟭ is true.
Proof. By [exact @«cubic»].

end CubicRadical
