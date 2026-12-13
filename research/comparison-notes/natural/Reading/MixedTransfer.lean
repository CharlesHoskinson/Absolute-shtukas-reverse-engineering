import MixedTransfer
import Formula

namespace MixedTransfer

Theorem read_obstruction. ⟬∀ (L : BitVec 7 → Bool)
    (add : ∀ m n, L (m ^^^ n) = Bool.xor (L m) (L n))
    (vanish : (L 78 = false ∧ L 95 = false) ∨
      (L 16 = false ∧ L 1 = false) ∨
      (L 78 = false ∧ L 31 = false ∧ L 64 = false) ∨
      (L 4 = false ∧ L 28 = false ∧ L 1 = false ∧ L 8 = false)), L 17 = false⟭ is true.
Proof. By [exact @«obstruction»].

end MixedTransfer
