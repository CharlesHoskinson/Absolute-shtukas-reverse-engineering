import Mathlib.Tactic.Ring

namespace MixedTransfer

/-- Each set of vanishing local symbols kills the sign plus seven functional. -/
theorem obstruction (L : BitVec 7 → Bool)
    (add : ∀ m n, L (m ^^^ n) = Bool.xor (L m) (L n))
    (vanish : (L 78 = false ∧ L 95 = false) ∨
      (L 16 = false ∧ L 1 = false) ∨
      (L 78 = false ∧ L 31 = false ∧ L 64 = false) ∨
      (L 4 = false ∧ L 28 = false ∧ L 1 = false ∧ L 8 = false)) : L 17 = false := by
  rcases vanish with ⟨a,b⟩ | ⟨a,b⟩ | ⟨a,b,c⟩ | ⟨a,b,c,d⟩
  · rw [show (17 : BitVec 7) = 78 ^^^ 95 by decide, add, a, b]
    rfl
  · rw [show (17 : BitVec 7) = 16 ^^^ 1 by decide, add, a, b]
    rfl
  · rw [show (17 : BitVec 7) = 78 ^^^ 31 ^^^ 64 by decide, add, add, a, b, c]
    rfl
  · rw [show (17 : BitVec 7) = 4 ^^^ 28 ^^^ 1 ^^^ 8 by decide, add, add, add, a, b, c, d]
    rfl

end MixedTransfer

#print axioms MixedTransfer.obstruction
