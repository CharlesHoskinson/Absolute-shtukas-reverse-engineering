import RootRectangle
import Formula

namespace RootRectangle

Theorem read_vertical. ⟬∀ {F : Type*} [Field F] (K : Subfield F) {x y z w : F},
    strip K x y z → strip K x y w → z - w ∈ K⟭ is true.
Proof. By [exact @«vertical»].

Theorem read_rectangle. ⟬∀ {F : Type*} [Field F] (K : Subfield F) {x y z a b u v : F},
    a ≠ 0 → b ≠ 0 →
    strip K x y z →
    strip K (x+a) y (z-a*v) →
    strip K x (y+b) (z+(x+u)*b) →
    strip K (x+a) (y+b) (z-a*v+(x+a+u)*b) →
    strip K (x+a) (y+b) (z+(x+u)*b-a*v) →
    a ∈ K ∧ b ∈ K ∧ y+v ∈ K ∧ x+u ∈ K⟭ is true.
Proof. By [exact @«rectangle»].

end RootRectangle
