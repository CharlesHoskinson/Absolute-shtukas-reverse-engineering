import OrbitDifference
import Formula

namespace OrbitDifference

Theorem read_subtract. ⟬∀ {X : Type} (f g : X → ℚ) (x : X) (ts : List (X → X)),
    vanishes f x ts → vanishes g x ts →
    vanishes (fun y => f y - g y) x ts⟭ is true.
Proof. By [exact @«subtract»].

Theorem read_survive. ⟬∀ {X : Type} (x : X) (step : (X → ℚ) → (X → X) → X → ℚ),
    (∀ f T, step f T = f ∨ step f T = fun y => f (T y) - f y) →
    ∀ (ts : List (X → X)) (f : X → ℚ), vanishes f x ts → ts.foldl step f x = 0⟭ is true.
Proof. By [exact @«survive»].

Theorem read_escape. ⟬∀ s : ℕ, 0 < s → ∀ (d : ℕ → ℚ) (b : ℚ),
    d 0 ≤ s → 0 ≤ d (4*s) →
    (∀ i < 4*s, d (i+1) + 3/8*b ≤ d i) → b ≤ 2/3⟭ is true.
Proof. By [exact @«escape»].

end OrbitDifference
