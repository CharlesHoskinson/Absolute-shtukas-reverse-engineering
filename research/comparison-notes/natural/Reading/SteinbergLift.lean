import SteinbergLift
import Formula

namespace SteinbergLift

Theorem read_obstruction. ⟬∀ (G Q : Type) [Group G] [Group Q] (p : G → Q) (f : Q → ℤ)
    (g h : G) (_hp : ∀ a b, p (a*b) = p a * p b) (_hc : p g * p h = p h * p g),
    f (p h) - f (p (g*h)) + f (p g) = f (p g) - f (p (h*g)) + f (p h)⟭ is true.
Proof. By [exact @«obstruction»].

Theorem read_descent. ⟬∀ (G Q V : Type) [Group G] [Group Q] [AddCommGroup V]
    (p : G → Q) (b : G → G → V)
    (_hp : ∀ x y, p (x*y) = p x * p y)
    (_hd : ∀ x y z, b x y + b (x*y) z = b x (y*z) + b y z)
    (_hk : ∀ x k, p k = 1 → b x k = 0 ∧ b k x = 0)
    (x y r s : G) (_hx : p x = p r) (_hy : p y = p s),
    b x y = b r s⟭ is true.
Proof. By [exact @«descent»].

Theorem read_mixed. ⟬∀ (U B C X M Z : ℤ),
    (B+C)*X+U*M-B*X-C*X = U*M ∧ M*U+Z*C-C*Z = U*M⟭ is true.
Proof. By [exact @«mixed»].

end SteinbergLift
