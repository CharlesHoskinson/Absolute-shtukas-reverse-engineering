import Decoder
import Formula

namespace Decoder
open LinearMap
variable {K X V W : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup V] [Module K V] [AddCommGroup W] [Module K W]
  (S : X →ₗ[K] V) (T : X →ₗ[K] W)
Theorem read_obstruction. ⟬∀ (D : V →ₗ[K] W), range (T.comp (ker S).subtype) ≤ range (T - D.comp S)⟭ is true.
Proof. By [exact «obstruction» S T].

Theorem read_optimal. ⟬∃ D : V →ₗ[K] W, range (T - D.comp S) = range (T.comp (ker S).subtype)⟭ is true.
Proof. By [exact «optimal» S T].

end Decoder
