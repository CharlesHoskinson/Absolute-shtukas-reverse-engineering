import StrictBoundary
import Formula

namespace Shtuka.StrictBoundary
variable {R G L : Type*} [CommRing R] [AddCommGroup G] [Module R G]
  [AddCommGroup L] [Module R L]
Theorem read_boundary_image. ⟬∀
    (f : G →ₗ[R] L)
    (z : G)
    (q : R)
    (w : L)
    (_hw : f z = q • w)
    (u : L →ₗ[R] R)
    (_hu : u w = 1)
    (b : R),
    (∃ v : L →ₗ[R] R, v (f z) = b) ↔ q ∣ b⟭ is true.
Proof. By [exact «boundary_image»].

Theorem read_kernel_lift. ⟬∀
    (f : G →ₗ[R] L)
    (z : G)
    (q : R)
    (w : L)
    (_hw : f z = q • w)
    (_cancel : ∀ a b : L, q • a = q • b → a = b)
    (r : R),
    (∃ y, f y = r • w) ↔ (∃ y, f (r • z - q • y) = 0)⟭ is true.
Proof. By [exact «kernel_lift»].

Theorem read_recovery. For all h, loss, err, bdy, mid, gain : Real,
  if ⟬6*bdy⟭ ≤ ⟬-5*h + err⟭, then
  if ⟬mid⟭ = ⟬bdy + gain⟭, then
  if ⟬-loss⟭ ≤ ⟬mid⟭,
  then ⟬5*h - err - 6*loss⟭ ≤ ⟬6*gain⟭.
Proof. By [(intros; linarith)].

end Shtuka.StrictBoundary
