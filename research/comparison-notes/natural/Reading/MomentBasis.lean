import MomentBasis
import Formula

namespace Shtuka.MomentBasis
Theorem read_leading_minor. For all d, w, M : Int,
  if M ≤ d,
  then ⟬d+w-3⟭ < ⟬d+w+2*d-(2*M-1)⟭.
Proof. By [(intros; linarith)].

Theorem read_precision. For all M : Int,
  ⟬(2*M-3)-(2*M-1)⟭ > ⟬-3⟭.
Proof. By [(intros; linarith)].

Theorem read_shift_gap. For all M, i, r : Int,
  ⟬0 ≤ 1+min (M-1-i) r - min (M-i) r ∧ 1+min (M-1-i) r - min (M-i) r ≤ 1⟭ is true.
Proof. By [exact @«shift_gap»].

Theorem read_corrected_gap. For all M, r, l, e, f : Int,
  if 0 ≤ e, then
  if f ≤ 1,
  then ⟬1+min (M-2) (min r (l+1)+f) - min (M-1) (min r l+e)⟭ ≤ ⟬3⟭.
Proof. By [exact @«corrected_gap»].

Theorem read_two_column_loss. For all d, M, w, b, s : Int,
  if ⟬s⟭ = ⟬d-M⟭, then
  if ⟬d+w-(2*M-1)⟭ ≤ ⟬s+b⟭,
  then ⟬1+w-M⟭ ≤ ⟬b⟭.
Proof. By [(intros; linarith)].

Theorem read_correction. ⟬∀ {R : Type} [CommRing R] (a b u v : R), (a*(1+u)-v*b)+v*b=a*(1+u)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_degree_cancellation. For all logP, logI, logR, logB, logn, h, deg, cost : Real,
  if ⟬logP-cost⟭ ≤ ⟬logI⟭, then
  if ⟬logR⟭ ≤ ⟬logP+logB-logn+cost⟭, then
  if ⟬logB⟭ ≤ ⟬h-logn+cost⟭, then
  if ⟬deg⟭ ≤ ⟬logR-h-logI+cost⟭,
  then ⟬deg⟭ ≤ ⟬-2*logn+4*cost⟭.
Proof. By [(intros; linarith)].

Theorem read_total_degree. For all r, n, h, err, deg : Real,
  if ⟬h⟭ ≤ ⟬2*r*n+err⟭, then
  if ⟬deg⟭ ≤ ⟬-2*r*n+err⟭,
  then ⟬deg⟭ ≤ ⟬-h+2*err⟭.
Proof. By [(intros; linarith)].

end Shtuka.MomentBasis
