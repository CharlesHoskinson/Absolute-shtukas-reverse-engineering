import PureDepth
import Formula

namespace Shtuka.PureDepth
variable {R B : Type*} [CommRing R] [AddCommGroup B] [Module R B]
Theorem read_remove_bottom. ⟬∀ (h w H Z : B) (a c q : R)
    (_x : H = (a*c) • h)
    (_y : Z = c • h + q • w),
    H - a • Z = -((a*q) • w)⟭ is true.
Proof. By [exact «remove_bottom»].

Theorem read_remove_mark. ⟬∀ (h w H Z : B) (a c q : R)
    (_x : H = a • h)
    (_y : Z = (c*a) • h + q • w),
    Z - c • H = q • w⟭ is true.
Proof. By [exact «remove_mark»].

Theorem read_minimum_depth. For all s, j, v : Int,
  if ⟬min s v⟭ < ⟬j⟭,
  then ⟬s+1⟭ ≤ ⟬s+j-min s v⟭.
Proof. By [(intros; linarith)].

Theorem read_digit_split. For all j, m, b : Int,
  if ⟬m⟭ = ⟬min b j⟭,
  then ⟬b⟭ = ⟬m + max 0 (b-j)⟭.
Proof. By [exact «digit_split»].

Theorem read_uniform_cost. For all h, d, k, x, e, cost : Real,
  if ⟬h⟭ = ⟬d*x⟭, then
  if ⟬(d-k)*(2*x-e)⟭ ≤ ⟬cost⟭, then
  if ⟬0⟭ ≤ ⟬k*e⟭,
  then ⟬2*h - 2*k*x - d*e⟭ ≤ ⟬cost⟭.
Proof. By [exact «uniform_cost»].

Theorem read_mixed_lower. For all a, b, v, j, m : Int,
  if ⟬max 0 (a-v)⟭ = ⟬max 0 (b-j)⟭, then
  if ⟬b-a⟭ ≤ ⟬m⟭,
  then ⟬min b j - v⟭ ≤ ⟬m⟭.
Proof. By [exact «mixed_lower»].

Theorem read_full_congruence. For all v, j, m, b, L : Int,
  if v < j, then
  if m = 0, then
  if ⟬min b j - v⟭ ≤ ⟬m⟭,
  then ⟬L-v⟭ ≤ ⟬L-b⟭.
Proof. By [exact «full_congruence»].

end Shtuka.PureDepth
