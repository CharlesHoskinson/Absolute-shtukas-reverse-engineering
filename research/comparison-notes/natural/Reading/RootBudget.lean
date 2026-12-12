import RootBudget
import Formula

namespace Shtuka.RootBudget
Theorem read_divideOut. ⟬∀ {K : Type*} [CommRing K] (p q r i j k : K), (i*p*r)*(k*p*q)*j = p ^ 2*i*k*(j*q*r)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_conic. ⟬∀ {K : Type*} [CommRing K] (t z a : K)
    (_h : t*(1-z) = a*z*(z-t)),
    t*(1-z+a*z) = a*z ^ 2⟭ is true.
Proof. By [exact @«conic»].

Theorem read_exceptional. ⟬∀ {K : Type*} [CommRing K] (c z dc dz b : K)
    (_h : dc*(c-b+b*z)*(c+b*z) = -b*((c-b+2*b*z)*dz*c+b*z*(1-z)*dc)),
    c*(c-b+2*b*z)*(dc+b*dz) = 0⟭ is true.
Proof. By [exact @«exceptional»].

Theorem read_localBound. For all p, s, l, n₁, n₂, n₃, d, ε : Nat,
  if ⟬n₁+l⟭ ≤ ⟬p+s⟭, then
  if ⟬n₂+l+ε⟭ ≤ ⟬p+s⟭, then
  if ⟬n₃+l⟭ ≤ ⟬p+s⟭, then
  if ⟬4*p⟭ ≤ ⟬d+3*n₁+2*n₂+n₃⟭,
  then ⟬6*l+2*ε⟭ ≤ ⟬d+2*p+6*s⟭.
Proof. By [(intros; omega)].

Theorem read_jointBound. For all p, q, r, s, l, d, c : Nat,
  if ⟬6*l+2⟭ ≤ ⟬d+2*p+6*s⟭, then
  if ⟬6*l+2⟭ ≤ ⟬d+2*q+6*s⟭, then
  if ⟬6*l⟭ ≤ ⟬c+2*r+6*s⟭, then
  if c < d, then
  if ⟬s+2*(p+q+r)⟭ = ⟬3*d⟭, then
  if ⟬d+l⟭ ≤ ⟬p+q+r⟭,
  then ⟬52*l+5⟭ ≤ ⟬23*d⟭.
Proof. By [(intros; omega)].

Theorem read_strictSpacing. For all d, r : Nat,
  if ⟬52*r+5 ≤ 23*d ∨ (5 ≤ d ∧ r ≤ 2) ∨ (d=3 ∧ r=1)⟭ is true,
  then ⟬52*r⟭ < ⟬23*d⟭.
Proof. By [(intros; omega)].

end Shtuka.RootBudget
