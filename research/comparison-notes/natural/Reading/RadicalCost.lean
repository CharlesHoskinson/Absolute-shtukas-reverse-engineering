import RadicalCost
import Formula

namespace Shtuka.RadicalCost
Theorem read_indexDvd. For all l, e, k, v : Int,
  ⟬∀ (_hl : Prime l) (_hk : ¬ l ∣ k) (_hv : e*k = l*v), l ∣ e⟭ is true.
Proof. By [exact @«indexDvd»].

Theorem read_differentWeight. For all l, e, f, δ : Real,
  if 0 ≤ l, then
  if l ≤ e, then
  if 0 ≤ f, then
  if ⟬e-1⟭ ≤ ⟬δ⟭,
  then ⟬(l-1)*(e*f)⟭ ≤ ⟬l*(δ*f)⟭.
Proof. By [exact @«differentWeight»].

Theorem read_newlySeen. For all l, x, u, t, j, o : Real,
  if 2 ≤ l, then
  if 0 ≤ u, then
  if ⟬(l-1)*x-l*u⟭ ≤ ⟬l*t⟭, then
  if o ≤ u, then
  if ⟬t⟭ ≤ ⟬(l-1)*(j+o)⟭,
  then ⟬x⟭ ≤ ⟬l*j+2*l*u⟭.
Proof. By [exact @«newlySeen»].

Theorem read_doubledPenalty. For all w, b, ε : Real,
  if ⟬b⟭ ≤ ⟬ε*w⟭,
  then ⟬(w-b)+2*b⟭ ≤ ⟬(1+ε)*w⟭.
Proof. By [(intros; linarith)].

Theorem read_meanBound. For all l, d, x, z, loss : Real,
  if 2 ≤ l, then
  if ⟬(l-1)*x-loss⟭ ≤ ⟬l*(l-1)*d*z⟭,
  then ⟬x⟭ ≤ ⟬l*d*z + loss/(l-1)⟭.
Proof. By [exact @«meanBound»].

Theorem read_quadraticDifference. For all u, v : Int,
  ⟬(u+v) ^ 2-4*(u*v)⟭ = ⟬(u-v) ^ 2⟭.
Proof. By [(intros; ring)].

end Shtuka.RadicalCost
