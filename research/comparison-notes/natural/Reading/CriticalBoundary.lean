import CriticalBoundary
import Formula

namespace Shtuka.CriticalBoundary
Theorem read_last_digit. For all d, s, b : Int,
  if ⟬d-5⟭ ≤ ⟬s⟭, then
  if ⟬b+3⟭ ≤ ⟬d-s⟭,
  then b ≤ 2.
Proof. By [(intros; linarith)].

Theorem read_height_loss. For all a, t, m : Int,
  if a ≤ 0, then
  if ⟬t⟭ ≤ ⟬max m 6⟭,
  then ⟬a+t⟭ ≤ ⟬max m 6⟭.
Proof. By [(intros; linarith)].

Theorem read_deep_exact. For all t, m : Int,
  if m ≤ t, then
  if ⟬t⟭ ≤ ⟬max m 2⟭, then
  if 2 ≤ m,
  then t=m.
Proof. By [exact @«deep_exact»].

Theorem read_saturated_order. For all m, b : Int,
  ⟬b+m-min b m⟭ = ⟬max m b⟭.
Proof. By [exact @«saturated_order»].

Theorem read_critical_replacement. ⟬∀ {R : Type} [CommRing R] (x z u p r y : R)
    (_bottom : z-u*x = p*y),
    z-u*(x-p*r*z) = p*(y+u*r*z)⟭ is true.
Proof. By [exact @«critical_replacement»].

Theorem read_gap. For all n : Int,
  if 2 ≤ n,
  then ⟬n ^ 5-(n-2) ^ 5⟭ ≤ ⟬10*n ^ 4⟭.
Proof. By [exact @«gap»].

Theorem read_witness. For all j : Int,
  ⟬(5+242*j) ^ 5-(3+242*j) ^ 5⟭ = ⟬99 + 121 * (23 + 5440*j + 474320*j ^ 2 + 18740480*j ^ 3 + 283449760*j ^ 4)⟭.
Proof. By [(intros; ring)].

Theorem read_degree_bound. For all h, l, r, i, deg, error, c, cost : Real,
  if ⟬h⟭ = ⟬5*l⟭, then
  if ⟬r⟭ ≤ ⟬c+4*l+cost⟭, then
  if ⟬c⟭ ≤ ⟬i+cost⟭, then
  if ⟬deg⟭ ≤ ⟬r-h-i+error⟭,
  then ⟬deg⟭ ≤ ⟬-h/5+error+2*cost⟭.
Proof. By [(intros; linarith)].

Theorem read_sieve_margin. For all x : Real,
  if 3 ≤ x,
  then ⟬6*(100*x)+8*10000+2⟭ < ⟬1000000*x/36⟭.
Proof. By [(intros; linarith)].

Theorem read_stronger_degree. For all h, l, r, i, deg, error, c, cost : Real,
  if ⟬h⟭ = ⟬5*l⟭, then
  if ⟬r⟭ ≤ ⟬c+4*l-2*l/3+cost⟭, then
  if ⟬c⟭ ≤ ⟬i+cost⟭, then
  if ⟬deg⟭ ≤ ⟬r-h-i+error⟭,
  then ⟬deg⟭ ≤ ⟬-h/3+error+2*cost⟭.
Proof. By [(intros; linarith)].

end Shtuka.CriticalBoundary
