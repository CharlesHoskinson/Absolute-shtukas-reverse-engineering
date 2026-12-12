import SecondShadow
import Formula

namespace Shtuka.SecondShadow
Theorem read_transfer. For all l, h, u, p, q : Int,
  if ⟬q*(u-l)⟭ = ⟬p*(h-l)⟭,
  then ⟬q*u⟭ = ⟬p*h+(q-p)*l⟭.
Proof. By [(intros; linarith)].

Theorem read_reduced_factor. For all d, a, b, x, y, z : Int,
  if ⟬x*a+y*d⟭ = ⟬1⟭, then
  if ⟬a*b⟭ = ⟬d*z⟭,
  then ⟬b⟭ = ⟬d*(x*z+y*b)⟭.
Proof. By [exact @«reduced_factor»].

Theorem read_original_large. For all l, h, u, p, q, i, j, a, b : Int,
  if ⟬q*u⟭ = ⟬p*h+(q-p)*l⟭, then
  if ⟬j*u⟭ = ⟬i*h⟭, then
  if ⟬a*l+b*h⟭ = ⟬1⟭,
  then ⟬h⟭ ∣ ⟬j*(q-p)⟭.
Proof. By [exact @«original_large»].

Theorem read_separation. For all h, j, p, q : Int,
  if 0 < j, then
  if 0 < p, then
  if p < q, then
  if ⟬h⟭ ∣ ⟬j*(q-p)⟭,
  then ⟬h⟭ < ⟬j*q⟭.
Proof. By [exact @«separation»].

Theorem read_error_identity. For all t, y, f, v, ell : Real,
  if ⟬y⟭ = ⟬t+(1-t)*v⟭,
  then ⟬v*ell-1⟭ = ⟬(y-f)*ell + (f*ell-1) - t*(1-v)*ell⟭.
Proof. By [exact @«error_identity»].

end Shtuka.SecondShadow
