import DescentGain
import Formula

namespace Shtuka.DescentGain
Theorem read_tower. For all a, A, b, e, d, w, D : Int,
  if ⟬b*a⟭ = ⟬e*A⟭, then
  if ⟬d⟭ = ⟬w + e - 1⟭, then
  if ⟬D + b*(a-1)⟭ = ⟬A*d + A-1⟭,
  then ⟬D⟭ = ⟬A*w + b-1⟭.
Proof. By [exact @«tower»].

Theorem read_ceilings. For all N, h, q, r, b, j, t : Int,
  if ⟬h⟭ = ⟬N*q+r⟭, then
  if ⟬b*r-1⟭ = ⟬N*j+t⟭,
  then ⟬b*h-1⟭ = ⟬N*(b*q+j)+t⟭.
Proof. By [exact @«ceilings»].

Theorem read_correction. For all A, w, b, q, j, D : Int,
  if ⟬D⟭ = ⟬A*w+b-1⟭,
  then ⟬D + (b*q+j+1) - b*(q+1)⟭ = ⟬A*w+j⟭.
Proof. By [exact @«correction»].

Theorem read_bounds. For all N, r, b, j, t : Int,
  if 0 < N,
  then ⟬∀
    (_hr : 1 ≤ r) (_hr' : r ≤ N)
    (_hb : 1 ≤ b)
    (_ht : 0 ≤ t) (_ht' : t < N)
    (_hj : b*r-1 = N*j+t),
    0 ≤ j ∧ j ≤ b-1 ∧ (j = 0 ↔ b*r ≤ N)⟭ is true.
Proof. By [exact @«bounds»].

Theorem read_upper. For all A, a, b, e, w, j : Int,
  ⟬∀
    (_ha : 1 ≤ a)
    (_hA : 1 ≤ A)
    (_hb : 1 ≤ b)
    (_he : 1 ≤ e)
    (_h : b*a = e*A)
    (_hj : j ≤ b-1) (_ha' : A ≤ a),
    A*w + j ≤ A*(w+e-1)⟭ is true.
Proof. By [exact @«upper»].

Theorem read_quadratic. For all N, r, j, t : Int,
  ⟬∀
    (_hr : 1 ≤ r) (_hr' : r ≤ N)
    (_ht : 0 ≤ t) (_ht' : t < N)
    (_hj : 2*r-1 = N*j+t),
    j = if 2*r ≤ N then 0 else 1⟭ is true.
Proof. By [exact @«quadratic»].

end Shtuka.DescentGain
