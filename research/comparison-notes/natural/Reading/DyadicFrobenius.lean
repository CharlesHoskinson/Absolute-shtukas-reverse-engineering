import DyadicFrobenius
import Formula

namespace DyadicFrobenius
Theorem read_rankStep. For all e, d, t, prev, next : Real,
  if ⟬(2*e-d)*t⟭ ≤ ⟬2*prev⟭, then
  if ⟬e*t + 2*prev - (d-e)*t⟭ ≤ ⟬2*next⟭,
  then ⟬(2*e-d)*(2*t)⟭ ≤ ⟬2*next⟭.
Proof. By [exact @«rankStep»].

Theorem read_expensive. For all e, d, t, next : Real,
  if 0 ≤ t, then
  if ⟬3*e⟭ ≤ ⟬2*d⟭, then
  if ⟬e*t⟭ ≤ ⟬2*next⟭,
  then ⟬(2*e-d)*(2*t)⟭ ≤ ⟬2*next⟭.
Proof. By [exact @«expensive»].

Theorem read_price. For all e, d, N, total : Real,
  if ⟬(2*e-d)*(N-1)⟭ ≤ ⟬2*total⟭,
  then ⟬2*(e*(N-1)-total) + d⟭ ≤ ⟬N*d⟭.
Proof. By [exact @«price»].

Theorem read_ramifiedStep. For all a, b, c, x, y, D, t : Int,
  ⟬∀
    (_hs : b = a ^ 2 + D*x ^ 2) (_hs' : c = b ^ 2 + D*y ^ 2)
    (_hd : t ∣ b-a)
    (_he : 2 ∣ b+a)
    (_hx : t ∣ x)
    (_hy : t ∣ y)
    (_ht : 2 ∣ t),
    2*t ∣ c-b⟭ is true.
Proof. By [exact @«ramifiedStep»].

end DyadicFrobenius
