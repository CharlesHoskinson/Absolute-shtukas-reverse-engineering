import GridCount
import Formula

namespace Shtuka.GridCount
Theorem read_edge. For all x, y, z, b, c, U, u, v, w : Int,
  if x ≠ 0, then
  if ⟬u-v⟭ = ⟬z*x*b⟭, then
  if ⟬u-w⟭ = ⟬x*y*c⟭, then
  if ⟬v-w⟭ = ⟬x*U⟭,
  then ⟬U⟭ = ⟬y*c-z*b⟭.
Proof. By [exact @«edge»].

Theorem read_perp. For all x, y, z, a, b, c, U, V, W : Int,
  ⟬∀ (_e : edges x y z a b c U V W), a*U+b*V+c*W = 0⟭ is true.
Proof. By [exact @«perp»].

Theorem read_eliminants. For all x, y, z, a, b, c, U, V, W : Int,
  ⟬∀ (_e : edges x y z a b c U V W), a*U+x*b*c = y*a*c-b*V ∧ x*b*c-a*U = c*W+z*a*b⟭ is true.
Proof. By [exact @«eliminants»].

Theorem read_support. For all x, y, z, a, b, c, U, V, W, p : Int,
  ⟬∀
    (_e : edges x y z a b c U V W),
    (p ∣ V → p ∣ y → p ∣ a*U+x*b*c) ∧ (p ∣ W → p ∣ z → p ∣ x*b*c-a*U)⟭ is true.
Proof. By [exact @«support»].

Theorem read_alternative. For all x, a, b, c, U : Int,
  if a ≠ 0, then
  if U ≠ 0,
  then ⟬a*U+x*b*c ≠ 0 ∨ x*b*c-a*U ≠ 0⟭ is true.
Proof. By [exact @«alternative»].

Theorem read_unique. ⟬∀ (x y z y' z' a b c U V W V' W' : ℤ)
    (_e : edges x y z a b c U V W)
    (_f : edges x y' z' a b c U V' W')
    (_ha : a ≠ 0)
    (_hb : b ≠ 0)
    (_hc : c ≠ 0)
    (_h : V = V' ∨ W = W'),
    y = y' ∧ z = z'⟭ is true.
Proof. By [exact @«unique»].

Theorem read_spacing. ⟬∀ (x y z x' y' z' a b c U V W r s : ℤ)
    (_e : edges x y z a b c U V W)
    (_f : edges x' y' z' a b c U V W)
    (_cop : r*U+s*V = 1),
    a ∣ x'-x⟭ is true.
Proof. By [exact @«spacing»].

end Shtuka.GridCount
