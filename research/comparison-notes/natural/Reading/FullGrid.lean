import FullGrid
import Formula

namespace Shtuka.FullGrid
Theorem read_both. For all l, h, u, g : Int,
  if ⟬g⟭ ∣ ⟬(l-u)*(h-u)⟭, then
  if ⟬g⟭ ∣ ⟬(l-u)*u⟭, then
  if ⟬g⟭ ∣ ⟬(h-u)*u⟭,
  then ⟬g ∣ q4 l h u ∧ g ∣ q7 l h u⟭ is true.
Proof. By [exact @«both»].

Theorem read_square_end. For all r, s : Int,
  if ⟬¬ 2 ∣ s⟭ is true, then
  if ⟬4⟭ ∣ ⟬s+r⟭, then
  if ⟬4⟭ ∣ ⟬s*(s-r)⟭,
  then ⟬False⟭ is true.
Proof. By [exact @«square_end»].

Theorem read_reduced. For all d, p, q, h, a, b : Int,
  if d ≠ 0, then
  if ⟬a*d+b*h⟭ = ⟬1⟭, then
  if ⟬q7 (d*q) h (d*p)⟭ = ⟬0⟭,
  then ⟬(p-6*q)*h=d*p*(7*p-12*q) ∧ d ∣ p-6*q⟭ is true.
Proof. By [exact @«reduced»].

Theorem read_denominator. For all d, p, q, a, b : Int,
  if ⟬a*p+b*q⟭ = ⟬1⟭, then
  if ⟬d⟭ ∣ ⟬p-6*q⟭, then
  if ⟬q ≠ 1 → ∃ n : ℤ, 1 < n ∧ n ∣ q ∧ n ∣ d⟭ is true,
  then q = 1.
Proof. By [exact @«denominator»].

Theorem read_slope. For all l, h, p : Int,
  if 0 < l, then
  if 1 < p, then
  if ⟬250*l⟭ ≤ ⟬h⟭, then
  if ⟬h⟭ < ⟬256*l⟭, then
  if ⟬(p-6)*h⟭ = ⟬l*p*(7*p-12)⟭,
  then p = 31.
Proof. By [exact @«slope»].

Theorem read_last. For all l, h : Int,
  if ⟬(31-6)*h⟭ = ⟬l*31*(7*31-12)⟭, then
  if ⟬41 ∣ h → 41 ∣ 31*l⟭ is true, then
  if ⟬41 ∣ h → ¬ 41 ∣ l⟭ is true,
  then ⟬False⟭ is true.
Proof. By [exact @«last»].

end Shtuka.FullGrid
