import CMSeparation
import Formula

namespace Shtuka.CM
Theorem read_outer. For all l, h, u : Int,
  ⟬gap l h u ^ 2 - norm l h⟭ = ⟬8*(2*u ^ 2-u*(h+l)+l*h)⟭.
Proof. By [exact @«outer»].

Theorem read_middle. For all l, h, u : Int,
  ⟬gap l h u ^ 2 + norm l h⟭ = ⟬2*((h-l) ^ 2+4*u*(2*u-h-l))⟭.
Proof. By [exact @«middle»].

Theorem read_cancel_sq. For all q, x, a, b, c : Int,
  if ⟬a*q + b*x⟭ = ⟬1⟭, then
  if ⟬q⟭ ∣ ⟬c*x ^ 2⟭,
  then ⟬q⟭ ∣ ⟬c⟭.
Proof. By [exact @«cancel_sq»].

Theorem read_not_neg_square. For all l, h, u, q, a, b : Int,
  if 1 < q, then
  if ⟬a*q + b*(h-l)⟭ = ⟬1⟭, then
  if ⟬q⟭ ∣ ⟬u⟭,
  then ⟬gap l h u ^ 2⟭ ≠ ⟬-norm l h⟭.
Proof. By [exact @«not_neg_square»].

Theorem read_not_square. For all l, h, u, q, a, b : Int,
  if 1 < q, then
  if ⟬a*q + b*h⟭ = ⟬1⟭, then
  if ⟬q⟭ ∣ ⟬h-u⟭,
  then ⟬gap l h u ^ 2⟭ ≠ ⟬norm l h⟭.
Proof. By [exact @«not_square»].

Theorem read_band_bound. For all x, k, lo, hi, c, B : Real,
  if lo ≤ c, then
  if c ≤ hi, then
  if ⟬B⟭ ≤ ⟬|x + (lo+hi)/2*k|⟭,
  then ⟬B - (hi-lo)/2 * |k|⟭ ≤ ⟬|x + c*k|⟭.
Proof. By [exact @«band_bound»].

end Shtuka.CM
