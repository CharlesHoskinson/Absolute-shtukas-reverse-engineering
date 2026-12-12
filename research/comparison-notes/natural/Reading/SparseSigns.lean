import SparseSigns
import Formula

namespace SparseSigns
Theorem read_dyadic. ⟬∀ (A B : ℕ → ℤ) (_step : ∀ n, B (n+1) = 2 * A n * B n) (n : ℕ), (2:ℤ) ^ n ∣ B n⟭ is true.
Proof. By [exact @«dyadic»].

Theorem read_squareStep. For all a, b, D, x, y, t : Int,
  if ⟬a - b⟭ = ⟬t*x⟭, then
  if ⟬a + b⟭ = ⟬2*y⟭,
  then ⟬a ^ 2 + D*(t*x) ^ 2 - b ^ 2⟭ = ⟬2*t*x*y+D*t ^ 2*x ^ 2⟭.
Proof. By [exact @«squareStep»].

Theorem read_extraction. For all L, h, l, B, E : Real,
  if ⟬h + l⟭ ≤ ⟬L + E + B/2⟭,
  then ⟬h + l - B/2 - E⟭ ≤ ⟬L⟭.
Proof. By [(intros; linarith)].

Theorem read_threshold. For all L, h, l, B, E : Real,
  if ⟬h + l⟭ ≤ ⟬L + E + B/2⟭, then
  if ⟬h/9⟭ ≤ ⟬h+l+E⟭,
  then ⟬2*h/9 - 2*L - 4*E⟭ ≤ ⟬B⟭.
Proof. By [(intros; linarith)].

end SparseSigns
namespace SparseSigns
Theorem read_pell. For all v, w : Int,
  ⟬(7*v+24*w) ^ 2 - 12*(2*v+7*w) ^ 2⟭ = ⟬v ^ 2-12*w ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_block. For all g, w : Int,
  if ⟬(2*g-1) ^ 2 - 12*w ^ 2⟭ = ⟬-3⟭,
  then ⟬4*(g ^ 3+1)⟭ = ⟬12*(g+1)*w ^ 2⟭.
Proof. By [exact @«block»].

Theorem read_endpoint. For all L, h, l, b, g, E : Real,
  if ⟬3*g⟭ ≤ ⟬2*h+E⟭, then
  if ⟬0⟭ ≤ ⟬l+g+E⟭, then
  if ⟬h+l⟭ ≤ ⟬L+b/2+E⟭,
  then ⟬h/3⟭ ≤ ⟬L + b/2 + 7*E/3⟭.
Proof. By [(intros; linarith)].

end SparseSigns
