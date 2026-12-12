import PowerSaving
import Formula

namespace PowerSaving
Theorem read_eliminate. For all H, A, q, t, R, M, δ, x, E : Real,
  if ⟬q⟭ ≤ ⟬t + E⟭, then
  if ⟬q⟭ ≤ ⟬R - M + E⟭, then
  if ⟬R⟭ ≤ ⟬3*M⟭, then
  if ⟬R+δ⟭ ≤ ⟬A⟭, then
  if ⟬x⟭ ≤ ⟬R+M+2*δ-2*q+E⟭, then
  if ⟬6*t-33*x⟭ ≤ ⟬3*H-R⟭,
  then ⟬105*q ≤ 3*H+65*R+66*δ+72*E ∧ 213*q ≤ 6*H+132*A+147*E⟭ is true.
Proof. By [exact @«eliminate»].

Theorem read_saving. For all L, W, α : Real,
  if ⟬3⟭ < ⟬(2*L/3+1)*α⟭,
  then ⟬3+2*W*α⟭ < ⟬(L+3*W+3/2)*(2*α/3)⟭.
Proof. By [exact @«saving»].

Theorem read_diagonal. For all r, x, b, c, M : Real,
  if r ≤ M, then
  if c ≤ M,
  then ⟬r-x+b+max (r+c) (2*c)⟭ ≤ ⟬r+b+c+M-x⟭.
Proof. By [exact @«diagonal»].

end PowerSaving
