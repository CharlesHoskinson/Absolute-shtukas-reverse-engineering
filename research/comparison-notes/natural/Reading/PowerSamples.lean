import PowerSamples
import Formula

namespace Shtuka.PowerSamples
Theorem read_shiftPower. For all x, p : Int and n : Nat,
  ⟬p ^ 3 ∣ (x+p ^ 2) ^ (n+1)-x ^ (n+1)-p ^ 2*((n:ℤ)+1)*x ^ n⟭ is true.
Proof. By [exact @«shiftPower»].

Theorem read_chooseLift. For all p, a, b, y, t : Int,
  if p ≠ 0, then
  if ⟬¬p ∣ t⟭ is true, then
  if ⟬p ^ 3⟭ ∣ ⟬b-a-p ^ 2*t⟭,
  then ⟬¬p ^ 3 ∣ a-y ∨ ¬p ^ 3 ∣ b-y⟭ is true.
Proof. By [exact @«chooseLift»].

Theorem read_noZeroCollision. For all d, e, i, j : Int,
  ⟬∀ (_hd : Prime d) (_he : ¬d ∣ e) (_hi : ¬d ∣ i), e*i ≠ d*j⟭ is true.
Proof. By [exact @«noZeroCollision»].

Theorem read_oneClass. For all d, k, a, p, q, j, l : Int,
  ⟬∀
    (_hd : Prime d)
    (_hk : ¬d ∣ k)
    (_hp : a-d*j = k*(p-1))
    (_hq : a-d*l = k*(q-1)),
    d ∣ p-q⟭ is true.
Proof. By [exact @«oneClass»].

Theorem read_frequency. For all m, e, i, j : Int,
  if ⟬¬m ∣ e*(i-j)⟭ is true,
  then ⟬¬m ∣ e*i-e*j⟭ is true.
Proof. By [exact @«frequency»].

end Shtuka.PowerSamples
