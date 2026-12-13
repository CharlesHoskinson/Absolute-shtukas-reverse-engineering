import PellTrace
import Formula

namespace PellTrace
Theorem read_factor. For all q, m : Nat,
  if ⟬q⟭ ∣ ⟬2 * 3 ^ m⟭, then
  if 2 < q,
  then ⟬3⟭ ∣ ⟬q⟭.
Proof. By [exact @«factor»].

Theorem read_growth. For all t : Nat,
  ⟬∀ (q : ℕ → ℕ) (_ht : 3 ≤ t) (_hq : Traces t q) (i : ℕ), q i < q (i+1) ∧ 2 < q (i+1)⟭ is true.
Proof. By [exact @«growth»].

Theorem read_residue. For all t : Nat,
  ⟬∀ (q : ℕ → ℕ) (_ht : 3 ∣ t) (_hq : Traces t q) (i : ℕ), 3 ∣ q i ↔ 3 ∣ 2*i+1⟭ is true.
Proof. By [exact @«residue»].

Theorem read_square_mod. For all t : Nat,
  if ⟬¬3 ∣ t⟭ is true,
  then ⟬∃ k, t ^ 2 = 3*k + 1⟭ is true.
Proof. By [exact @«square_mod»].

Theorem read_even_excluded. For all t, u : Nat,
  if ⟬u + 2⟭ = ⟬t ^ 2⟭,
  then ⟬¬3 ∣ u⟭ is true.
Proof. By [exact @«even_excluded»].

Theorem read_trace_factor. For all t : Nat,
  ⟬∀ (q : ℕ → ℕ) (_hq : Traces t q) (i : ℕ) (_h : 3 ∣ t*q i), 3 ∣ t⟭ is true.
Proof. By [exact @«trace_factor»].

Theorem read_exception. For all t, m : Nat,
  ⟬∀
    (q : ℕ → ℕ)
    (_ht : 3 ≤ t)
    (_hq : Traces t q)
    (i : ℕ)
    (_hp : (2*i+1).Prime)
    (_he : t*q i = 2*3 ^ m),
    2*i+1 = 3 ∧ t = 3 ∧ m = 2⟭ is true.
Proof. By [exact @«exception»].

end PellTrace
