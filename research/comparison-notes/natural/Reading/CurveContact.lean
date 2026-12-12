import CurveContact
import Formula

namespace Shtuka.CurveContact
open Polynomial
variable {K : Type} [Field K]
Theorem read_wronskian. ⟬∀ (p l r : K[X]) (a : ℕ) (_h : p ^ a ∣ l-r), p ^ (a-1) ∣ derivative l*r-l*derivative r⟭ is true.
Proof. By [exact «wronskian»].

Theorem read_identity. ⟬∀ (l r u : K[X])
    (_hp : u*derivative l*r + (l+r-u)*derivative r*l = 0),
    l*r*derivative (l+r) = (l-u)*(derivative l*r-l*derivative r)⟭ is true.
Proof. By [exact «identity»].

Theorem read_multiplicity. ⟬∀ (p l r u q : K[X]) (a b c : ℕ)
    (_ha : p ^ a ∣ l-r)
    (_hb : p ^ b ∣ u+u-(l+r))
    (_hc : p ^ c ∣ l-u)
    (_hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (_hq : (u+u-(l+r))*derivative (l+r) = (l+r)*q)
    (_cop : IsCoprime p (l*r*(l+r))),
    p ^ (b+(c+(a-1))) ∣ q⟭ is true.
Proof. By [exact «multiplicity»].

Theorem read_contact. ⟬∀ (p l r u q : K[X]) (a b c n : ℕ)
    (_ha : p ^ a ∣ l-r)
    (_hb : p ^ b ∣ u+u-(l+r))
    (_hc : p ^ c ∣ l-u)
    (_hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (_hq : (u+u-(l+r))*derivative (l+r) = (l+r)*q)
    (_cop : IsCoprime p (l*r*(l+r)))
    (_hn : q ≠ 0)
    (_hs : (u+u-(l+r)).natDegree ≤ n)
    (_hh : (l+r).natDegree ≠ 0),
    (b+(c+(a-1)))*p.natDegree + 1 ≤ n⟭ is true.
Proof. By [exact «contact»].

Theorem read_shiftedWronskian. ⟬∀ (p l r : K[X])
    (z : K)
    (a : ℕ)
    (_h : p ^ a ∣ l-C z*(l+r)),
    p ^ (a-1) ∣ derivative l*r-l*derivative r⟭ is true.
Proof. By [exact «shiftedWronskian»].

Theorem read_shiftedContact. ⟬∀ (p l r u q : K[X]) (z y : K) (a b n : ℕ)
    (_ha : p ^ a ∣ l-C z*(l+r))
    (_hb : p ^ b ∣ u-C y*(l+r))
    (_hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (_hq : (u-C y*(l+r))*derivative (l+r) = (l+r)*q)
    (_cop : IsCoprime p (l*r*(l+r)))
    (_hn : q ≠ 0)
    (_hs : (u-C y*(l+r)).natDegree ≤ n)
    (_hh : (l+r).natDegree ≠ 0),
    (b+(a-1))*p.natDegree + 1 ≤ n⟭ is true.
Proof. By [exact «shiftedContact»].

end Shtuka.CurveContact
