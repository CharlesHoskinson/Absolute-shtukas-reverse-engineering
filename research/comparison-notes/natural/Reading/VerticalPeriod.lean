import VerticalPeriod
import Formula

namespace Shtuka.VerticalPeriod
variable {A B C D E P : Type} [AddCommGroup A] [AddCommGroup B]
  [AddCommGroup C] [AddCommGroup D] [AddCommGroup E] [AddCommGroup P]
Theorem read_liftPeriod. For all m : Nat,
  ⟬∀
    (thin : A →+ C)
    (change : B →+ C)
    (thickBoundary : B →+ D)
    (thinBoundary : C →+ E)
    (res : D →+ E)
    (ordinary : A →+ P)
    (period : C →+ P)
    (_exactness : ∀ c, thinBoundary c = 0 → ∃ a, thin a = c)
    (_weighted : ∀ b, thinBoundary (change b) = m • res (thickBoundary b))
    (_torsion : ∀ e : E, m • e = 0)
    (_compatible : ∀ a, period (thin a) = ordinary a)
    (b : B),
    ∃ a, ordinary a = period (change b)⟭ is true.
Proof. By [exact «liftPeriod»].

Theorem read_splitStep. ⟬∀
    (inc : A →+ B)
    (proj : B →+ C)
    (sec : C →+ B)
    (_exactness : ∀ b, proj b = 0 → ∃ a, inc a = b)
    (_rightInv : ∀ c, proj (sec c) = c)
    (b : B),
    ∃ a, b = inc a + sec (proj b)⟭ is true.
Proof. By [exact «splitStep»].

Theorem read_uniqueStep. ⟬∀
    (inc : A →+ B)
    (proj : B →+ C)
    (sec : C →+ B)
    (_inj : Function.Injective inc)
    (_zero : ∀ a, proj (inc a) = 0)
    (_rightInv : ∀ c, proj (sec c) = c) (a a' : A) (c c' : C)
    (_h : inc a + sec c = inc a' + sec c'),
    a = a' ∧ c = c'⟭ is true.
Proof. By [exact «uniqueStep»].

omit [AddCommGroup A] in
Theorem read_block. ⟬∀ {I : Type} [Fintype I]
    (x : I → I → P)
    (_off : ∀ l k, l ≠ k → x l k = 0)
    (strict : I → P)
    (_integral : ∀ k, ∑ l, x l k = strict k)
    (ordinary : A → I → P)
    (_lift : ∃ a, ∀ l, ordinary a l = ∑ k, x l k)
    (_forbidden : ∀ a, ordinary a ≠ strict),
    False⟭ is true.
Proof. By [exact «block»].

end Shtuka.VerticalPeriod
