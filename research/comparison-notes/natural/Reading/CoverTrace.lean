import CoverTrace
import Formula

namespace Shtuka.CoverTrace
open Finset
variable {A I B J : Type} [AddCommGroup A] [Fintype I] [Fintype B] [Fintype J]
Theorem read_diagonal. ⟬∀ (x : I → I → A) (_off : ∀ l k, l ≠ k → x l k = 0) (k : I), ∑ l, x l k = x k k⟭ is true.
Proof. By [exact «diagonal»].

Theorem read_row. ⟬∀ (x : I → I → A) (_off : ∀ l k, l ≠ k → x l k = 0) (l : I), ∑ k, x l k = x l l⟭ is true.
Proof. By [exact «row»].

Theorem read_collapse. ⟬∀ [DecidableEq I]
    (x : B → J → I → A)
    (label : B → J → Option I)
    (_off : ∀ b j k, label b j ≠ some k → x b j k = 0)
    (k : I),
    ∑ b, ∑ j, x b j k = ∑ b, ∑ j, (if label b j = some k then ∑ i, x b j i else 0)⟭ is true.
Proof. By [exact «collapse»].

Theorem read_assemble. ⟬∀
    (x : B → I → I → A)
    (_off : ∀ b l k, l ≠ k → x b l k = 0)
    (period : I → A)
    (_integrate : ∀ k, ∑ b, ∑ l, x b l k = period k)
    (k : I),
    ∑ b, ∑ i, x b k i = period k⟭ is true.
Proof. By [exact «assemble»].

Theorem read_noLift. ⟬∀ {V : Type} [AddCommGroup V]
    (p : V →+ (I → A))
    (x : B → I → I → A)
    (_off : ∀ b l k, l ≠ k → x b l k = 0)
    (period : I → A)
    (_integrate : ∀ k, ∑ b, ∑ l, x b l k = period k)
    (v : B → V)
    (_unit : ∀ b k, p (v b) k = ∑ i, x b k i)
    (_obstruction : ∀ t, p t ≠ period),
    False⟭ is true.
Proof. By [exact «noLift»].

end Shtuka.CoverTrace
