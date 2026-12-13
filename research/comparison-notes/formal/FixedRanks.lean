import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions

namespace FixedRanks
open Module

-- A generates U under the shift T. Each separate layer costs at most dim A.
theorem layers {K V : Type} [Field K] [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    (T : Module.End K V) (A U : Submodule K V) (h : U ≤ A ⊔ U.map T) (q : ℕ) :
    finrank K U ≤ q * finrank K A + finrank K (U.map (T ^ q)) := by
  induction q with
  | zero =>
    rw [Nat.zero_mul, Nat.zero_add]
    apply Submodule.finrank_mono
    exact fun x hx => ⟨x, hx, rfl⟩
  | succ q ih =>
    have e := Submodule.map_mono (f := T ^ q) h
    rw [Submodule.map_sup] at e
    have b := Submodule.finrank_mono e
    have d := Submodule.finrank_sup_add_finrank_inf_eq (A.map (T ^ q)) ((U.map T).map (T ^ q))
    have a := Submodule.finrank_map_le (T ^ q) A
    rw [pow_succ, Module.End.mul_eq_comp, Submodule.map_comp, Nat.succ_mul]
    omega

end FixedRanks
#print axioms FixedRanks.layers
