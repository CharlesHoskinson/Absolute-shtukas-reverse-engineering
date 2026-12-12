module

public import Mathlib.Algebra.Module.Torsion.Free
public import Mathlib.Algebra.Regular.SMul
public import Mathlib.LinearAlgebra.FreeModule.Basic
public import Mathlib.LinearAlgebra.Prod
public import Mathlib.LinearAlgebra.Quotient.Basic

/-!
# Kernel reduction equivalence at `j = 1`

For a linear localization map `f : G →ₗ[R] L` with `p`-regular codomain `L` (in particular, any
free `R`-module over an integral domain `R` with `p ≠ 0`) and an element `z₀ : G` satisfying
`f z₀ = p • w`, we prove that the defect exponent `m` of `w` modulo `range f` vanishes (`m = 0`,
equivalently `w ∈ range f`, equivalently `[w] = 0` in the `p`-saturation quotient `U ⧸ fG`) if and
only if the reduction `z₀ mod p` lies in the reduction (image modulo `p`) of `ker f`, denoted
`kerReduction f p = (LinearMap.ker f).map (modPMk R G p)`.

Crucially, `z₀ mod p` always lies in the kernel of the reduced map `modPKer f p = ker (f mod p)`
whenever `f z₀ = p • w`, so membership in `ker (f mod p)` cannot test `m = 0`. We characterize the
exact equality `kerReduction f p = modPKer f p` by the absence of `p`-torsion in `coker f`, prove a
general `j`-power lift equivalence matching `rounds/025/Result.md`, exhibit a concrete
counterexample showing `0 < kerReduction f p < modPKer f p` with `m = 1`, and instantiate the main
free-module theorem on concrete `m = 0` and `m = 1` witnesses.
-/
@[expose] public section
namespace Shtuka.KernelDigit

section General

variable {R G L : Type*} [CommRing R] [AddCommGroup G] [Module R G]
  [AddCommGroup L] [Module R L]

/-- The submodule `p • M = {p • x | x ∈ M}` of multiples of `p` in an `R`-module `M`. -/
def pSubmodule (R M : Type*) [CommRing R] [AddCommGroup M] [Module R M] (p : R) :
    Submodule R M :=
  LinearMap.range (p • (LinearMap.id : M →ₗ[R] M))

/-- The quotient `M ⧸ pM` representing reduction modulo `p`. -/
abbrev ModP (R M : Type*) [CommRing R] [AddCommGroup M] [Module R M] (p : R) : Type _ :=
  M ⧸ pSubmodule R M p

/-- The canonical reduction map `M →ₗ[R] M ⧸ pM`. -/
def modPMk (R M : Type*) [CommRing R] [AddCommGroup M] [Module R M] (p : R) :
    M →ₗ[R] ModP R M p :=
  (pSubmodule R M p).mkQ

/-- Membership in `pSubmodule R G p` is existence of a `p`-multiple preimage. -/
theorem mem_pSubmodule (p : R) (x : G) :
    x ∈ pSubmodule R G p ↔ ∃ y : G, p • y = x := by
  simp [pSubmodule]

/-- Every `R`-linear map `f : G →ₗ[R] L` sends `pG` into `pL`. -/
theorem pSubmodule_le_comap (f : G →ₗ[R] L) (p : R) :
    pSubmodule R G p ≤ (pSubmodule R L p).comap f := by
  rintro x ⟨y, rfl⟩
  exact ⟨f y, by simp⟩

/-- The induced reduced map `f mod p : G ⧸ pG →ₗ[R] L ⧸ pL`. -/
def modPMap (f : G →ₗ[R] L) (p : R) : ModP R G p →ₗ[R] ModP R L p :=
  (pSubmodule R G p).mapQ (pSubmodule R L p) f (pSubmodule_le_comap f p)

/-- The reduction modulo `p` of the integral kernel `ker f`: the image of `ker f` in `G ⧸ pG`. -/
def kerReduction (f : G →ₗ[R] L) (p : R) : Submodule R (ModP R G p) :=
  (LinearMap.ker f).map (modPMk R G p)

/-- The kernel of the reduced map `f mod p : G ⧸ pG →ₗ[R] L ⧸ pL`. -/
def modPKer (f : G →ₗ[R] L) (p : R) : Submodule R (ModP R G p) :=
  LinearMap.ker (modPMap f p)

/-- `z mod p` lies in the reduction of `ker f` iff `z ∈ ker f + pG`. -/
theorem mem_kerReduction_iff_sup (f : G →ₗ[R] L) (p : R) (z : G) :
    modPMk R G p z ∈ kerReduction f p ↔ z ∈ LinearMap.ker f ⊔ pSubmodule R G p := by
  constructor
  · rintro ⟨k, hk, hkz⟩
    have hsub : z - k ∈ pSubmodule R G p := (Submodule.Quotient.eq _).mp hkz.symm
    have hz : z = k + (z - k) := (add_sub_cancel k z).symm
    rw [hz]
    exact Submodule.add_mem_sup hk hsub
  · intro hz
    rcases Submodule.mem_sup.mp hz with ⟨k, hk, g, hg, rfl⟩
    refine ⟨k, hk, ?_⟩
    change (pSubmodule R G p).mkQ k = (pSubmodule R G p).mkQ (k + g)
    rw [map_add, show (pSubmodule R G p).mkQ g = 0 from (Submodule.Quotient.mk_eq_zero _).mpr hg,
      add_zero]

/-- `z mod p` lies in the reduction of `ker f` iff some `p`-multiple shift `z - p • y` lies in
`ker f`. -/
theorem mem_kerReduction_iff_exists_lift (f : G →ₗ[R] L) (p : R) (z : G) :
    modPMk R G p z ∈ kerReduction f p ↔ ∃ y : G, f (z - p • y) = 0 := by
  rw [mem_kerReduction_iff_sup]
  constructor
  · intro hz
    rcases Submodule.mem_sup.mp hz with ⟨k, hk, g, hg, rfl⟩
    rcases (mem_pSubmodule p g).mp hg with ⟨y, rfl⟩
    refine ⟨y, ?_⟩
    have hsub : k + p • y - p • y = k := add_sub_cancel_right k (p • y)
    rw [hsub]
    exact hk
  · rintro ⟨y, hy⟩
    have hz : z = (z - p • y) + p • y := (sub_add_cancel z (p • y)).symm
    rw [hz]
    exact Submodule.add_mem_sup hy ((mem_pSubmodule p (p • y)).mpr ⟨y, rfl⟩)

/-- The reduction of `ker f` is always contained in `ker (f mod p)`. -/
theorem kerReduction_le_modPKer (f : G →ₗ[R] L) (p : R) :
    kerReduction f p ≤ modPKer f p := by
  rintro x ⟨k, hk, rfl⟩
  change modPMap f p (Submodule.Quotient.mk k) = 0
  rw [modPMap, Submodule.mapQ_apply, LinearMap.mem_ker.mp hk]
  exact Submodule.Quotient.mk_zero _

/-- Whenever `f z₀ = p • w`, the reduced class `z₀ mod p` automatically lies in `ker (f mod p)`.
Hence `ker (f mod p)` cannot distinguish `m = 0` from `m = 1`. -/
theorem modPMk_mem_modPKer_of_smul (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) :
    modPMk R G p z₀ ∈ modPKer f p := by
  change modPMap f p (Submodule.Quotient.mk z₀) = 0
  rw [modPMap, Submodule.mapQ_apply, hw]
  exact (Submodule.Quotient.mk_eq_zero _).mpr ((mem_pSubmodule p (p • w)).mpr ⟨w, rfl⟩)

/-- The `p`-saturation `U = {x ∈ L | ∃ n, p^n • x ∈ range f}` of `range f` inside `L`. Over a DVR
with uniformizer `p` (such as `ℤ_p`), this is `(fG ⊗ ℚ_p) ∩ L`. -/
def pSaturation (f : G →ₗ[R] L) (p : R) : Submodule R L where
  carrier := {x : L | ∃ n : ℕ, p ^ n • x ∈ LinearMap.range f}
  add_mem' := by
    rintro x y ⟨nx, hx⟩ ⟨ny, hy⟩
    refine ⟨nx + ny, ?_⟩
    rw [smul_add, pow_add]
    refine Submodule.add_mem _ ?_ ?_
    · rw [mul_comm, mul_smul]
      exact Submodule.smul_mem _ _ hx
    · rw [mul_smul]
      exact Submodule.smul_mem _ _ hy
  zero_mem' := ⟨0, by simp⟩
  smul_mem' := by
    rintro r x ⟨n, hx⟩
    refine ⟨n, ?_⟩
    rw [smul_comm]
    exact Submodule.smul_mem _ _ hx

/-- The image `range f` viewed as a submodule of its `p`-saturation `pSaturation f p`. -/
def rangeInSaturation (f : G →ₗ[R] L) (p : R) : Submodule R (pSaturation f p) :=
  (LinearMap.range f).comap (pSaturation f p).subtype

/-- If `f z₀ = p^j • w`, then `w` lies in the `p`-saturation `U` of `range f`. -/
theorem mem_pSaturation_of_pow_smul (f : G →ₗ[R] L) (p : R) (j : ℕ) (z₀ : G) (w : L)
    (hw : f z₀ = p ^ j • w) :
    w ∈ pSaturation f p :=
  ⟨j, z₀, hw⟩

/-- The defect exponent `m`: the least `b : ℕ` with `p^b • w ∈ range f`, given `f z₀ = p^j • w`. -/
noncomputable def defectExp (f : G →ₗ[R] L) (p : R) (j : ℕ) (z₀ : G) (w : L)
    (hw : f z₀ = p ^ j • w) : ℕ :=
  @Nat.find (fun b ↦ p ^ b • w ∈ LinearMap.range f) (Classical.decPred _) ⟨j, z₀, hw⟩

/-- The `j = 1` defect exponent `m ∈ {0, 1}` given `f z₀ = p • w`. -/
noncomputable def defectExp1 (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) : ℕ :=
  defectExp f p 1 z₀ w (by simpa using hw)

/-- `0 ≤ m ≤ j` for `f z₀ = p^j • w`. -/
theorem defectExp_le (f : G →ₗ[R] L) (p : R) (j : ℕ) (z₀ : G) (w : L)
    (hw : f z₀ = p ^ j • w) :
    defectExp f p j z₀ w hw ≤ j :=
  @Nat.find_min' (fun b ↦ p ^ b • w ∈ LinearMap.range f) (Classical.decPred _) ⟨j, z₀, hw⟩ j
    ⟨z₀, hw⟩

/-- `p^b • w ∈ range f` iff `m ≤ b`. -/
theorem pow_smul_mem_range_iff_defectExp_le (f : G →ₗ[R] L) (p : R) (j : ℕ) (z₀ : G) (w : L)
    (hw : f z₀ = p ^ j • w) (b : ℕ) :
    p ^ b • w ∈ LinearMap.range f ↔ defectExp f p j z₀ w hw ≤ b := by
  constructor
  · intro hb
    exact @Nat.find_min' (fun n ↦ p ^ n • w ∈ LinearMap.range f) (Classical.decPred _)
      ⟨j, z₀, hw⟩ b hb
  · intro hle
    have hm : p ^ defectExp f p j z₀ w hw • w ∈ LinearMap.range f :=
      @Nat.find_spec (fun n ↦ p ^ n • w ∈ LinearMap.range f) (Classical.decPred _) ⟨j, z₀, hw⟩
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hle
    rw [add_comm, pow_add, mul_smul]
    exact Submodule.smul_mem _ _ hm

/-- In the saturation quotient `U ⧸ fG`, the class `[w]` is killed by `p^b` iff `m ≤ b`. -/
theorem pow_smul_mk_eq_zero_in_saturation_iff (f : G →ₗ[R] L) (p : R) (j : ℕ) (z₀ : G) (w : L)
    (hw : f z₀ = p ^ j • w) (b : ℕ) :
    p ^ b • (Submodule.Quotient.mk ⟨w, mem_pSaturation_of_pow_smul f p j z₀ w hw⟩ :
      pSaturation f p ⧸ rangeInSaturation f p) = 0 ↔
      defectExp f p j z₀ w hw ≤ b := by
  rw [← Submodule.Quotient.mk_smul, Submodule.Quotient.mk_eq_zero]
  exact pow_smul_mem_range_iff_defectExp_le f p j z₀ w hw b

/-- At `j = 1`, the defect exponent satisfies `m ≤ 1`. -/
theorem defectExp1_le_one (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L) (hw : f z₀ = p • w) :
    defectExp1 f p z₀ w hw ≤ 1 :=
  defectExp_le f p 1 z₀ w (by simpa using hw)

/-- At `j = 1`, `m = 0` iff `w ∈ range f`. -/
theorem defectExp1_eq_zero_iff_mem_range (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) :
    defectExp1 f p z₀ w hw = 0 ↔ w ∈ LinearMap.range f := by
  have h0 := pow_smul_mem_range_iff_defectExp_le f p 1 z₀ w (by simpa using hw) 0
  simpa [defectExp1] using h0.symm

/-- At `j = 1`, `m = 1` iff `w ∉ range f`. -/
theorem defectExp1_eq_one_iff_not_mem_range (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) :
    defectExp1 f p z₀ w hw = 1 ↔ w ∉ LinearMap.range f := by
  have hle : defectExp1 f p z₀ w hw ≤ 1 := defectExp1_le_one f p z₀ w hw
  rw [← defectExp1_eq_zero_iff_mem_range f p z₀ w hw]
  omega

/-- General `j`-power kernel reduction equivalence (`rounds/025/Result.md`): for `f z₀ = p^j • w`
and `p`-regular codomain `L`, `p^b • w ∈ range f` iff `p^b • z₀ mod p^j` lies in the reduction
modulo `p^j` of `ker f`. -/
theorem pow_smul_mem_range_iff_mem_kerReduction_pow (f : G →ₗ[R] L) (p : R) (j b : ℕ)
    (z₀ : G) (w : L) (hw : f z₀ = p ^ j • w) (hreg : IsSMulRegular L p) :
    p ^ b • w ∈ LinearMap.range f ↔
      modPMk R G (p ^ j) (p ^ b • z₀) ∈ kerReduction f (p ^ j) := by
  rw [mem_kerReduction_iff_exists_lift]
  constructor
  · rintro ⟨y, hy⟩
    refine ⟨y, ?_⟩
    rw [map_sub, map_smul, map_smul, hw, hy, smul_comm (p ^ b) (p ^ j), sub_self]
  · rintro ⟨y, hy⟩
    rw [map_sub, map_smul, map_smul, hw, smul_comm (p ^ b) (p ^ j), sub_eq_zero] at hy
    exact ⟨y, (hreg.pow j hy).symm⟩

/-- Exact `j = 1` range-to-kernel-reduction equivalence: for `f z₀ = p • w` and `p`-regular `L`,
`w ∈ range f` iff `z₀ mod p` lies in the reduction (image modulo `p`) of `ker f`. -/
theorem mem_range_iff_mem_kerReduction (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) :
    w ∈ LinearMap.range f ↔ modPMk R G p z₀ ∈ kerReduction f p := by
  have h := pow_smul_mem_range_iff_mem_kerReduction_pow f p 1 0 z₀ w (by simpa using hw) hreg
  rw [pow_one, pow_zero, one_smul, one_smul] at h
  exact h

/-- Exact `j = 1` defect equivalence: `m = 0` iff `z₀ mod p` lies in the reduction of `ker f`. -/
theorem defectExp1_eq_zero_iff_mem_kerReduction (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) :
    defectExp1 f p z₀ w hw = 0 ↔ modPMk R G p z₀ ∈ kerReduction f p := by
  rw [defectExp1_eq_zero_iff_mem_range, mem_range_iff_mem_kerReduction f p z₀ w hw hreg]

/-- Exact `j = 1` defect equivalence (complementary branch): `m = 1` iff `z₀ mod p` does not lie
in the reduction of `ker f`. -/
theorem defectExp1_eq_one_iff_not_mem_kerReduction (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) :
    defectExp1 f p z₀ w hw = 1 ↔ modPMk R G p z₀ ∉ kerReduction f p := by
  rw [defectExp1_eq_one_iff_not_mem_range, mem_range_iff_mem_kerReduction f p z₀ w hw hreg]

/-- Equivalent `U ⧸ fG` statement at `j = 1`: `[w] = 0` in `U ⧸ fG` iff `z₀ mod p` lies in the
reduction of `ker f`. -/
theorem mk_w_eq_zero_in_saturation_iff_mem_kerReduction (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) :
    (Submodule.Quotient.mk ⟨w, mem_pSaturation_of_pow_smul f p 1 z₀ w (by simpa using hw)⟩ :
      pSaturation f p ⧸ rangeInSaturation f p) = 0 ↔
      modPMk R G p z₀ ∈ kerReduction f p := by
  rw [Submodule.Quotient.mk_eq_zero]
  exact mem_range_iff_mem_kerReduction f p z₀ w hw hreg

/-- Functional primitivity (`∃ φ : G →ₗ[R] R, φ z₀ = 1`) at a non-unit `p` forces `z₀ mod p ≠ 0`. -/
theorem modPMk_ne_zero_of_primitive (p : R) (hp_nu : ¬ IsUnit p) (z₀ : G)
    (hprim : ∃ φ : G →ₗ[R] R, φ z₀ = 1) :
    modPMk R G p z₀ ≠ 0 := by
  rcases hprim with ⟨φ, hφ⟩
  intro hzero
  have hmem : z₀ ∈ pSubmodule R G p := (Submodule.Quotient.mk_eq_zero _).mp hzero
  rcases (mem_pSubmodule p z₀).mp hmem with ⟨y, hy⟩
  apply hp_nu
  have h1 : p * φ y = 1 := by
    calc
      p * φ y = φ (p • y) := by rw [map_smul, smul_eq_mul]
      _ = φ z₀ := by rw [hy]
      _ = 1 := hφ
  exact ⟨⟨p, φ y, h1, mul_comm p (φ y) ▸ h1⟩, rfl⟩

/-- Injective localization (`ker f = ⊥`) with `p`-primitive `z₀` forces `m = 1` at `j = 1`. -/
theorem defectExp1_eq_one_of_ker_eq_bot (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) (hz₀ : modPMk R G p z₀ ≠ 0)
    (hker : LinearMap.ker f = ⊥) :
    defectExp1 f p z₀ w hw = 1 := by
  rw [defectExp1_eq_one_iff_not_mem_kerReduction f p z₀ w hw hreg]
  rw [kerReduction, hker, Submodule.map_bot, Submodule.mem_bot]
  exact hz₀

/-- Whenever `m = 1` at `j = 1`, `z₀ mod p` witnesses the strict inclusion
`kerReduction f p < modPKer f p`. -/
theorem kerReduction_lt_modPKer_of_defectExp1_eq_one (f : G →ₗ[R] L) (p : R) (z₀ : G) (w : L)
    (hw : f z₀ = p • w) (hreg : IsSMulRegular L p) (hm : defectExp1 f p z₀ w hw = 1) :
    kerReduction f p < modPKer f p := by
  refine lt_of_le_of_ne (kerReduction_le_modPKer f p) ?_
  intro heq
  have hmem : modPMk R G p z₀ ∈ modPKer f p := modPMk_mem_modPKer_of_smul f p z₀ w hw
  rw [← heq] at hmem
  exact ((defectExp1_eq_one_iff_not_mem_kerReduction f p z₀ w hw hreg).mp hm) hmem

/-- Exact snake-lemma obstruction: for `p`-regular codomain `L`, the reduction of `ker f` equals
`ker (f mod p)` if and only if `coker f = L ⧸ range f` has no `p`-torsion. -/
theorem kerReduction_eq_modPKer_iff_coker_pTorsion_trivial (f : G →ₗ[R] L) (p : R)
    (hreg : IsSMulRegular L p) :
    kerReduction f p = modPKer f p ↔
      ∀ q : L ⧸ LinearMap.range f, p • q = 0 → q = 0 := by
  constructor
  · intro heq q hpq
    obtain ⟨w, rfl⟩ := Submodule.Quotient.mk_surjective _ q
    rw [← Submodule.Quotient.mk_smul, Submodule.Quotient.mk_eq_zero] at hpq
    rcases hpq with ⟨z₀, hw⟩
    have hmem : modPMk R G p z₀ ∈ kerReduction f p := by
      rw [heq]
      exact modPMk_mem_modPKer_of_smul f p z₀ w hw
    exact (Submodule.Quotient.mk_eq_zero _).mpr
      ((mem_range_iff_mem_kerReduction f p z₀ w hw hreg).mpr hmem)
  · intro htors
    refine le_antisymm (kerReduction_le_modPKer f p) ?_
    intro x hx
    obtain ⟨z₀, rfl⟩ := Submodule.Quotient.mk_surjective _ x
    have hfz₀ : f z₀ ∈ pSubmodule R L p := by
      exact (Submodule.Quotient.mk_eq_zero _).mp hx
    rcases (mem_pSubmodule p (f z₀)).mp hfz₀ with ⟨w, hw⟩
    have hw' : f z₀ = p • w := hw.symm
    have hpq : p • (Submodule.Quotient.mk w : L ⧸ LinearMap.range f) = 0 := by
      rw [← Submodule.Quotient.mk_smul, Submodule.Quotient.mk_eq_zero, ← hw']
      exact ⟨z₀, rfl⟩
    have hq0 : (Submodule.Quotient.mk w : L ⧸ LinearMap.range f) = 0 := htors _ hpq
    have hw_range : w ∈ LinearMap.range f := (Submodule.Quotient.mk_eq_zero _).mp hq0
    exact (mem_range_iff_mem_kerReduction f p z₀ w hw' hreg).mp hw_range

end General

section FreeLocalization

/-- Main bundled `j = 1` theorem for a localization map `f : G →ₗ[R] L` into a free `R`-module `L`
over an integral domain `R`, at a nonzero non-unit `p : R`, with functionally primitive `z₀` and
`f z₀ = p • w`. It simultaneously establishes:
1. `z₀ mod p ≠ 0` (primitivity ensures nontriviality modulo `p`);
2. `z₀ mod p ∈ ker (f mod p)` always holds (so `ker (f mod p)` cannot test `m = 0`);
3. `m = 0` iff `z₀ mod p` lies in the reduction (image modulo `p`) of `ker f`. -/
theorem kernel_digit_free
    {R G L : Type*} [CommRing R] [IsDomain R]
    [AddCommGroup G] [Module R G]
    [AddCommGroup L] [Module R L] [Module.Free R L]
    (f : G →ₗ[R] L) (p : R) (hp_ne : p ≠ 0) (hp_nu : ¬ IsUnit p)
    (z₀ : G) (w : L)
    (hprim : ∃ φ : G →ₗ[R] R, φ z₀ = 1)
    (hw : f z₀ = p • w) :
    modPMk R G p z₀ ≠ 0 ∧
    modPMk R G p z₀ ∈ modPKer f p ∧
    (defectExp1 f p z₀ w hw = 0 ↔ modPMk R G p z₀ ∈ kerReduction f p) := by
  have hreg : IsSMulRegular L p := IsSMulRegular.of_ne_zero hp_ne
  exact ⟨modPMk_ne_zero_of_primitive p hp_nu z₀ hprim,
    modPMk_mem_modPKer_of_smul f p z₀ w hw,
    defectExp1_eq_zero_iff_mem_kerReduction f p z₀ w hw hreg⟩

end FreeLocalization

section ControlsAndWitnesses

/-- Rank-2 negative-control map `f(x, y) = 3x + 3y` from `rounds/025/Result.md` (`j = 1, a = 1`,
`p = 3`). It has nontrivial `ker f` and nontrivial `kerReduction f 3`, yet `m = 1` and
`kerReduction f 3 < modPKer f 3`. -/
def counterexampleMap : (ℤ × ℤ) →ₗ[ℤ] ℤ :=
  (3 : ℤ) • LinearMap.fst ℤ ℤ ℤ + (3 : ℤ) • LinearMap.snd ℤ ℤ ℤ

/-- Rank-2 positive-witness map `f(x, y) = 3x + y` from `rounds/025/Result.md` (`j = 1, a = 0`,
`p = 3`), realizing `m = 0`. -/
def witnessMap : (ℤ × ℤ) →ₗ[ℤ] ℤ :=
  (3 : ℤ) • LinearMap.fst ℤ ℤ ℤ + LinearMap.snd ℤ ℤ ℤ

/-- `counterexampleMap (1, 0) = 3 • 1`. -/
theorem counterexampleMap_apply_z₀ : counterexampleMap (1, 0) = (3 : ℤ) • (1 : ℤ) := by
  simp [counterexampleMap]

/-- `witnessMap (1, 0) = 3 • 1`. -/
theorem witnessMap_apply_z₀ : witnessMap (1, 0) = (3 : ℤ) • (1 : ℤ) := by
  simp [witnessMap]

/-- Negative control against the mod-`p` kernel fallacy: for `f(x, y) = 3x + 3y` over `ℤ` at
`p = 3` and primitive `z₀ = (1, 0)` with `f z₀ = 3 • 1`, both `ker f` and `kerReduction f 3` are
nontrivial, yet `kerReduction f 3 < modPKer f 3`, `z₀ mod 3 ∈ modPKer f 3`,
`z₀ mod 3 ∉ kerReduction f 3`, and `defectExp1 = 1` (`m = 1 ≠ 0`). -/
theorem counterexample_modPKer_strictly_larger :
    LinearMap.ker counterexampleMap ≠ ⊥ ∧
    kerReduction counterexampleMap 3 ≠ ⊥ ∧
    kerReduction counterexampleMap 3 < modPKer counterexampleMap 3 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∈ modPKer counterexampleMap 3 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∉ kerReduction counterexampleMap 3 ∧
    defectExp1 counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀ = 1 := by
  have hreg : IsSMulRegular ℤ (3 : ℤ) := IsSMulRegular.of_ne_zero (by omega)
  have hker_ne : LinearMap.ker counterexampleMap ≠ ⊥ := by
    intro hbot
    have hk : ((1, -1) : ℤ × ℤ) ∈ LinearMap.ker counterexampleMap := by
      simp [counterexampleMap]
    rw [hbot, Submodule.mem_bot] at hk
    have h1 : (1 : ℤ) = 0 := congrArg Prod.fst hk
    omega
  have hred_ne : kerReduction counterexampleMap 3 ≠ ⊥ := by
    intro hbot
    have hk : ((1, -1) : ℤ × ℤ) ∈ LinearMap.ker counterexampleMap := by
      simp [counterexampleMap]
    have hmk : modPMk ℤ (ℤ × ℤ) 3 (1, -1) ∈ kerReduction counterexampleMap 3 :=
      ⟨(1, -1), hk, rfl⟩
    rw [hbot, Submodule.mem_bot] at hmk
    have hmem : ((1, -1) : ℤ × ℤ) ∈ pSubmodule ℤ (ℤ × ℤ) 3 :=
      (Submodule.Quotient.mk_eq_zero _).mp hmk
    rcases (mem_pSubmodule (3 : ℤ) ((1, -1) : ℤ × ℤ)).mp hmem with ⟨⟨u, v⟩, huv⟩
    have h1 : 3 * u = 1 := congrArg Prod.fst huv
    omega
  have hnot_range : (1 : ℤ) ∉ LinearMap.range counterexampleMap := by
    rintro ⟨⟨x, y⟩, hxy⟩
    simp [counterexampleMap] at hxy
    omega
  have hm1 : defectExp1 counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀ = 1 :=
    (defectExp1_eq_one_iff_not_mem_range counterexampleMap 3 (1, 0) 1
      counterexampleMap_apply_z₀).mpr hnot_range
  have hnot_red : modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∉ kerReduction counterexampleMap 3 :=
    (defectExp1_eq_one_iff_not_mem_kerReduction counterexampleMap 3 (1, 0) 1
      counterexampleMap_apply_z₀ hreg).mp hm1
  have hlt : kerReduction counterexampleMap 3 < modPKer counterexampleMap 3 :=
    kerReduction_lt_modPKer_of_defectExp1_eq_one counterexampleMap 3 (1, 0) 1
      counterexampleMap_apply_z₀ hreg hm1
  have hmem_modp : modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∈ modPKer counterexampleMap 3 :=
    modPMk_mem_modPKer_of_smul counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀
  exact ⟨hker_ne, hred_ne, hlt, hmem_modp, hnot_red, hm1⟩

/-- Concrete satisfiability witness instantiating `kernel_digit_free` on the `m = 0` branch:
free lattices `G = ℤ × ℤ` and `L = ℤ`, `p = 3`, `f(x, y) = 3x + y`, primitive `z₀ = (1, 0)`,
`w = 1`. -/
theorem witness_kernel_digit_m_eq_zero :
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ≠ 0 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∈ modPKer witnessMap 3 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∈ kerReduction witnessMap 3 ∧
    defectExp1 witnessMap 3 (1, 0) 1 witnessMap_apply_z₀ = 0 := by
  have hp_ne : (3 : ℤ) ≠ 0 := by omega
  have hp_nu : ¬ IsUnit (3 : ℤ) := by
    rw [Int.isUnit_iff]
    omega
  have hprim : ∃ φ : (ℤ × ℤ) →ₗ[ℤ] ℤ, φ (1, 0) = 1 :=
    ⟨LinearMap.fst ℤ ℤ ℤ, rfl⟩
  have hmain :=
    kernel_digit_free witnessMap (3 : ℤ) hp_ne hp_nu (1, 0) 1 hprim witnessMap_apply_z₀
  have hmem_range : (1 : ℤ) ∈ LinearMap.range witnessMap :=
    ⟨(0, 1), by simp [witnessMap]⟩
  have hm0 : defectExp1 witnessMap 3 (1, 0) 1 witnessMap_apply_z₀ = 0 :=
    (defectExp1_eq_zero_iff_mem_range witnessMap 3 (1, 0) 1 witnessMap_apply_z₀).mpr hmem_range
  exact ⟨hmain.1, hmain.2.1, hmain.2.2.mp hm0, hm0⟩

/-- Concrete satisfiability witness instantiating `kernel_digit_free` on the `m = 1` branch:
free lattices `G = ℤ × ℤ` and `L = ℤ`, `p = 3`, `f(x, y) = 3x + 3y`, primitive `z₀ = (1, 0)`,
`w = 1`. -/
theorem witness_kernel_digit_m_eq_one :
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ≠ 0 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∈ modPKer counterexampleMap 3 ∧
    modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∉ kerReduction counterexampleMap 3 ∧
    defectExp1 counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀ = 1 := by
  have hp_ne : (3 : ℤ) ≠ 0 := by omega
  have hp_nu : ¬ IsUnit (3 : ℤ) := by
    rw [Int.isUnit_iff]
    omega
  have hprim : ∃ φ : (ℤ × ℤ) →ₗ[ℤ] ℤ, φ (1, 0) = 1 :=
    ⟨LinearMap.fst ℤ ℤ ℤ, rfl⟩
  have hmain :=
    kernel_digit_free counterexampleMap (3 : ℤ) hp_ne hp_nu (1, 0) 1 hprim
      counterexampleMap_apply_z₀
  have hm1 : defectExp1 counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀ = 1 :=
    counterexample_modPKer_strictly_larger.2.2.2.2.2
  have hnot_red : modPMk ℤ (ℤ × ℤ) 3 (1, 0) ∉ kerReduction counterexampleMap 3 := by
    intro hmem
    have hm0 : defectExp1 counterexampleMap 3 (1, 0) 1 counterexampleMap_apply_z₀ = 0 :=
      hmain.2.2.mpr hmem
    omega
  exact ⟨hmain.1, hmain.2.1, hnot_red, hm1⟩

end ControlsAndWitnesses

end Shtuka.KernelDigit

#print axioms Shtuka.KernelDigit.mem_pSubmodule
#print axioms Shtuka.KernelDigit.pSubmodule_le_comap
#print axioms Shtuka.KernelDigit.mem_kerReduction_iff_sup
#print axioms Shtuka.KernelDigit.mem_kerReduction_iff_exists_lift
#print axioms Shtuka.KernelDigit.kerReduction_le_modPKer
#print axioms Shtuka.KernelDigit.modPMk_mem_modPKer_of_smul
#print axioms Shtuka.KernelDigit.mem_pSaturation_of_pow_smul
#print axioms Shtuka.KernelDigit.defectExp_le
#print axioms Shtuka.KernelDigit.pow_smul_mem_range_iff_defectExp_le
#print axioms Shtuka.KernelDigit.pow_smul_mk_eq_zero_in_saturation_iff
#print axioms Shtuka.KernelDigit.defectExp1_le_one
#print axioms Shtuka.KernelDigit.defectExp1_eq_zero_iff_mem_range
#print axioms Shtuka.KernelDigit.defectExp1_eq_one_iff_not_mem_range
#print axioms Shtuka.KernelDigit.pow_smul_mem_range_iff_mem_kerReduction_pow
#print axioms Shtuka.KernelDigit.mem_range_iff_mem_kerReduction
#print axioms Shtuka.KernelDigit.defectExp1_eq_zero_iff_mem_kerReduction
#print axioms Shtuka.KernelDigit.defectExp1_eq_one_iff_not_mem_kerReduction
#print axioms Shtuka.KernelDigit.mk_w_eq_zero_in_saturation_iff_mem_kerReduction
#print axioms Shtuka.KernelDigit.modPMk_ne_zero_of_primitive
#print axioms Shtuka.KernelDigit.defectExp1_eq_one_of_ker_eq_bot
#print axioms Shtuka.KernelDigit.kerReduction_lt_modPKer_of_defectExp1_eq_one
#print axioms Shtuka.KernelDigit.kerReduction_eq_modPKer_iff_coker_pTorsion_trivial
#print axioms Shtuka.KernelDigit.kernel_digit_free
#print axioms Shtuka.KernelDigit.counterexampleMap_apply_z₀
#print axioms Shtuka.KernelDigit.witnessMap_apply_z₀
#print axioms Shtuka.KernelDigit.counterexample_modPKer_strictly_larger
#print axioms Shtuka.KernelDigit.witness_kernel_digit_m_eq_zero
#print axioms Shtuka.KernelDigit.witness_kernel_digit_m_eq_one
