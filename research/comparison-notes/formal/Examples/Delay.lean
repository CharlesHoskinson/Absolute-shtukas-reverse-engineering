module

public import Mathlib.Data.Finset.Lattice.Fold
public import Mathlib.Data.ZMod.Basic
public import Mathlib.GroupTheory.QuotientGroup.Defs
public import Mathlib.NumberTheory.Padics.PadicVal.Basic
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.NormNum

/-! Cyclic delay formula and truncated `p`-adic valuation in finite quotients `ZMod (p ^ e)`,
formalizing the algebraic lift-delay criterion of `rounds/025/Finite.md`.

Arithmetic realization, cohomological identification of `A₀`, `B₀`, and `Q = B₀ / f(A₀)`,
and elementary-divisor decompositions of specific Selmer quotients are separate inputs. -/
@[expose] public section
namespace Shtuka.Delay

/-! ### Section 1: General abelian-group torsion lift congruence and ambiguity -/

/-- Changing the global lift `α` by `a₀ ∈ A₀` and the local free-quotient lift `y` by `b₀ ∈ B₀`
changes `τ = f α - p ^ j • y` by an element of `f(A₀) + p ^ j • B₀`, so its class in
`(B₀ / f(A₀)) / p ^ j (B₀ / f(A₀))` is independent of both lift choices. -/
theorem theta_well_defined {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (f : A →+ B) (A₀ : AddSubgroup A) (B₀ : AddSubgroup B) (p j : ℕ)
    {α α' : A} {y y' : B} {τ τ' : B₀}
    (hα : α' - α ∈ A₀) (hy : y' - y ∈ B₀)
    (hτ : (τ : B) = f α - p ^ j • y) (hτ' : (τ' : B) = f α' - p ^ j • y') :
    let K : AddSubgroup B₀ := (A₀.map f).comap B₀.subtype
    ∃ w : B₀ ⧸ K,
      QuotientAddGroup.mk' K τ' - QuotientAddGroup.mk' K τ = p ^ j • w := by
  intro K
  have hf_eq : f (α' - α) = (τ' : B) - (τ : B) + p ^ j • (y' - y) := by
    rw [map_sub, hτ', hτ, smul_sub]
    abel
  have hf_mem : f (α' - α) ∈ B₀ := by
    rw [hf_eq]
    exact B₀.add_mem (B₀.sub_mem τ'.2 τ.2) (B₀.nsmul_mem hy (p ^ j))
  let k : B₀ := ⟨f (α' - α), hf_mem⟩
  have hk : k ∈ K := ⟨α' - α, hα, rfl⟩
  let b : B₀ := ⟨-(y' - y), B₀.neg_mem hy⟩
  have hdiff : τ' - τ = k + p ^ j • b := by
    apply Subtype.ext
    change (τ' : B) - (τ : B) = f (α' - α) + p ^ j • (-(y' - y))
    rw [hf_eq, smul_neg]
    abel
  refine ⟨QuotientAddGroup.mk' K b, ?_⟩
  rw [← map_sub, hdiff, map_add, map_nsmul, QuotientAddGroup.mk'_apply,
    (QuotientAddGroup.eq_zero_iff k).mpr hk, zero_add]

/-- The torsion lift congruence `p ^ r • τ ∈ K + p ^ (j + r) • B₀` reduces equivalently to the
quotient divisibility condition `p ^ r • q ∈ p ^ (j + r) • Q` in `Q = B₀ / K`. -/
theorem torsion_congruence_iff_quotient {B₀ : Type*} [AddCommGroup B₀]
    (K : AddSubgroup B₀) (p j r : ℕ) (τ : B₀) :
    (∃ k ∈ K, ∃ b : B₀, p ^ r • τ = k + p ^ (j + r) • b) ↔
    (∃ u : B₀ ⧸ K, p ^ r • QuotientAddGroup.mk' K τ = p ^ (j + r) • u) := by
  constructor
  · rintro ⟨k, hk, b, h⟩
    refine ⟨QuotientAddGroup.mk' K b, ?_⟩
    rw [← map_nsmul, ← map_nsmul, h, map_add, QuotientAddGroup.mk'_apply,
      (QuotientAddGroup.eq_zero_iff k).mpr hk, zero_add]
  · rintro ⟨u, hu⟩
    obtain ⟨b, rfl⟩ := QuotientAddGroup.mk'_surjective K u
    rw [← map_nsmul, ← map_nsmul, QuotientAddGroup.mk'_eq_mk'] at hu
    obtain ⟨z, hz, h⟩ := hu
    refine ⟨-z, K.neg_mem hz, b, ?_⟩
    rw [← h]
    abel

/-- In any abelian group `Q`, the lift congruence `p ^ r • q ∈ p ^ (j + r) • Q` depends only on
the coset `q + p ^ j • Q`. -/
theorem lift_congruence_indep {Q : Type*} [AddCommGroup Q] (p j r : ℕ) {q q' w : Q}
    (h : q' - q = p ^ j • w) :
    (∃ u : Q, p ^ r • q = p ^ (j + r) • u) ↔ (∃ u : Q, p ^ r • q' = p ^ (j + r) • u) := by
  have hq' : q' = q + p ^ j • w := by rw [← h]; abel
  constructor
  · rintro ⟨u, hu⟩
    refine ⟨u + w, ?_⟩
    rw [hq', smul_add, hu, smul_add, Nat.add_comm j r, pow_add, mul_smul, mul_smul]
  · rintro ⟨u, hu⟩
    refine ⟨u - w, ?_⟩
    rw [hq', smul_add] at hu
    have hsub : p ^ r • q = p ^ (j + r) • u - p ^ r • (p ^ j • w) := eq_sub_of_add_eq hu
    rw [hsub, smul_sub, Nat.add_comm j r, pow_add, mul_smul, mul_smul]

/-- Persistence: if the torsion lift congruence holds at delay `r`, it holds at every `r' ≥ r`. -/
theorem lift_congruence_mono {Q : Type*} [AddCommGroup Q] (p j : ℕ) {r r' : ℕ} (hrr' : r ≤ r')
    {q : Q} (h : ∃ u : Q, p ^ r • q = p ^ (j + r) • u) :
    ∃ u : Q, p ^ r' • q = p ^ (j + r') • u := by
  obtain ⟨u, hu⟩ := h
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hrr'
  refine ⟨u, ?_⟩
  calc
    p ^ (r + d) • q = p ^ d • (p ^ r • q) := by rw [Nat.add_comm r d, pow_add, mul_smul]
    _ = p ^ d • (p ^ (j + r) • u) := by rw [hu]
    _ = p ^ (j + (r + d)) • u := by
      rw [← mul_smul, ← pow_add, show d + (j + r) = j + (r + d) by omega]

/-- Order-of-a-lift characterization (`Finite.md`): in any abelian group `Q`, the congruence
`p ^ r • q ∈ p ^ (j + r) • Q` holds if and only if the coset `q + p ^ j • Q` admits a lift
`q' ∈ Q` killed by `p ^ r`. -/
theorem lift_congruence_iff_exists_torsion_lift {Q : Type*} [AddCommGroup Q]
    (p j r : ℕ) (q : Q) :
    (∃ u : Q, p ^ r • q = p ^ (j + r) • u) ↔
    (∃ q' u : Q, q - q' = p ^ j • u ∧ p ^ r • q' = 0) := by
  constructor
  · rintro ⟨u, hu⟩
    refine ⟨q - p ^ j • u, u, by abel, ?_⟩
    rw [smul_sub, hu, ← mul_smul, ← pow_add, Nat.add_comm r j, sub_self]
  · rintro ⟨q', u, hsub, hkill⟩
    refine ⟨u, ?_⟩
    have hq : q = q' + p ^ j • u := by rw [← hsub]; abel
    rw [hq, smul_add, hkill, zero_add, ← mul_smul, ← pow_add, Nat.add_comm r j]

/-! ### Section 2: Truncated `p`-adic valuation in cyclic quotients `ZMod (p ^ e)` -/

/-- The truncated `p`-adic valuation on `ZMod (p ^ e)`: assigns `e` to `0` (explicitly handling
the zero case, unlike raw `padicValNat p 0 = 0`), and `padicValNat p τ.val` to nonzero `τ`. -/
def truncVal (p e : ℕ) (τ : ZMod (p ^ e)) : ℕ :=
  if τ = 0 then e else padicValNat p τ.val

@[simp]
theorem truncVal_zero (p e : ℕ) : truncVal p e 0 = e := by
  simp [truncVal]

@[simp]
theorem truncVal_exp_zero (p : ℕ) (τ : ZMod (p ^ 0)) : truncVal p 0 τ = 0 := by
  have : Subsingleton (ZMod (p ^ 0)) := by rw [Nat.pow_zero]; infer_instance
  rw [Subsingleton.elim τ 0, truncVal_zero]

theorem truncVal_lt_of_ne_zero {p : ℕ} (hp : 1 < p) {e : ℕ} {τ : ZMod (p ^ e)} (hτ : τ ≠ 0) :
    truncVal p e τ < e := by
  have : NeZero (p ^ e) := ⟨pow_ne_zero e (by omega)⟩
  rw [truncVal, ite_eq_right hτ]
  have hval_ne : τ.val ≠ 0 := (ZMod.val_eq_zero τ).not.mpr hτ
  have hval_lt : τ.val < p ^ e := ZMod.val_lt τ
  by_contra hge
  push Not at hge
  have hdvd : p ^ e ∣ τ.val :=
    (Nat.pow_dvd_iff_le_padicValNat (by omega) hval_ne).mpr hge
  exact absurd (Nat.le_of_dvd (Nat.pos_of_ne_zero hval_ne) hdvd) (not_le_of_gt hval_lt)

theorem truncVal_le {p : ℕ} (hp : 1 < p) (e : ℕ) (τ : ZMod (p ^ e)) :
    truncVal p e τ ≤ e := by
  by_cases hτ : τ = 0
  · rw [hτ, truncVal_zero]
  · exact (truncVal_lt_of_ne_zero hp hτ).le

theorem truncVal_eq_self_iff {p : ℕ} (hp : 1 < p) (e : ℕ) (τ : ZMod (p ^ e)) :
    truncVal p e τ = e ↔ τ = 0 := by
  constructor
  · intro h
    by_contra hτ
    exact (Nat.ne_of_lt (truncVal_lt_of_ne_zero hp hτ)) h
  · rintro rfl
    exact truncVal_zero p e

/-- Divisibility characterization of `truncVal`: for `k ≤ e`, `p ^ k ∣ τ.val ↔ k ≤ truncVal p e τ`.
In particular `truncVal p e τ` is the largest `k ≤ e` with `p ^ k ∣ τ.val` (matching `check.py`). -/
theorem pow_dvd_val_iff_le_truncVal {p : ℕ} (hp : 1 < p) {e k : ℕ} (hk : k ≤ e)
    (τ : ZMod (p ^ e)) :
    p ^ k ∣ τ.val ↔ k ≤ truncVal p e τ := by
  by_cases hτ : τ = 0
  · subst hτ
    simp [truncVal_zero, hk]
  · rw [truncVal, ite_eq_right hτ]
    exact Nat.pow_dvd_iff_le_padicValNat (by omega) ((ZMod.val_eq_zero τ).not.mpr hτ)

/-- Exact ideal-membership characterization in `ZMod (p ^ e)`: an element `τ` is divisible by
`p ^ k` in `ZMod (p ^ e)` if and only if `min k e ≤ truncVal p e τ`. -/
theorem exists_pow_mul_iff {p : ℕ} (hp : 1 < p) (e k : ℕ) (τ : ZMod (p ^ e)) :
    (∃ u : ZMod (p ^ e), τ = (p ^ k : ZMod (p ^ e)) * u) ↔ min k e ≤ truncVal p e τ := by
  have : NeZero (p ^ e) := ⟨pow_ne_zero e (by omega)⟩
  rw [← pow_dvd_val_iff_le_truncVal hp (min_le_right k e)]
  constructor
  · rintro ⟨u, rfl⟩
    have hmul : ((p ^ k : ZMod (p ^ e)) * u).val = (p ^ k * u.val) % p ^ e := by
      have hcast : ((p ^ k : ZMod (p ^ e)) * u) = ((p ^ k * u.val : ℕ) : ZMod (p ^ e)) := by
        simp
      rw [hcast, ZMod.val_natCast]
    rw [hmul, Nat.dvd_mod_iff (Nat.pow_dvd_pow p (min_le_right k e))]
    exact dvd_mul_of_dvd_left (Nat.pow_dvd_pow p (min_le_left k e)) u.val
  · intro hdvd
    by_cases hke : k ≤ e
    · rw [min_eq_left hke] at hdvd
      obtain ⟨c, hc⟩ := hdvd
      refine ⟨(c : ZMod (p ^ e)), ?_⟩
      have hcast : ((p ^ k * c : ℕ) : ZMod (p ^ e)) = τ := by
        rw [← hc, ZMod.natCast_zmod_val]
      simpa [Nat.cast_mul, Nat.cast_pow] using hcast.symm
    · have hek : e ≤ k := le_of_not_ge hke
      rw [min_eq_right hek] at hdvd
      have hval0 : τ.val = 0 := by
        by_contra hne
        exact absurd (Nat.le_of_dvd (Nat.pos_of_ne_zero hne) hdvd)
          (not_le_of_gt (ZMod.val_lt τ))
      have hτ0 : τ = 0 := (ZMod.val_eq_zero τ).mp hval0
      exact ⟨0, by simp [hτ0]⟩

/-- Multiplication by `p ^ r` shifts the truncated valuation by `r`, capped at `e`. -/
theorem truncVal_pow_mul {p : ℕ} (hp : 1 < p) (e r : ℕ) (τ : ZMod (p ^ e)) :
    truncVal p e ((p ^ r : ZMod (p ^ e)) * τ) = min e (truncVal p e τ + r) := by
  have : NeZero (p ^ e) := ⟨pow_ne_zero e (by omega)⟩
  set y : ZMod (p ^ e) := (p ^ r : ZMod (p ^ e)) * τ
  have hy_val : y.val = (p ^ r * τ.val) % p ^ e := by
    have hcast : y = ((p ^ r * τ.val : ℕ) : ZMod (p ^ e)) := by
      simp [y]
    rw [hcast, ZMod.val_natCast]
  have hiff : ∀ k ≤ e, k ≤ truncVal p e y ↔ k ≤ truncVal p e τ + r := by
    intro k hk
    rw [← pow_dvd_val_iff_le_truncVal hp hk, hy_val, Nat.dvd_mod_iff (Nat.pow_dvd_pow p hk)]
    by_cases hτ : τ = 0
    · subst hτ
      simp [truncVal_zero]
      omega
    · have hval_ne : τ.val ≠ 0 := (ZMod.val_eq_zero τ).not.mpr hτ
      have hmul_ne : p ^ r * τ.val ≠ 0 :=
        Nat.mul_ne_zero (pow_ne_zero r (by omega)) hval_ne
      rw [Nat.pow_dvd_iff_le_padicValNat (by omega) hmul_ne, padicValNat_base_pow_mul hp hval_ne r,
        truncVal, ite_eq_right hτ]
  apply Nat.le_antisymm
  · exact le_min (truncVal_le hp e y) ((hiff _ (truncVal_le hp e y)).mp le_rfl)
  · exact (hiff _ (min_le_left _ _)).mpr (min_le_right _ _)

/-- Multiplying by a unit in `ZMod (p ^ e)` leaves `truncVal` unchanged. -/
theorem truncVal_unit_mul {p : ℕ} (hp : 1 < p) (e : ℕ) (u : (ZMod (p ^ e))ˣ)
    (τ : ZMod (p ^ e)) :
    truncVal p e ((u : ZMod (p ^ e)) * τ) = truncVal p e τ := by
  have hiff : ∀ k ≤ e, k ≤ truncVal p e ((u : ZMod (p ^ e)) * τ) ↔ k ≤ truncVal p e τ := by
    intro k hk
    have h1 := exists_pow_mul_iff hp e k ((u : ZMod (p ^ e)) * τ)
    have h2 := exists_pow_mul_iff hp e k τ
    rw [min_eq_left hk] at h1 h2
    rw [← h1, ← h2]
    constructor
    · rintro ⟨w, hw⟩
      refine ⟨(u⁻¹ : (ZMod (p ^ e))ˣ) * w, ?_⟩
      calc
        τ = (u⁻¹ : (ZMod (p ^ e))ˣ) * ((u : ZMod (p ^ e)) * τ) := by simp
        _ = (u⁻¹ : (ZMod (p ^ e))ˣ) * ((p ^ k : ZMod (p ^ e)) * w) := by rw [hw]
        _ = (p ^ k : ZMod (p ^ e)) * ((u⁻¹ : (ZMod (p ^ e))ˣ) * w) := by ring
    · rintro ⟨w, hw⟩
      refine ⟨(u : ZMod (p ^ e)) * w, ?_⟩
      rw [hw]
      ring
  apply Nat.le_antisymm
  · exact (hiff _ (truncVal_le hp e _)).mp le_rfl
  · exact (hiff _ (truncVal_le hp e _)).mpr le_rfl

/-- An integer divisible by `p ^ e` (in particular `0`) has truncated valuation `e`. -/
theorem truncVal_intCast_of_dvd {p e : ℕ} {x : ℤ} (h : ((p ^ e : ℕ) : ℤ) ∣ x) :
    truncVal p e (x : ZMod (p ^ e)) = e := by
  have h0 : (x : ZMod (p ^ e)) = 0 := (ZMod.intCast_zmod_eq_zero_iff_dvd x (p ^ e)).mpr h
  rw [h0, truncVal_zero]

/-- For any nonzero integer `x`, the truncated valuation of `x mod p ^ e` is
`min e (padicValInt p x)`. -/
theorem truncVal_intCast_eq_min_padicValInt {p : ℕ} (hp : 1 < p) (e : ℕ) {x : ℤ} (hx : x ≠ 0) :
    truncVal p e (x : ZMod (p ^ e)) = min e (padicValInt p x) := by
  have : NeZero (p ^ e) := ⟨pow_ne_zero e (by omega)⟩
  set τ : ZMod (p ^ e) := (x : ZMod (p ^ e))
  have hsub : ((p ^ e : ℕ) : ℤ) ∣ (τ.val : ℤ) - x := by
    rw [← ZMod.intCast_zmod_eq_zero_iff_dvd, Int.cast_sub, Int.cast_natCast,
      ZMod.natCast_zmod_val, sub_self]
  have hiff : ∀ k ≤ e, k ≤ truncVal p e τ ↔ k ≤ padicValInt p x := by
    intro k hk
    have hke : ((p ^ k : ℕ) : ℤ) ∣ ((p ^ e : ℕ) : ℤ) :=
      Int.ofNat_dvd.mpr (Nat.pow_dvd_pow p hk)
    have hsub_k : ((p ^ k : ℕ) : ℤ) ∣ (τ.val : ℤ) - x := dvd_trans hke hsub
    rw [← pow_dvd_val_iff_le_truncVal hp hk, ← Int.ofNat_dvd,
      dvd_iff_dvd_of_dvd_sub hsub_k, Int.natCast_dvd, padicValInt,
      Nat.pow_dvd_iff_le_padicValNat (by omega) (Int.natAbs_ne_zero.mpr hx)]
  apply Nat.le_antisymm
  · exact le_min (truncVal_le hp e τ) ((hiff _ (truncVal_le hp e τ)).mp le_rfl)
  · exact (hiff _ (min_le_left _ _)).mpr (min_le_right _ _)

/-- Unified `ℕ∞` truncation formula covering BOTH `x = 0` (`emultiplicity = ⊤`) and `x ≠ 0`:
`(truncVal p e (x : ZMod (p ^ e)) : ℕ∞) = min (e : ℕ∞) (emultiplicity (p : ℤ) x)`. -/
theorem truncVal_intCast_eq_min_emultiplicity {p : ℕ} (hp : 1 < p) (e : ℕ) (x : ℤ) :
    (truncVal p e (x : ZMod (p ^ e)) : ℕ∞) = min (e : ℕ∞) (emultiplicity (p : ℤ) x) := by
  by_cases hx : x = 0
  · subst hx
    simp [truncVal_zero]
  · have hem : emultiplicity (p : ℤ) x = (padicValInt p x : ℕ∞) := by
      rw [emultiplicity_eq_coe]
      constructor
      · rw [← Nat.cast_pow, Int.natCast_dvd, padicValInt]
        exact (Nat.pow_dvd_iff_le_padicValNat (by omega) (Int.natAbs_ne_zero.mpr hx)).mpr le_rfl
      · rw [← Nat.cast_pow, Int.natCast_dvd, padicValInt,
          Nat.pow_dvd_iff_le_padicValNat (by omega) (Int.natAbs_ne_zero.mpr hx)]
        omega
    rw [hem, truncVal_intCast_eq_min_padicValInt hp e hx]
    rcases le_total e (padicValInt p x) with hle | hle
    · rw [min_eq_left hle, min_eq_left (Nat.cast_le.mpr hle)]
    · rw [min_eq_right hle, min_eq_right (Nat.cast_le.mpr hle)]

/-- The truncated valuation of `p ^ k` in `ZMod (p ^ e)` is `min e k`. -/
theorem truncVal_natCast_pow {p : ℕ} (hp : 1 < p) (e k : ℕ) :
    truncVal p e ((p ^ k : ℕ) : ZMod (p ^ e)) = min e k := by
  have hx : ((p ^ k : ℕ) : ℤ) ≠ 0 := Nat.cast_ne_zero.mpr (pow_ne_zero k (by omega))
  have hcast : (((p ^ k : ℕ) : ℤ) : ZMod (p ^ e)) = ((p ^ k : ℕ) : ZMod (p ^ e)) := by simp
  rw [← hcast, truncVal_intCast_eq_min_padicValInt hp e hx]
  simp [padicValInt, padicValNat_base_pow hp]

/-- The multiplicative identity `1` in `ZMod (p ^ e)` always has truncated valuation `0`
(for `e ≥ 1` since `p ∤ 1`, and for `e = 0` since `0 = e`). -/
theorem truncVal_one {p : ℕ} (hp : 1 < p) (e : ℕ) :
    truncVal p e (1 : ZMod (p ^ e)) = 0 := by
  have h := truncVal_natCast_pow hp e 0
  simpa using h

/-- Representative invariance (`Finite.md`): changing `τ` by a multiple of `p ^ j` preserves
`min j (truncVal p e τ)`. -/
theorem min_truncVal_eq_of_sub_mem {p : ℕ} (hp : 1 < p) {e j : ℕ} {τ τ' u : ZMod (p ^ e)}
    (h : τ' - τ = (p ^ j : ZMod (p ^ e)) * u) :
    min j (truncVal p e τ') = min j (truncVal p e τ) := by
  have hτ' : τ' = τ + (p ^ j : ZMod (p ^ e)) * u := by rw [← h]; ring
  have hiff : ∀ k ≤ min j e, k ≤ truncVal p e τ' ↔ k ≤ truncVal p e τ := by
    intro k hk
    have hkj : k ≤ j := le_trans hk (min_le_left j e)
    have hke : k ≤ e := le_trans hk (min_le_right j e)
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hkj
    have h1 := exists_pow_mul_iff hp e k τ'
    have h2 := exists_pow_mul_iff hp e k τ
    rw [min_eq_left hke] at h1 h2
    rw [← h1, ← h2]
    constructor
    · rintro ⟨w, hw⟩
      refine ⟨w - (p ^ d : ZMod (p ^ e)) * u, ?_⟩
      have hpow : (p ^ (k + d) : ZMod (p ^ e)) =
          (p ^ k : ZMod (p ^ e)) * (p ^ d : ZMod (p ^ e)) := by
        rw [pow_add]
      rw [hτ', hpow] at hw
      calc
        τ = (τ + (p ^ k : ZMod (p ^ e)) * (p ^ d : ZMod (p ^ e)) * u) -
            (p ^ k : ZMod (p ^ e)) * ((p ^ d : ZMod (p ^ e)) * u) := by ring
        _ = (p ^ k : ZMod (p ^ e)) * w -
            (p ^ k : ZMod (p ^ e)) * ((p ^ d : ZMod (p ^ e)) * u) := by rw [hw]
        _ = (p ^ k : ZMod (p ^ e)) * (w - (p ^ d : ZMod (p ^ e)) * u) := by ring
    · rintro ⟨w, hw⟩
      refine ⟨w + (p ^ d : ZMod (p ^ e)) * u, ?_⟩
      rw [hτ', hw, pow_add]
      ring
  have hle1 : min j (truncVal p e τ') ≤ min j e := min_le_min_left j (truncVal_le hp e τ')
  have hle2 : min j (truncVal p e τ) ≤ min j e := min_le_min_left j (truncVal_le hp e τ)
  apply Nat.le_antisymm
  · exact le_min (min_le_left _ _) ((hiff _ hle1).mp (min_le_right _ _))
  · exact le_min (min_le_left _ _) ((hiff _ hle2).mpr (min_le_right _ _))

/-- Values `truncVal p e τ < min j e` are independent of the representative lifting
`θ ∈ Q / p ^ j Q`. -/
theorem truncVal_eq_of_sub_mem_of_lt {p : ℕ} (hp : 1 < p) {e j : ℕ} {τ τ' u : ZMod (p ^ e)}
    (h : τ' - τ = (p ^ j : ZMod (p ^ e)) * u) (hlt : truncVal p e τ < min j e) :
    truncVal p e τ' = truncVal p e τ := by
  have hmin := min_truncVal_eq_of_sub_mem hp h
  omega

/-! ### Section 3: Exact cyclic delay formula in `ZMod (p ^ e)` -/

/-- Exact cyclic lift delay in `ZMod (p ^ e)` (`Finite.md`):
`e - truncVal p e τ` when `truncVal p e τ < j`, and `0` otherwise. -/
def cyclicDelay (p e j : ℕ) (τ : ZMod (p ^ e)) : ℕ :=
  if truncVal p e τ < j then e - truncVal p e τ else 0

/-- Exact first strict finite level `n_min = j + cyclicDelay p e j τ`. -/
def cyclicMinLevel (p e j : ℕ) (τ : ZMod (p ^ e)) : ℕ :=
  j + cyclicDelay p e j τ

@[simp]
theorem cyclicDelay_zero (p e j : ℕ) : cyclicDelay p e j 0 = 0 := by
  simp [cyclicDelay, truncVal_zero]

@[simp]
theorem cyclicMinLevel_zero (p e j : ℕ) : cyclicMinLevel p e j 0 = j := by
  simp [cyclicMinLevel]

@[simp]
theorem cyclicDelay_exp_zero (p j : ℕ) (τ : ZMod (p ^ 0)) : cyclicDelay p 0 j τ = 0 := by
  simp [cyclicDelay]

@[simp]
theorem cyclicDelay_j_zero (p e : ℕ) (τ : ZMod (p ^ e)) : cyclicDelay p e 0 τ = 0 := by
  simp [cyclicDelay]

/-- Equivalent form matching `Finite.md`: only `truncVal p e τ < min e j` contributes a positive
delay. -/
theorem cyclicDelay_eq_ite_min {p : ℕ} (hp : 1 < p) (e j : ℕ) (τ : ZMod (p ^ e)) :
    cyclicDelay p e j τ = if truncVal p e τ < min e j then e - truncVal p e τ else 0 := by
  have hle := truncVal_le hp e τ
  simp only [cyclicDelay]
  split_ifs <;> omega

theorem cyclicDelay_le_exp (p e j : ℕ) (τ : ZMod (p ^ e)) : cyclicDelay p e j τ ≤ e := by
  simp only [cyclicDelay]
  split_ifs <;> omega

theorem cyclicMinLevel_le (p e j : ℕ) (τ : ZMod (p ^ e)) : cyclicMinLevel p e j τ ≤ j + e := by
  exact Nat.add_le_add_left (cyclicDelay_le_exp p e j τ) j

/-- Zero-delay characterization (`Finite.md`): `cyclicDelay p e j τ = 0` iff `τ ∈ p ^ j • Q`. -/
theorem cyclicDelay_eq_zero_iff {p : ℕ} (hp : 1 < p) (e j : ℕ) (τ : ZMod (p ^ e)) :
    cyclicDelay p e j τ = 0 ↔ ∃ u : ZMod (p ^ e), τ = (p ^ j : ZMod (p ^ e)) * u := by
  rw [exists_pow_mul_iff hp e j τ, cyclicDelay_eq_ite_min hp e j τ]
  have hle := truncVal_le hp e τ
  split_ifs <;> omega

theorem cyclicMinLevel_eq_iff {p : ℕ} (hp : 1 < p) (e j : ℕ) (τ : ZMod (p ^ e)) :
    cyclicMinLevel p e j τ = j ↔ ∃ u : ZMod (p ^ e), τ = (p ^ j : ZMod (p ^ e)) * u := by
  rw [cyclicMinLevel, Nat.add_eq_left, cyclicDelay_eq_zero_iff hp e j τ]

/-- Changing `τ` within its coset modulo `p ^ j` leaves `cyclicDelay` unchanged. -/
theorem cyclicDelay_congr_of_sub_mem {p : ℕ} (hp : 1 < p) {e j : ℕ} {τ τ' u : ZMod (p ^ e)}
    (h : τ' - τ = (p ^ j : ZMod (p ^ e)) * u) :
    cyclicDelay p e j τ' = cyclicDelay p e j τ := by
  have hmin := min_truncVal_eq_of_sub_mem hp h
  have h1 := truncVal_le hp e τ'
  have h2 := truncVal_le hp e τ
  simp only [cyclicDelay]
  split_ifs <;> omega

/-- Multiplying by a unit in `ZMod (p ^ e)` leaves `cyclicDelay` unchanged (`Finite.md` line 36). -/
theorem cyclicDelay_unit_mul {p : ℕ} (hp : 1 < p) (e j : ℕ) (u : (ZMod (p ^ e))ˣ)
    (τ : ZMod (p ^ e)) :
    cyclicDelay p e j ((u : ZMod (p ^ e)) * τ) = cyclicDelay p e j τ := by
  simp [cyclicDelay, truncVal_unit_mul hp]

/-- **Main cyclic delay theorem** (`Finite.md`): in `ZMod (p ^ e)`, a strict lift at delay `r`
exists (`p ^ r * τ ∈ p ^ (j + r) * ZMod (p ^ e)`) if and only if `cyclicDelay p e j τ ≤ r`.
Covers the zero case `τ = 0`, trivial exponent `e = 0`, `j = 0`, and all truncated valuations. -/
theorem cyclic_lift_iff {p : ℕ} (hp : 1 < p) (e j r : ℕ) (τ : ZMod (p ^ e)) :
    (∃ u : ZMod (p ^ e), (p ^ r : ZMod (p ^ e)) * τ = (p ^ (j + r) : ZMod (p ^ e)) * u) ↔
    cyclicDelay p e j τ ≤ r := by
  rw [exists_pow_mul_iff hp e (j + r) ((p ^ r : ZMod (p ^ e)) * τ), truncVal_pow_mul hp e r τ]
  simp only [cyclicDelay]
  split_ifs <;> omega

/-- Additive-group (`nsmul`) form of `cyclic_lift_iff`. -/
theorem cyclic_lift_nsmul_iff {p : ℕ} (hp : 1 < p) (e j r : ℕ) (τ : ZMod (p ^ e)) :
    (∃ u : ZMod (p ^ e), (p ^ r) • τ = (p ^ (j + r)) • u) ↔ cyclicDelay p e j τ ≤ r := by
  simpa [nsmul_eq_mul, Nat.cast_pow] using cyclic_lift_iff hp e j r τ

/-- Level form (`n = j + r`, `n ≥ j`): a strict lift at precision `n` exists iff
`cyclicMinLevel p e j τ ≤ n`. -/
theorem cyclic_minLevel_iff {p : ℕ} (hp : 1 < p) (e j n : ℕ) (τ : ZMod (p ^ e)) (hn : j ≤ n) :
    (∃ u : ZMod (p ^ e), (p ^ (n - j) : ZMod (p ^ e)) * τ = (p ^ n : ZMod (p ^ e)) * u) ↔
    cyclicMinLevel p e j τ ≤ n := by
  have hjn : j + (n - j) = n := Nat.add_sub_of_le hn
  have h := cyclic_lift_iff hp e j (n - j) τ
  rw [hjn] at h
  rw [h, cyclicMinLevel]
  omega

/-- Exact minimality of `cyclicDelay`: a lift exists at `r = cyclicDelay p e j τ` and fails at
every strictly smaller `r < cyclicDelay p e j τ`. -/
theorem cyclic_lift_exact_minimality {p : ℕ} (hp : 1 < p) (e j : ℕ) (τ : ZMod (p ^ e)) :
    (∃ u : ZMod (p ^ e),
      (p ^ cyclicDelay p e j τ : ZMod (p ^ e)) * τ =
        (p ^ cyclicMinLevel p e j τ : ZMod (p ^ e)) * u) ∧
    ∀ r < cyclicDelay p e j τ,
      ¬ ∃ u : ZMod (p ^ e), (p ^ r : ZMod (p ^ e)) * τ = (p ^ (j + r) : ZMod (p ^ e)) * u := by
  constructor
  · exact (cyclic_lift_iff hp e j (cyclicDelay p e j τ) τ).mpr le_rfl
  · intro r hr h
    exact (not_le_of_gt hr) ((cyclic_lift_iff hp e j r τ).mp h)

/-- Order-of-a-lift form in `ZMod (p ^ e)`: `cyclicDelay p e j τ ≤ r` iff the coset
`τ + p ^ j * ZMod (p ^ e)` contains an element `τ'` killed by `p ^ r`. -/
theorem cyclic_torsion_lift_iff {p : ℕ} (hp : 1 < p) (e j r : ℕ) (τ : ZMod (p ^ e)) :
    (∃ τ' u : ZMod (p ^ e),
      τ - τ' = (p ^ j : ZMod (p ^ e)) * u ∧ (p ^ r : ZMod (p ^ e)) * τ' = 0) ↔
    cyclicDelay p e j τ ≤ r := by
  rw [← cyclic_lift_nsmul_iff hp e j r τ, lift_congruence_iff_exists_torsion_lift]
  simp [nsmul_eq_mul, Nat.cast_pow]

/-! ### Section 4: Elementary divisor product formula and diagonal cancellation -/

/-- Product delay across cyclic components `∏ i ∈ s, ZMod (p ^ e i)`:
`max ({0} ∪ {e_i - v_i : v_i < j})`. -/
def prodDelay {ι : Type*} (p j : ℕ) (s : Finset ι) (e : ι → ℕ)
    (τ : ∀ i, ZMod (p ^ e i)) : ℕ :=
  s.sup (fun i ↦ cyclicDelay p (e i) j (τ i))

/-- First strict level `n_min = j + prodDelay p j s e τ` for a finite product of cyclic
quotients. -/
def prodMinLevel {ι : Type*} (p j : ℕ) (s : Finset ι) (e : ι → ℕ)
    (τ : ∀ i, ZMod (p ^ e i)) : ℕ :=
  j + prodDelay p j s e τ

@[simp]
theorem prodDelay_zero {ι : Type*} (p j : ℕ) (s : Finset ι) (e : ι → ℕ) :
    prodDelay p j s e (fun _ ↦ 0) = 0 := by
  simp [prodDelay]

theorem prodDelay_le_expord {ι : Type*} (p j : ℕ) (s : Finset ι) (e : ι → ℕ)
    (τ : ∀ i, ZMod (p ^ e i)) :
    prodDelay p j s e τ ≤ s.sup e := by
  apply Finset.sup_le
  intro i hi
  exact le_trans (cyclicDelay_le_exp p (e i) j (τ i)) (Finset.le_sup (f := e) hi)

theorem prodMinLevel_le_expord {ι : Type*} (p j : ℕ) (s : Finset ι) (e : ι → ℕ)
    (τ : ∀ i, ZMod (p ^ e i)) :
    prodMinLevel p j s e τ ≤ j + s.sup e := by
  exact Nat.add_le_add_left (prodDelay_le_expord p j s e τ) j

/-- **Product delay theorem** (`Finite.md` line 16): simultaneous cyclic lifts across all
elementary-divisor components `i ∈ s` exist at delay `r` iff `prodDelay p j s e τ ≤ r`. -/
theorem prod_lift_iff {ι : Type*} {p : ℕ} (hp : 1 < p) (j r : ℕ) (s : Finset ι)
    (e : ι → ℕ) (τ : ∀ i, ZMod (p ^ e i)) :
    (∀ i ∈ s, ∃ u : ZMod (p ^ e i),
      (p ^ r : ZMod (p ^ e i)) * τ i = (p ^ (j + r) : ZMod (p ^ e i)) * u) ↔
    prodDelay p j s e τ ≤ r := by
  rw [prodDelay, Finset.sup_le_iff]
  constructor
  · intro h i hi
    exact (cyclic_lift_iff hp (e i) j r (τ i)).mp (h i hi)
  · intro h i hi
    exact (cyclic_lift_iff hp (e i) j r (τ i)).mpr (h i hi)

/-- `prodMinLevel = j` (zero delay) iff `θ = 0` in every cyclic component of `Q / p ^ j Q`. -/
theorem prodDelay_eq_zero_iff {ι : Type*} {p : ℕ} (hp : 1 < p) (j : ℕ) (s : Finset ι)
    (e : ι → ℕ) (τ : ∀ i, ZMod (p ^ e i)) :
    prodDelay p j s e τ = 0 ↔
    ∀ i ∈ s, ∃ u : ZMod (p ^ e i), τ i = (p ^ j : ZMod (p ^ e i)) * u := by
  have h := prod_lift_iff hp j 0 s e τ
  simpa using h.symm

/-- Diagonal global torsion in `(ZMod (p ^ e))²` (`Finite.md` line 28, `check.py` lines 15–27):
a single global correction `t` lifts `(x, y)` at delay `r` iff `cyclicDelay p e j (x - y) ≤ r`. -/
theorem diagonal_torsion_lift_iff {p : ℕ} (hp : 1 < p) (e j r : ℕ) (x y : ZMod (p ^ e)) :
    (∃ t u₁ u₂ : ZMod (p ^ e),
      (p ^ r : ZMod (p ^ e)) * x + t = (p ^ (j + r) : ZMod (p ^ e)) * u₁ ∧
      (p ^ r : ZMod (p ^ e)) * y + t = (p ^ (j + r) : ZMod (p ^ e)) * u₂) ↔
    cyclicDelay p e j (x - y) ≤ r := by
  rw [← cyclic_lift_iff hp e j r (x - y)]
  constructor
  · rintro ⟨t, u₁, u₂, h1, h2⟩
    refine ⟨u₁ - u₂, ?_⟩
    calc
      (p ^ r : ZMod (p ^ e)) * (x - y)
          = ((p ^ r : ZMod (p ^ e)) * x + t) - ((p ^ r : ZMod (p ^ e)) * y + t) := by ring
      _ = (p ^ (j + r) : ZMod (p ^ e)) * u₁ - (p ^ (j + r) : ZMod (p ^ e)) * u₂ := by rw [h1, h2]
      _ = (p ^ (j + r) : ZMod (p ^ e)) * (u₁ - u₂) := by ring
  · rintro ⟨u, hu⟩
    refine ⟨-((p ^ r : ZMod (p ^ e)) * y), u, 0, ?_, ?_⟩
    · calc
        (p ^ r : ZMod (p ^ e)) * x + -((p ^ r : ZMod (p ^ e)) * y)
            = (p ^ r : ZMod (p ^ e)) * (x - y) := by ring
        _ = (p ^ (j + r) : ZMod (p ^ e)) * u := hu
    · ring

/-- Equal local errors cancel immediately at delay `0` under diagonal global torsion. -/
theorem diagonal_equal_errors_cancel {p : ℕ} (hp : 1 < p) (e j : ℕ) (x : ZMod (p ^ e)) :
    ∃ t u₁ u₂ : ZMod (p ^ e),
      (p ^ 0 : ZMod (p ^ e)) * x + t = (p ^ (j + 0) : ZMod (p ^ e)) * u₁ ∧
      (p ^ 0 : ZMod (p ^ e)) * x + t = (p ^ (j + 0) : ZMod (p ^ e)) * u₂ := by
  exact (diagonal_torsion_lift_iff hp e j 0 x x).mpr (by simp)

/-! ### Section 5: Matching place specialization (`Finite.md` lines 38–43) -/

/-- Exact integer-lift matching-place formula (`Finite.md` lines 38–41):
for `c₀ : ℤ` reduced in `ZMod (p ^ s)`, the delay is `0` when `c₀ = 0`, and otherwise
`s - padicValInt p c₀` if `padicValInt p c₀ < min s j` and `0` otherwise. -/
theorem matchingDelay_intCast {p : ℕ} (hp : 1 < p) (s j : ℕ) (c₀ : ℤ) :
    cyclicDelay p s j (c₀ : ZMod (p ^ s)) =
      if c₀ = 0 then 0
      else if padicValInt p c₀ < min s j then s - padicValInt p c₀
      else 0 := by
  by_cases hc : c₀ = 0
  · subst hc
    simp
  · rw [ite_eq_right hc, cyclicDelay_eq_ite_min hp s j, truncVal_intCast_eq_min_padicValInt hp s hc]
    split_ifs <;> omega

/-- At the top index `j = t_p` satisfying `1 + min (padicValInt p c₀) (2 * d - k - 1) ≤ t_p`,
the matching delay is `max(0, s - ν)` (written `(d - k - 1) - padicValInt p c₀` in `ℕ`). -/
theorem matchingDelay_top_level {p : ℕ} (hp : 1 < p) (d k t_p : ℕ) {c₀ : ℤ} (hc : c₀ ≠ 0)
    (ht : 1 + min (padicValInt p c₀) (2 * d - k - 1) ≤ t_p) :
    cyclicDelay p (d - k - 1) t_p (c₀ : ZMod (p ^ (d - k - 1))) =
      (d - k - 1) - padicValInt p c₀ := by
  rw [matchingDelay_intCast hp (d - k - 1) t_p c₀, ite_eq_right hc]
  split_ifs <;> omega

/-- A primitive bottom (`¬ (p : ℤ) ∣ c₀`) at `s ≥ 1` forces full delay `s` even at `j = 1`. -/
theorem matchingDelay_primitive_bottom {p : ℕ} (hp : 1 < p) {s j : ℕ} (hs : 1 ≤ s) (hj : 1 ≤ j)
    {c₀ : ℤ} (hprim : ¬ (p : ℤ) ∣ c₀) :
    cyclicDelay p s j (c₀ : ZMod (p ^ s)) = s := by
  have hc : c₀ ≠ 0 := fun h ↦ hprim (h ▸ dvd_zero _)
  have hndvd : ¬ p ∣ c₀.natAbs := fun h ↦ hprim (Int.natCast_dvd.mpr h)
  have hv0 : padicValInt p c₀ = 0 := by
    rw [padicValInt, padicValNat.eq_zero_iff]
    exact Or.inr (Or.inr hndvd)
  rw [matchingDelay_intCast hp s j c₀, ite_eq_right hc, hv0]
  have hlt : 0 < min s j := lt_min hs hj
  simp [hlt]

/-- At `d = k + 1` (so `s = d - k - 1 = 0`), there is no matching delay. -/
theorem matchingDelay_d_eq_k_add_one (p k j : ℕ) (c₀ : ℤ) :
    cyclicDelay p ((k + 1) - k - 1) j (c₀ : ZMod (p ^ ((k + 1) - k - 1))) = 0 := by
  have : Subsingleton (ZMod (p ^ ((k + 1) - k - 1))) := by
    rw [show (k + 1) - k - 1 = 0 by omega, Nat.pow_zero]
    infer_instance
  rw [Subsingleton.elim (c₀ : ZMod (p ^ ((k + 1) - k - 1))) 0, cyclicDelay_zero]

/-! ### Section 6: Concrete witness theorems -/

/-- Witness 1 (Zero case): `τ = 0` in `ZMod (3 ^ 4)` with `j = 2` has truncated valuation `4`,
delay `0`, first strict level `2`, and lifts immediately at `r = 0`. -/
theorem witness_zero_case :
    truncVal 3 4 (0 : ZMod (3 ^ 4)) = 4 ∧
    cyclicDelay 3 4 2 (0 : ZMod (3 ^ 4)) = 0 ∧
    cyclicMinLevel 3 4 2 (0 : ZMod (3 ^ 4)) = 2 ∧
    (∃ u : ZMod (3 ^ 4),
      (3 ^ 0 : ZMod (3 ^ 4)) * (0 : ZMod (3 ^ 4)) = (3 ^ (2 + 0) : ZMod (3 ^ 4)) * u) := by
  refine ⟨truncVal_zero 3 4, cyclicDelay_zero 3 4 2, cyclicMinLevel_zero 3 4 2, ⟨0, by simp⟩⟩

/-- Witness 2 (Zero exponent and zero order): both `e = 0` and `j = 0` give delay `0`. -/
theorem witness_zero_exp_and_order :
    cyclicDelay 2 0 3 (0 : ZMod (2 ^ 0)) = 0 ∧
    cyclicDelay 3 4 0 (1 : ZMod (3 ^ 4)) = 0 := by
  exact ⟨cyclicDelay_exp_zero 2 3 0, cyclicDelay_j_zero 3 4 1⟩

/-- Witness 3 (Strictly truncated case, general prime `p`, `Finite.md` line 28):
in `Q = ZMod (p ^ 4)` with `j = 2` and `τ = p`, we have `truncVal = 1`, `cyclicDelay = 3`,
`cyclicMinLevel = 5`, lift fails at `r = 2` (`n = 4`), and lift succeeds at `r = 3` (`n = 5`). -/
theorem witness_strictly_truncated_prime {p : ℕ} (hp : Nat.Prime p) :
    truncVal p 4 (p : ZMod (p ^ 4)) = 1 ∧
    cyclicDelay p 4 2 (p : ZMod (p ^ 4)) = 3 ∧
    cyclicMinLevel p 4 2 (p : ZMod (p ^ 4)) = 5 ∧
    (¬ ∃ u : ZMod (p ^ 4),
      (p ^ 2 : ZMod (p ^ 4)) * (p : ZMod (p ^ 4)) = (p ^ 4 : ZMod (p ^ 4)) * u) ∧
    (∃ u : ZMod (p ^ 4),
      (p ^ 3 : ZMod (p ^ 4)) * (p : ZMod (p ^ 4)) = (p ^ 5 : ZMod (p ^ 4)) * u) := by
  have h1 : 1 < p := hp.one_lt
  have hv : truncVal p 4 (p : ZMod (p ^ 4)) = 1 := by
    simpa using truncVal_natCast_pow h1 4 1
  have hd : cyclicDelay p 4 2 (p : ZMod (p ^ 4)) = 3 := by
    simp [cyclicDelay, hv]
  have hm : cyclicMinLevel p 4 2 (p : ZMod (p ^ 4)) = 5 := by
    simp [cyclicMinLevel, hd]
  have hfail : ¬ ∃ u : ZMod (p ^ 4),
      (p ^ 2 : ZMod (p ^ 4)) * (p : ZMod (p ^ 4)) = (p ^ 4 : ZMod (p ^ 4)) * u := by
    intro h
    have hle := (cyclic_lift_iff h1 4 2 2 (p : ZMod (p ^ 4))).mp h
    omega
  have hpass : ∃ u : ZMod (p ^ 4),
      (p ^ 3 : ZMod (p ^ 4)) * (p : ZMod (p ^ 4)) = (p ^ 5 : ZMod (p ^ 4)) * u := by
    exact (cyclic_lift_iff h1 4 2 3 (p : ZMod (p ^ 4))).mpr (by omega)
  exact ⟨hv, hd, hm, hfail, hpass⟩

/-- Witness 4 (Concrete strictly truncated case at `p = 2`):
`Q = ZMod (2 ^ 4)`, `j = 2`, `τ = 2` gives `truncVal = 1`, `cyclicDelay = 3`, `cyclicMinLevel = 5`,
failing at `r = 2` and succeeding at `r = 3`. -/
theorem witness_strictly_truncated_concrete :
    truncVal 2 4 (2 : ZMod (2 ^ 4)) = 1 ∧
    cyclicDelay 2 4 2 (2 : ZMod (2 ^ 4)) = 3 ∧
    cyclicMinLevel 2 4 2 (2 : ZMod (2 ^ 4)) = 5 ∧
    (¬ ∃ u : ZMod (2 ^ 4),
      (2 ^ 2 : ZMod (2 ^ 4)) * (2 : ZMod (2 ^ 4)) = (2 ^ 4 : ZMod (2 ^ 4)) * u) ∧
    (∃ u : ZMod (2 ^ 4),
      (2 ^ 3 : ZMod (2 ^ 4)) * (2 : ZMod (2 ^ 4)) = (2 ^ 5 : ZMod (2 ^ 4)) * u) := by
  simpa using witness_strictly_truncated_prime Nat.prime_two

/-- Witness 5 (Strict truncation of an integer lift above `e`):
`x = 64 = 2 ^ 6 ≠ 0` has true `2`-adic valuation `6`, truncated valuation `4` in `ZMod (2 ^ 4)`,
and delay `0` even for `j = 5 > 4`. -/
theorem witness_truncated_integer_lift :
    padicValInt 2 (64 : ℤ) = 6 ∧
    truncVal 2 4 ((64 : ℤ) : ZMod (2 ^ 4)) = 4 ∧
    cyclicDelay 2 4 5 ((64 : ℤ) : ZMod (2 ^ 4)) = 0 := by
  have hpad : padicValInt 2 (64 : ℤ) = 6 := by
    have h64 : (64 : ℤ).natAbs = 2 ^ 6 := by norm_num
    rw [padicValInt, h64, padicValNat_base_pow (by decide : 1 < 2)]
  have htr : truncVal 2 4 ((64 : ℤ) : ZMod (2 ^ 4)) = 4 := by
    rw [truncVal_intCast_eq_min_padicValInt (by decide : 1 < 2) 4 (by norm_num), hpad]
    rfl
  have hd : cyclicDelay 2 4 5 ((64 : ℤ) : ZMod (2 ^ 4)) = 0 := by
    rw [cyclicDelay, htr]
    rfl
  exact ⟨hpad, htr, hd⟩

/-- Witness 6 (Saturated / max-delay case, general prime `p`):
for `e ≥ 1` and `j ≥ 1`, the unit `τ = 1` in `ZMod (p ^ e)` attains the maximum delay `e`,
with `cyclicMinLevel = j + e`, failing at `r = e - 1` and succeeding at `r = e`. -/
theorem witness_saturated_max_delay_prime {p : ℕ} (hp : Nat.Prime p) {e j : ℕ}
    (he : 1 ≤ e) (hj : 1 ≤ j) :
    truncVal p e (1 : ZMod (p ^ e)) = 0 ∧
    cyclicDelay p e j (1 : ZMod (p ^ e)) = e ∧
    cyclicMinLevel p e j (1 : ZMod (p ^ e)) = j + e ∧
    (¬ ∃ u : ZMod (p ^ e),
      (p ^ (e - 1) : ZMod (p ^ e)) * (1 : ZMod (p ^ e)) =
        (p ^ (j + (e - 1)) : ZMod (p ^ e)) * u) ∧
    (∃ u : ZMod (p ^ e),
      (p ^ e : ZMod (p ^ e)) * (1 : ZMod (p ^ e)) = (p ^ (j + e) : ZMod (p ^ e)) * u) := by
  have h1 : 1 < p := hp.one_lt
  have hv : truncVal p e (1 : ZMod (p ^ e)) = 0 := truncVal_one h1 e
  have hd : cyclicDelay p e j (1 : ZMod (p ^ e)) = e := by
    simp [cyclicDelay, hv, show 0 < j by omega]
  have hm : cyclicMinLevel p e j (1 : ZMod (p ^ e)) = j + e := by
    simp [cyclicMinLevel, hd]
  have hfail : ¬ ∃ u : ZMod (p ^ e),
      (p ^ (e - 1) : ZMod (p ^ e)) * (1 : ZMod (p ^ e)) =
        (p ^ (j + (e - 1)) : ZMod (p ^ e)) * u := by
    intro h
    have hle := (cyclic_lift_iff h1 e j (e - 1) (1 : ZMod (p ^ e))).mp h
    omega
  have hpass : ∃ u : ZMod (p ^ e),
      (p ^ e : ZMod (p ^ e)) * (1 : ZMod (p ^ e)) = (p ^ (j + e) : ZMod (p ^ e)) * u := by
    exact (cyclic_lift_iff h1 e j e (1 : ZMod (p ^ e))).mpr (by omega)
  exact ⟨hv, hd, hm, hfail, hpass⟩

/-- Witness 7 (Concrete saturated / max-delay case at `p = 5, e = 4, j = 1`):
`τ = 1` in `ZMod (5 ^ 4)` has `truncVal = 0`, `cyclicDelay = 4`, `cyclicMinLevel = 5`,
failing at `r = 3` and succeeding at `r = 4`. -/
theorem witness_saturated_max_delay_concrete :
    truncVal 5 4 (1 : ZMod (5 ^ 4)) = 0 ∧
    cyclicDelay 5 4 1 (1 : ZMod (5 ^ 4)) = 4 ∧
    cyclicMinLevel 5 4 1 (1 : ZMod (5 ^ 4)) = 5 ∧
    (¬ ∃ u : ZMod (5 ^ 4),
      (5 ^ 3 : ZMod (5 ^ 4)) * (1 : ZMod (5 ^ 4)) = (5 ^ 4 : ZMod (5 ^ 4)) * u) ∧
    (∃ u : ZMod (5 ^ 4),
      (5 ^ 4 : ZMod (5 ^ 4)) * (1 : ZMod (5 ^ 4)) = (5 ^ 5 : ZMod (5 ^ 4)) * u) := by
  simpa using witness_saturated_max_delay_prime Nat.prime_five (e := 4) (j := 1)
    (by decide) (by decide)

/-- Witness 8 (Diagonal global cancellation, `Finite.md` line 28):
in `(ZMod (3 ^ 4))²` with `j = 2`, each component of `(1, 1)` has local delay `4`, yet diagonal
global torsion cancels them at `r = 0` (`n = 2`), whereas `(4, 1)` has difference `3` and
delay `3`. -/
theorem witness_diagonal_cancellation :
    cyclicDelay 3 4 2 (1 : ZMod (3 ^ 4)) = 4 ∧
    (∃ t u₁ u₂ : ZMod (3 ^ 4),
      (3 ^ 0 : ZMod (3 ^ 4)) * (1 : ZMod (3 ^ 4)) + t = (3 ^ 2 : ZMod (3 ^ 4)) * u₁ ∧
      (3 ^ 0 : ZMod (3 ^ 4)) * (1 : ZMod (3 ^ 4)) + t = (3 ^ 2 : ZMod (3 ^ 4)) * u₂) ∧
    cyclicDelay 3 4 2 ((4 : ZMod (3 ^ 4)) - (1 : ZMod (3 ^ 4))) = 3 := by
  have h1 : 1 < 3 := by decide
  have hd1 : cyclicDelay 3 4 2 (1 : ZMod (3 ^ 4)) = 4 :=
    (witness_saturated_max_delay_prime Nat.prime_three (e := 4) (j := 2)
      (by decide) (by decide)).2.1
  have hcancel := diagonal_equal_errors_cancel h1 4 2 (1 : ZMod (3 ^ 4))
  have hdiff : (4 : ZMod (3 ^ 4)) - (1 : ZMod (3 ^ 4)) = (3 : ZMod (3 ^ 4)) := by norm_num
  have hd3 : cyclicDelay 3 4 2 ((4 : ZMod (3 ^ 4)) - (1 : ZMod (3 ^ 4))) = 3 := by
    rw [hdiff]
    exact (witness_strictly_truncated_prime Nat.prime_three).2.1
  exact ⟨hd1, hcancel, hd3⟩

/-- Witness 9 (Multi-component elementary-divisor product):
`Q = ZMod (3 ^ 4) × ZMod (3 ^ 3)` with `j = 2` and `τ = (3, 0)` has `prodDelay = 3` and
`prodMinLevel = 5`. -/
theorem witness_prod_two_components :
    let e : Bool → ℕ := fun b ↦ if b then 4 else 3
    let τ : ∀ b : Bool, ZMod (3 ^ e b) :=
      fun b ↦ match b with
        | true => (3 : ZMod (3 ^ 4))
        | false => (0 : ZMod (3 ^ 3))
    prodDelay 3 2 Finset.univ e τ = 3 ∧ prodMinLevel 3 2 Finset.univ e τ = 5 := by
  intro e τ
  have hd_true : cyclicDelay 3 (e true) 2 (τ true) = 3 :=
    (witness_strictly_truncated_prime Nat.prime_three).2.1
  have hd_false : cyclicDelay 3 (e false) 2 (τ false) = 0 :=
    cyclicDelay_zero 3 3 2
  have hprod : prodDelay 3 2 Finset.univ e τ = 3 := by
    simp [prodDelay, hd_true, hd_false]
  exact ⟨hprod, by rw [prodMinLevel, hprod]⟩

end Shtuka.Delay

#print axioms Shtuka.Delay.theta_well_defined
#print axioms Shtuka.Delay.torsion_congruence_iff_quotient
#print axioms Shtuka.Delay.lift_congruence_indep
#print axioms Shtuka.Delay.lift_congruence_mono
#print axioms Shtuka.Delay.lift_congruence_iff_exists_torsion_lift
#print axioms Shtuka.Delay.truncVal_zero
#print axioms Shtuka.Delay.truncVal_exp_zero
#print axioms Shtuka.Delay.truncVal_lt_of_ne_zero
#print axioms Shtuka.Delay.truncVal_le
#print axioms Shtuka.Delay.truncVal_eq_self_iff
#print axioms Shtuka.Delay.pow_dvd_val_iff_le_truncVal
#print axioms Shtuka.Delay.exists_pow_mul_iff
#print axioms Shtuka.Delay.truncVal_pow_mul
#print axioms Shtuka.Delay.truncVal_unit_mul
#print axioms Shtuka.Delay.truncVal_intCast_of_dvd
#print axioms Shtuka.Delay.truncVal_intCast_eq_min_padicValInt
#print axioms Shtuka.Delay.truncVal_intCast_eq_min_emultiplicity
#print axioms Shtuka.Delay.truncVal_natCast_pow
#print axioms Shtuka.Delay.truncVal_one
#print axioms Shtuka.Delay.min_truncVal_eq_of_sub_mem
#print axioms Shtuka.Delay.truncVal_eq_of_sub_mem_of_lt
#print axioms Shtuka.Delay.cyclicDelay_zero
#print axioms Shtuka.Delay.cyclicMinLevel_zero
#print axioms Shtuka.Delay.cyclicDelay_exp_zero
#print axioms Shtuka.Delay.cyclicDelay_j_zero
#print axioms Shtuka.Delay.cyclicDelay_eq_ite_min
#print axioms Shtuka.Delay.cyclicDelay_le_exp
#print axioms Shtuka.Delay.cyclicMinLevel_le
#print axioms Shtuka.Delay.cyclicDelay_eq_zero_iff
#print axioms Shtuka.Delay.cyclicMinLevel_eq_iff
#print axioms Shtuka.Delay.cyclicDelay_congr_of_sub_mem
#print axioms Shtuka.Delay.cyclicDelay_unit_mul
#print axioms Shtuka.Delay.cyclic_lift_iff
#print axioms Shtuka.Delay.cyclic_lift_nsmul_iff
#print axioms Shtuka.Delay.cyclic_minLevel_iff
#print axioms Shtuka.Delay.cyclic_lift_exact_minimality
#print axioms Shtuka.Delay.cyclic_torsion_lift_iff
#print axioms Shtuka.Delay.prodDelay_zero
#print axioms Shtuka.Delay.prodDelay_le_expord
#print axioms Shtuka.Delay.prodMinLevel_le_expord
#print axioms Shtuka.Delay.prod_lift_iff
#print axioms Shtuka.Delay.prodDelay_eq_zero_iff
#print axioms Shtuka.Delay.diagonal_torsion_lift_iff
#print axioms Shtuka.Delay.diagonal_equal_errors_cancel
#print axioms Shtuka.Delay.matchingDelay_intCast
#print axioms Shtuka.Delay.matchingDelay_top_level
#print axioms Shtuka.Delay.matchingDelay_primitive_bottom
#print axioms Shtuka.Delay.matchingDelay_d_eq_k_add_one
#print axioms Shtuka.Delay.witness_zero_case
#print axioms Shtuka.Delay.witness_zero_exp_and_order
#print axioms Shtuka.Delay.witness_strictly_truncated_prime
#print axioms Shtuka.Delay.witness_strictly_truncated_concrete
#print axioms Shtuka.Delay.witness_truncated_integer_lift
#print axioms Shtuka.Delay.witness_saturated_max_delay_prime
#print axioms Shtuka.Delay.witness_saturated_max_delay_concrete
#print axioms Shtuka.Delay.witness_diagonal_cancellation
#print axioms Shtuka.Delay.witness_prod_two_components
