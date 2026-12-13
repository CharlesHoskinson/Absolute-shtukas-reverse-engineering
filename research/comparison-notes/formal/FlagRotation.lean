import Mathlib.Data.Nat.Basic
namespace FlagRotation

-- Count pivots in a prefix of a rotation and in the first i rows.
def pivots (n m i j : ℕ) : ℕ := min j (i-m) + min i (j-(n-m))

theorem before (n m j : ℕ) (h : j+m ≤ n) :
    pivots n m m j = 0 ∧ pivots n m (m+j) j = j := by
  unfold pivots
  omega

theorem afterWrap (n m j : ℕ) (hm : m ≤ n) (hj : j ≤ n) (h : n ≤ j+m) :
    pivots n m m j = j+m-n ∧ pivots n m (j+m-n) j = j+m-n := by
  unfold pivots
  omega

theorem swapStep (n i k : ℕ) (hi : i+1 < k) (hk : k ≤ n) :
    i < k-1 ∧ k-1 < k ∧ k-1 < n := by omega

end FlagRotation
#print axioms FlagRotation.before
#print axioms FlagRotation.afterWrap
#print axioms FlagRotation.swapStep
