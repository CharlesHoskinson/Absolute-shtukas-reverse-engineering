import Mathlib.Tactic.Ring

namespace ArtinWords

/-- The scaled tame relation after adding the value of the proposed word. -/
theorem tame (p o n l delta qf qi w : ℤ) (m : ℤ) (h : p - 1 = 2*m) :
    -qf*p*(o*n)+p*qi*(o*(n*m-l)+(p-1)*delta)+p*m*qi*(o*n)+32*w
      +p*o*(n*qf+l*qi) = p*((p-1)*qi)*(o*n+delta)+32*w := by
  have hp : p = 2*m+1 := by rw [← h]; ring
  rw [hp]
  ring

/-- The two valuation exponents at 17 have sum one. The product-root
    displacement is odd, so those two terms cancel in the high bit. -/
theorem split (d e k : ℤ) (h : d + e = 1 + 2*k) :
    32*((11+d)+(-10+e)) = 64*(1+k) := by
  calc
    _ = 32*(1+(d+e)) := by ring
    _ = _ := by rw [h]; ring

end ArtinWords

#print axioms ArtinWords.tame
#print axioms ArtinWords.split
