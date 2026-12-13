import RamifiedSquare
import Formula

namespace RamifiedSquare

Theorem read_weighted. ⟬∀ p r c capacity extra x y : ℤ,
    2 ≤ p → 0 ≤ r → 0 ≤ c → 0 ≤ extra →
    x ≤ min r capacity → y ≤ 2*r → y ≤ r+c →
    y ≤ capacity + min (r-x) extra →
    (p-1)*x+y ≤ (p-1)*min r capacity + second r c capacity extra⟭ is true.
Proof. By [exact @«weighted»].

end RamifiedSquare
