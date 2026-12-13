import GridExponent
import Formula

namespace GridExponent
namespace Blocks

Theorem read_free_bounds. ⟬∀ (x y : Blocks),
    x.one + y.one ≤ x.free y ∧ x.two + y.two ≤ x.free y ∧
    x.three + y.three ≤ x.free y ∧ x.four + y.four ≤ x.free y⟭ is true.
Proof. By [exact @«free_bounds»].

end Blocks

Theorem read_sevenNinths. ⟬∀ (x y z : Blocks) (_hx : x.valid) (_hy : y.valid) (_hz : z.valid)
    (_hxy : x.rad ≤ y.rad) (_hyz : y.rad ≤ z.rad),
    x.rad + y.rad ≤ 7/9 ∨ 3 - x.rad - 2*y.rad - 2*z.rad ≤ 7/9 ∨
    x.available y z ∨ x.available z y ∨ y.available z x⟭ is true.
Proof. By [exact @«sevenNinths»].

end GridExponent
