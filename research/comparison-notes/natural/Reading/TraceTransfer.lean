import TraceTransfer
import Formula

namespace Shtuka.TraceTransfer
Theorem read_normDepth. For all m, k : Int,
  if ⟬4*k⟭ = ⟬3*(m-1)⟭,
  then ⟬3*m-4*k⟭ = ⟬3⟭.
Proof. By [(intros; linarith)].

Theorem read_primeExponent. For all d, k : Int,
  if ⟬4*k⟭ = ⟬3*(5*d-1)⟭,
  then ⟬k⟭ = ⟬3 + 5*(k-3*d)⟭.
Proof. By [(intros; linarith)].

Theorem read_shift. For all m, b, h, t : Int,
  ⟬(b-h+m*t)-b⟭ = ⟬m*t-h⟭.
Proof. By [(intros; ring)].

Theorem read_block. ⟬∀ {R : Type*} [CommMonoid R] (h k hh kk w : R)
    (_segments : h*kk=k*hh),
    (kk*w)*h = (hh*k)*w⟭ is true.
Proof. By [exact @«block»].

Theorem read_mixed. ⟬∀ {R : Type*} [CommMonoid R] (p q a b c d : R)
    (_ratio : p*b=q*a),
    (p*c)*(b*d)=(q*d)*(a*c)⟭ is true.
Proof. By [exact @«mixed»].

Theorem read_project. ⟬∀ (x : ZMod 5), (4:ZMod 5)*(x+2*(3*x)+4*(3 ^ 2*x)+8*(3 ^ 3*x))=x⟭ is true.
Proof. By [exact @«project»].

Theorem read_opposite. For all u, a, b : Int,
  ⟬2*((-5*u)*a+5*u*b)⟭ = ⟬-10*u*(a-b)⟭.
Proof. By [(intros; ring)].

Theorem read_unitDigit. ⟬(-2:ZMod 5)*23 ≠ 0⟭ is true.
Proof. By [exact @«unitDigit»].

Theorem read_commonClear. ⟬(5:ZMod 25)*(-10)*23=0⟭ is true.
Proof. By [exact @«commonClear»].

Theorem read_nextDigit. ⟬(5:ZMod 125)*(-10)*23 ≠ 0⟭ is true.
Proof. By [exact @«nextDigit»].

end Shtuka.TraceTransfer
