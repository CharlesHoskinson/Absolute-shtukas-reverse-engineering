import PairedTrace
import Formula

namespace Shtuka.PairedTrace
Theorem read_first. For all b : Int,
  ⟬5*(5*b-3)-5⟭ = ⟬25*b-20⟭.
Proof. By [(intros; ring)].

Theorem read_second. For all b, c, e : Int,
  ⟬-(5*b-3)+(25*c-10*e+5*b)⟭ = ⟬25*c-10*e+3⟭.
Proof. By [(intros; ring)].

Theorem read_third. For all e : Int,
  ⟬-(2:ℤ)+(5*e-1)=5*e-3⟭ is true.
Proof. By [(intros; ring)].

Theorem read_determinant. For all p : Int,
  ⟬p*2*(3*p)⟭ = ⟬6*p ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_minor. For all b, c, e : Int,
  ⟬(5*b-3)*(5*e-1)-2*(25*c-10*e+5*b)⟭ = ⟬3+5*(5*b*e-3*b+e-10*c)⟭.
Proof. By [(intros; ring)].

Theorem read_minorUnit. ⟬∀ (b c e : ZMod 5), (5*b-3)*(5*e-1)-2*(25*c-10*e+5*b)=3⟭ is true.
Proof. By [exact @«minorUnit»].

Theorem read_edge. ⟬∀ {R : Type*} [CommRing R] (a b c : R)
    (_h : a = -c)
    (_k : b = 0)
    (_l : 0 = c),
    a = 0 ∧ b = 0⟭ is true.
Proof. By [exact @«edge»].

Theorem read_increase. For all j : Int,
  if 3 ≤ j,
  then ⟬j⟭ < ⟬5*(j-2)⟭.
Proof. By [(intros; linarith)].

Theorem read_double. ⟬∀ (x : ZMod 25), 13*(2*x)=x⟭ is true.
Proof. By [exact @«double»].

Theorem read_nil. ⟬∀ (x : ZMod 25), 25*x=0⟭ is true.
Proof. By [exact @«nil»].

Theorem read_conductor. For all k, j : Int,
  if 0 ≤ j, then
  if j < k,
  then ⟬2*j+1 < 2*k+1 ∧ 2*j+1 ≤ 2*k-1⟭ is true.
Proof. By [exact @«conductor»].

end Shtuka.PairedTrace
