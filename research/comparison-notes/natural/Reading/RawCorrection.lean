import RawCorrection
import Formula

namespace Shtuka.RawCorrection
Theorem read_traceStep. ⟬∀ {R : Type*} [CommRing R] (d t p : R), (5-d)*t + (d-t)*p = d*(5-t)+(d-t)*(p-5)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_divideStep. ⟬∀ {R : Type*} [CommRing R] (d : R), (5-d) ^ 2=d*(d-10)+25⟭ is true.
Proof. By [(intros; ring)].

Theorem read_lastStep. ⟬∀ {R : Type*} [CommRing R] (p : R), p-10 = -5+(p-5)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_splitSum. ⟬∀ {R : Type*} [CommRing R] (a b c d e f g i j : R),
    (a*f+b*g+c*f ^ 2+d*f*g+e*g ^ 2) + ((a+2*c*f+d*g)*i+(b+d*f+2*e*g)*j+c*i ^ 2+d*i*j+e*j ^ 2) = a*(f+i)+b*(g+j)+c*(f+i) ^ 2+d*(f+i)*(g+j)+e*(g+j) ^ 2⟭ is true.
Proof. By [(intros; ring)].

Theorem read_cross. ⟬(-6:ZMod 25)*5= -5⟭ is true.
Proof. By [exact @«cross»].

Theorem read_secondT. ⟬(-6:ZMod 25)*4=2*(-12)⟭ is true.
Proof. By [exact @«secondT»].

Theorem read_secondW. ⟬∀ (x : ZMod 25), 4*(5-x)=2*(10-2*x)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_thirdT. ⟬(-6:ZMod 25)*24=2*3⟭ is true.
Proof. By [exact @«thirdT»].

Theorem read_thirdW. ⟬(24:ZMod 25)=2*12⟭ is true.
Proof. By [exact @«thirdW»].

Theorem read_pair. ⟬∀ (x : ZMod 25), 13*(2*x)=x⟭ is true.
Proof. By [exact @«pair»].

Theorem read_inclusion. ⟬∀ (x : ZMod 25), 5*x=0 ↔ x.val%5=0⟭ is true.
Proof. By [exact @«inclusion»].

Theorem read_combined. ⟬∀ {R : Type*} [AddCommGroup R] (h a b c x y z : R)
    (_ha : b = h-a+x)
    (_hb : y=c)
    (_hc : z=0),
    h=(a+b+c)-(x+y+z)⟭ is true.
Proof. By [exact @«combined»].

end Shtuka.RawCorrection
