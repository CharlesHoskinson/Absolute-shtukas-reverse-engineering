import TraceWindow
import Formula

namespace Shtuka.TraceWindow
Theorem read_tail. For all m : Int,
  if 4 ≤ m,
  then ⟬m⟭ < ⟬5*(m-3)⟭.
Proof. By [(intros; linarith)].

Theorem read_cut. For all w : Int,
  if 35 < w,
  then ⟬w < 5*(w-20) ∧ w < 10+5*(w-30)⟭ is true.
Proof. By [exact @«cut»].

Theorem read_rationalCut. For all w, e : Int,
  if 0 < e, then
  if ⟬7*e⟭ < ⟬2*w⟭,
  then ⟬w < 5*(w-2*e) ∧ w < e+5*(w-3*e)⟭ is true.
Proof. By [exact @«rationalCut»].

Theorem read_first. For all v : Int,
  if 3 ≤ v,
  then ⟬35⟭ < ⟬10*v+10⟭.
Proof. By [(intros; linarith)].

Theorem read_short. For all v, l : Int,
  if 2 ≤ v, then
  if 2 ≤ l,
  then ⟬35⟭ < ⟬10*v*l⟭.
Proof. By [exact @«short»].

Theorem read_sixth. For all v : Int,
  if 3 ≤ v,
  then ⟬35⟭ < ⟬12*v+10⟭.
Proof. By [(intros; linarith)].

Theorem read_long. For all v, l : Int,
  if 2 ≤ v, then
  if 7 ≤ l,
  then ⟬35⟭ < ⟬2*v*l+10⟭.
Proof. By [exact @«long»].

Theorem read_multiple. For all v, l : Int,
  if 2 ≤ v, then
  if 10 ≤ l,
  then ⟬35⟭ < ⟬2*v*l⟭.
Proof. By [exact @«multiple»].

Theorem read_geom. ⟬∀ {R : Type*} [CommRing R]
    (x : R),
    1+(1+x)+(1+x) ^ 2+(1+x) ^ 3+(1+x) ^ 4 = 5+10*x+10*x ^ 2+5*x ^ 3+x ^ 4⟭ is true.
Proof. By [(intros; ring)].

Theorem read_linear. ⟬∀ {R : Type*} [CommRing R] (x y : R),
    (x+y) ^ 5-x ^ 5-y ^ 5=5*y*(x ^ 4+2*x ^ 3*y+2*x ^ 2*y ^ 2+x*y ^ 3)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_factor. ⟬∀ {R : Type*} [CommRing R] (d b c u : R) (_h : u ^ 2=0), (d+u*c) ^ 2*b = d ^ 2*b+2*u*c*d*b⟭ is true.
Proof. By [exact @«factor»].

Theorem read_coefficient. ⟬∀ (x : ZMod 25) (_h : 5*x=0), ∃ y : ZMod 25, x=5*y⟭ is true.
Proof. By [exact @«coefficient»].

end Shtuka.TraceWindow
