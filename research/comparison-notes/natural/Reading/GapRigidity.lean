import GapRigidity
import Formula

namespace GapRigidity
open Polynomial

Theorem read_jacobian. ⟬∀ {K : Type*} [CommRing K] (a b c u v i j w : K)
    (_ha : (a+b)*b*i = (a+b-c)*w)
    (_hb : (a+b)*a*j = -c*w),
    (a+b)*a*b*(i*v-j*u) = w*((a+b-c)*a*v+c*b*u)⟭ is true.
Proof. By [exact @«jacobian»].

Theorem read_pole. ⟬∀ {K : Type*} [CommRing K] (a b c u v : K),
    (a+b-c)*a*v+c*b*u = (a+b)*(a*v+c*u)-c*a*(u+v)⟭ is true.
Proof. By [exact @«pole»].

Theorem read_rigid. ⟬∀ {K : Type*} [Field K] (l j w n : K[X]) (_hl : l ≠ 0)
    (_he : l * j = w * n) (_hn : l ∣ n) (_hd : j.natDegree < w.natDegree),
    j = 0⟭ is true.
Proof. By [exact @«rigid»].

end GapRigidity
