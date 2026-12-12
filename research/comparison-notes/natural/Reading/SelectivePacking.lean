import SelectivePacking
import Formula

namespace SelectivePacking
Theorem read_step. ⟬∀ {q t A R h e z b P D : ℝ}
    (_h₀ : q ≤ t-A-z+e)
    (_h₁ : Pack q t A R h e (z+b))
    (_hb : b ≤ P)
    (_ht : 4*t ≤ 3*h-R+9*P+2*A)
    (_hp : P ≤ 2*R+D/2-3*q+e),
    q ≤ t-A-(z+b)+e ∨ 45*q ≤ h+27*R+13*D/2+19*e⟭ is true.
Proof. By [exact @«step»].

Theorem read_select. ⟬∀ {q t A R h e b c f P D : ℝ}
    (_ha : A ≤ 3*P)
    (_hb : b ≤ P)
    (_hc : c ≤ P)
    (_hf : f ≤ P)
    (_hp : P ≤ 2*R+D/2-3*q+e)
    (_ht : 4*t ≤ 3*h-R+9*P+2*A)
    (_hu : 4*(t-A-(b+c+f)) ≤ 3*h-R+3*P)
    (_h₀ : Pack q t A R h e 0)
    (_h₁ : Pack q t A R h e (0+b))
    (_h₂ : Pack q t A R h e (0+b+c))
    (_h₃ : Pack q t A R h e (0+b+c+f)),
    10*q ≤ 7*R-h+3*D/2+4*e ∨ 45*q ≤ h+27*R+13*D/2+19*e ∨ 13*q ≤ 3*h+5*R+3*D/2+7*e⟭ is true.
Proof. By [exact @«select»].

Theorem read_recover. ⟬∀ {K : Type*} [Field K] (s t w a : K)
    (_hs : s = a*t)
    (_hw : s+1 = w*(t+1)),
    (a-w)*t = w-1⟭ is true.
Proof. By [exact @«recover»].

end SelectivePacking
