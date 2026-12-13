import StrictContraction
import Formula

namespace StrictContraction

Theorem read_invariant. ⟬∀ (chi m k r : ℤ) (_h : (chi-1)*m = 16*k + 32*r),
    (chi-1)*(2*m) = 16*(2*k + 4*r)⟭ is true.
Proof. By [exact @«invariant»].

Theorem read_localValue. ⟬∀ (x m k : ℤ),
    (2*x)*(m+16*k) = 2*(x*m) + 32*(x*k)⟭ is true.
Proof. By [exact @«localValue»].

Theorem read_tame. ⟬∀ {A : Type*} [AddCommGroup A] (f i fi i17 power left right : A)
    (_leftLaw : left = f+i+fi) (_rightLaw : right = (17:ℕ) • i+power+f+i17),
    left - right = fi - i17 - power - (16:ℕ) • i⟭ is true.
Proof. By [exact @«tame»].

end StrictContraction
