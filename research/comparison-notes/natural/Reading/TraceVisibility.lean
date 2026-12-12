import TraceVisibility
import Formula

namespace TraceVisibility
Theorem read_nextVal. ⟬∀ {a e q : ℕ} (_h : 2 * (q * a) ≤ e), 2 * (e - q * a) - e = e - 2 * (q * a)⟭ is true.
Proof. By [(intros; omega)].

Theorem read_crossing. ⟬∀ {a e q : ℕ} (_h : q * a ≤ e), 2 * (e - q * a) < e ↔ e < 2 * (q * a)⟭ is true.
Proof. By [(intros; omega)].

Theorem read_weight. ⟬∀ {a e q w : ℝ}
    (_hq : 0 < q)
    (_ha : q * a ≤ e)
    (_hw : 1 ≤ 2 * q * w)
    (_he : 0 ≤ e),
    a ≤ 2 * e * w⟭ is true.
Proof. By [exact @«weight»].

Theorem read_tangent. ⟬∀ {x y b t : ℝ} (_h : x ^ 2 ≤ 4*y + b ^ 2), 2*t*x ≤ 4*y + b ^ 2 + t ^ 2⟭ is true.
Proof. By [exact @«tangent»].

end TraceVisibility
