import PrimeRemoval
import Formula

namespace PrimeRemoval

Theorem read_cappedPrice. ⟬∀ (L x : ℝ) (_hL : 0 < L) (_hx : 0 < x)
    (_base : 1 ≤ Real.log (30*L)),
    min L x * Real.log (30*x) ≤ x * Real.log (30*L)⟭ is true.
Proof. By [exact «cappedPrice»].

Theorem read_twoPieces. ⟬∀ (m g : ℝ) (_hm : 7/8 ≤ m) (_hg : 0 ≤ g) (_hg1 : g ≤ 1),
    3/4 - 10*g ≤ m*m-g*g⟭ is true.
Proof. By [exact «twoPieces»].

Theorem read_gapLoss. ⟬∀ (b L g c : ℝ) (_hg : 0 ≤ g) (_large : L/8-c ≤ b),
    (1-8*g)*b - 8*g*c ≤ b-g*L⟭ is true.
Proof. By [exact «gapLoss»].

Theorem read_balance. ⟬∀ (d K w : ℝ) (_hd : 0 < d) (_hk : 0 < K)
    (_hw : 0 ≤ w) (_hw1 : w ≤ 1),
    min d (K*K/d) ≤ d ^ w * K ^ (1-w)⟭ is true.
Proof. By [exact «balance»].

end PrimeRemoval
