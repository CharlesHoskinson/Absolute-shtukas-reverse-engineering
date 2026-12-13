# Removing the IR44.2 premise for the restricted height bound

Use the [jet determinant inequality](Determinant.md), the classical geometric and modular inputs named there and in the [valuation argument](../177/Valuations.md), and the [unequal box construction](../177/Adaptive.md). This is a separate local proof pending review. It does not certify the original surface calculation.

For a primitive positive triple a+b=c put H=log c, L=log H, W=log rad(abc), U=√W and S=√(W log W). A prime is active when log v_p(abc)>U. If every active prime is at most W^K for a fixed K>0, then
$$
 L\le (4\sqrt2/3+o(1))\sqrt{W\log\log W}.
$$
No bound on inactive primes is required. In fact the following proof applies to log p≤W^γ on the active primes for fixed 0<γ<1/2 and gives L≤(4√(2γ)/3+o(1))S there.

Here are the changes needed in the proof in round 177. Assume L>2U. For a modulus leg n, keep z and A as there. The three rational heights of z equal H. By the valuation product bound the number of active primes is O(√W). Consequently V_n, the sum of log p on the active primes of n, is O_K(√W log W) in the first case and O(W^{1/2+γ}) in the second. Put
$$
 d=\lceil\sqrt W\rceil,\quad T=V_n+10S,\quad α=T/A,\quad
 β=α\sqrt{(\log d)/(6T)}.
$$
Use positive rational approximations from above for α and sufficiently close approximations for β. This preserves the floor lower bound on ν+αJ. With the notation of (1) in the determinant proof the total loss is bounded by
$$
 K'=\sqrt{6T\log d}+O(\sqrt W).
$$
Indeed A=H+O(1), dα² log(4/α)/β tends to zero since H>exp(2√W), and T/d=O(√W). This is O_K(√W) in the polynomial case and o(S) in the second case. It leaves ample margin for the strict budget 10S−o(1). The box labels lie in [0,1], and hence satisfy the extra restriction of the jet determinant.

With K' in place of K₀ in the counting argument, the bound for each pair becomes
$$
 L\le\sqrt{2(E_x+E_y)}+K'+O(\sqrt W).
$$
Here E_i is the sum on that leg of (log v_p(abc)−U)_+ times log min(ceil √W,ceil log p). For the first regime these logarithmic weights are at most log log W+O_K(1) on active primes, and in the second at most γ log W+O(1). Average over the three choices and use concavity and Σ log v_p(abc)≤(8/3+o(1))W. The stated estimates follow. In particular the low-dyadic consequence with coefficient 9/32 in round 177 follows subject to AHE7's stable-field comparison.

This route retains the weaker error constant in the jet inequality. It does not remove the IR44.2 premise for the unrestricted leading constant or the associated equality analysis. Neither growth rate proves a polynomial radical bound.
