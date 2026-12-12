# Integral difference between pure and mixed kernels

Under [Result](Result.md) let K=ker λ on the pure lattice A, and H_mix the free mixed localization kernel, meaning the kernel between free images as in [Rank](Rank.md). Write E₀=A∩E and P₀=B∩P for the saturated global and local marks. Then

    0 → K → H_mix → (λA∩P₀)/λE₀ → 0

is exact. Indeed [Reduction](Reduction.md) gives H_mix=λ⁻¹(P₀)/E₀. The last map is localization modulo λE₀ and K∩E₀=0 by rational independence at p. The quotient is cyclic of order p^(s−a) since P₀ has basis λη,h₀, λE₀ has basis λη,p^s h₀, and the least power taking h₀ into λA is p^a. In particular s−a is also the maximal precision at which H (the global second mark after subtracting the valuation direction) agrees with K. This follows by applying λ to H∈K+p^r A, just as in Result.

On the [common prime family](Family.md), the resulting two contributions satisfy, per weight,

    Σ a_p log p + Σ log [H_mix,p : image K_p] = (D−k−1) log(n(n−2)).

Here a_p denotes the pure order exponent of [h₀], unrelated to CB98's global line scale. The first term is a pure defect in the marked direction and the second is an integral kernel index. Rational equality of the kernels misses the entire second term. Neither is asserted to equal a global height loss.

## When the mixed defect is small

In B/λA the relation is c[h₀]+p^j[w]=0. By definition p^m[w]=u[h₀] for some integral u. If m<j−v, then

    (c+p^(j−m)u)[h₀]=0,   hence a≤v.

Indeed if v<s the coefficient has order v, and if v=s the conclusion is automatic. Thus b≤m+a≤m+v. In particular m=0 forces a kernel index at least p^(s−v), and for v=0 forces exact agreement of Y with K modulo p^L. Conversely a>v forces m≥j−v. This identifies a way to certify a nonzero mixed defect by disproving a kernel congruence of the original mark. No vanishing of residual global cohomology is assumed.

If v=0 then [h₀] generates the same subgroup as p^j[w], also for s=0 when both vanish. Consequently a=max(0,b−j) and m=min(j,b). For j=1 the possibilities are particularly simple. Either m=0, b=0 and the full s+1 digit kernel congruence holds, or m=1 and b is somewhere between 1 and s+1. The mixed exponent alone cannot distinguish these latter cases.

## Uniform bound after audit

Taking orders of c[h₀]=−p^j[w] yields max(0,a−v)=max(0,b−j) because a≤s. Hence m≥min(b,j)−v by m≥b−a and the two cases b≤j and b≥j. In particular m=0 forces congruence at precision L−v. The [audit](result-review.md) supplies a counterexample to precision L when v>0. The [Lean file](../../formal/PureDepth.lean) checks this arithmetic and the two explicit column operations.
