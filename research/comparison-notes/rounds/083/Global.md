# A simultaneous global minimum for the finite trace contribution

Conditional on [Minimum](Minimum.md) and the fixed pulled-back coordinate hypothesis. This is a finite-place statement, pending independent review. Let F be a number field with full coordinate images of lengths ℓ_v in the ordinary or positively marked differential targets. Assume finite support. This holds when marks have finite support, since the ordinary differential vanishes off ramification. Choose layers k_v≥1 and use those same layers at all places above v.

For a finite extension L/F, sum z_w log p weighted by [L_w:Q_p]/[L:Q] over all finite w. The minimum over such L equals

    Σ_v [F_v:Q_p]/[F:Q] · G_{p,k_v}(ℓ_v/e_v) log p.

The lower bound follows from the local degree identity. For attainment choose for each v in the support a global element a_v of valuation one at v, for example in the prime ideal outside its square. Adjoin one p^(k_v)-th root of a_v for each such v and take the compositum. In each completion above v the corresponding root generates a minimum-attaining extension by Eisenstein, even if the other adjunctions are ramified. Further extension preserves equality. The degree is at most the product of these exponents. This can be large. No bounded-degree descent estimate is asserted. The resulting minimum is invariant on replacing F by any finite extension with pulled-back data, by the same degree identity.

## Consequences

The intervals [s_d,s_{d−1}] with s₀=1 partition [s_k,1]. The slopes of G there are (p−2)/(p−1)+w_d, increasing weakly from left to right. Below s_k the slope is (p−2)/(p−1), above 1 it is 1. Hence G is convex, increasing weakly and 1-Lipschitz. For common k above p, Jensen bounds the p-part from below by log p times G evaluated at the mean normalized length. Maximum loss relative to x occurs at x≥1 and is exactly

    1−G_{p,k}(1)=p(1−p^(−2k))/(p²−1)

by the finite geometric sum. For the marked coordinate t=p over Q the input x is 1 at p, and the global minimum attains this loss. Thus the original normalized measurement need not be invariant. At p=2, k=1 it drops from 1 to 1/2 in Q(√2) in units of log 2.

Let G_{p,∞} use weights p^(−d) at every d≥1. The finite and limiting formulas differ by at most p^(−2k)/(p−1) + Σ_{d>k} p^(−2d). This bound times log p is summable uniformly for k≥1. At 2 the limiting function on [0,1] is the piecewise linear interpolation of x²/3 at consecutive dyadic points and at zero. Indeed on [s,2s] for s=2^(−d) the tail contributes s²/3 and the active term is s(x−s). The excess over x²/3 is (x−s)(2s−x)/3. For k finite the maximum shortfall below x²/3 on [0,1] is 4^(−k)/3, attained at x=2^(−k). Below that point G is zero. On [2^(−k),2^(1−k)] the difference G−x²/3 is concave and is minimized at an endpoint. Above this interval G exceeds the limit by 2·4^(−k)/3. Thus the quadratic lower coefficient 1/3 at increasing depth is sharp. For e=2 and ℓ=1, for instance, the root adjunctions give limiting normalized value 1/12.

This computes the infimum separately at each finite layer and then takes the limit of those numbers. It does not claim a single finite extension realizes the whole limiting tower, or that the trace comparison gives a lower bound for the input geometry.

## Degree control

For nonempty finite support let N be the least common multiple of the p^(k_v) on the support. By the Chinese remainder theorem take one integral a of valuation one at every support prime, prescribing it modulo each prime square. The single extension defined by X^N−a has degree N by Eisenstein and contains every required local root by taking powers. Thus multiplicity of places over one p costs no extra degree.

For any tolerance η>0 and k_v≤K, it suffices to include primes p<1+1/η. This costs degree at most the product of p^K over these rational primes (the empty product is one). The remaining normalized measurements lie between G(x) and x. Their total excess over the minimum is at most η times the normalized full input sum because x−G(x)≤x/(p−1). This bounded-degree approximation does not bound the discriminant of the auxiliary field.
