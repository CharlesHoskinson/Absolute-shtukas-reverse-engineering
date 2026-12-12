# Large rational kernels together with linear pure divisibility

Fix C₀>0. Assume [Result](Result.md), [Rank](Rank.md) and the weight normalization estimates used in [Round 25](../025/Family.md). There is a sequence of primitive triples A+B=C with h=log C tending to infinity such that for **every** even 4≤k≤C₀h^(1/5) on the same triples the following hold.

* At each retained coefficient prime p below, the rational mixed localization kernel has dimension at least a positive constant times h^(3/5)/log h.
* Across these primes, for that weight, the long pure directions of Result satisfy

      Σ b_p log p + Σ (L_p−b_p) log p = Σ L_p log p
          ≥ 2h − O_{C₀}(h^(4/5) log h).

The terms on the left are the pure finite localization defect of the chosen directions and the depth of their congruences to the integral kernel. Here b_p is the order exponent in Result, not CB39's quotient order. The bound holds even for any convex average over these weights. No sum over weights is needed.

## A progression with many forced active places

Let t grow through integers congruent to 2 modulo 6. Set D=t², X=2^(t³), and take R to be the largest power of two ≤t³/16. Require n to be odd, n≡4 modulo 9, and n≡1 modulo every prime 5≤r≤R. The modulus M=18∏_{5≤r≤R}r satisfies M≤18·2^(2R)≤18 X^(1/8). Indeed for each dyadic interval (a,2a] the primes divide the central binomial coefficient at 2a, at most 2^(2a). Sum the dyadic exponents. Both n and n−2 are units at every divisor of M.

Choose X/2<n≤X with n,n−2 squarefree. Among at least X/(2M)−1 candidates the exclusions at every prime r≤√X coprime to M cost at most X/(Mr²)+2 by counting both progressions. Since 2Σ_{m≥3}1/m²≤8/9, the survivors number at least X/(18M)−1−2√X, positive eventually. No distribution theorem in growing moduli is used.

Put A=(n−2)^D, B=n^D−(n−2)^D, C=n^D. Oddness gives primitivity. D is even so every odd prime through R divides B. At 3 the order is exactly one by expansion at 1 with derivative 2D a unit. All odd divisors of ABC are active by [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md). For a direct prime count, the central binomial coefficient at R is ≥2^R/(R+1) and each prime contributes at most R since each term in the factorial valuation difference is 0 or 1. Hence π(R)≥(R log 2−log(R+1))/log R. Since h=(log 2)t⁵+O(t²), N≥π(R)−1 and k=O(t), the rank bound follows from Rank.

## Divisibility budget

Take p dividing n(n−2) outside the normalization exceptions for k, p>D and p>k+2. The three channel witnesses have depths D,1,D, all p-units. Both bases avoid all primes ≤R, and R>D eventually. Squarefreeness gives d=D at each retained p. The total cost of the exclusions is at most O_{C₀}(D log D), by the same CB47 estimate as in Round 25. Consequently

    Σ log p ≥ 2 log n − O_{C₀}(D log D).

For each such p, L_p≥D−k by Result, so the sum is ≥2h−2k log n−O(D² log D), as claimed. In fact only normalization exclusions remain for large t, giving the smaller error O(k log n+D k log(2+k))=O_{C₀}(h^(4/5)). This refinement uses the weight-wise CB47 bound O(k log(2+k)) on exceptional log mass.

The argument produces a large index for *pure* classes restricted only at p. These pure classes and their integral kernel corrections can vary with p. The two summands have no separate lower bounds here. The mixed quotient removes a potentially large part of this index, and an independent real metric estimate is still needed. In particular there is no inference of linear mixed loss per growing weight or a lower bound on a single global Selmer group.

## Common prime set with no exclusions

Adopt the [review refinement](family-review.md). Before selecting n, impose n≡1 also at every weight-normalization exceptional prime above R for even k≤C₀(log 2)^(1/5)t, an upper bound for the final cutoff. These primes add O_{C₀}(t² log t) to log M by CB47, so the enlarged M is ≤X^(1/4) eventually. The same count with this M gives a survivor. The congruences make both bases prime to all exceptions. On this sequence one can take **every** p dividing n(n−2) at **every** weight, giving

    Σ L_p log p ≥ (D−k) log(n(n−2)) ≥ 2h−O_{C₀}(h^(4/5)).

The same estimate with s=D−k−1 replacing L_p holds for the aggregate marked exponents in [Kernel](Kernel.md).
