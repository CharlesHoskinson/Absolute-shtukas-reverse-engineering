# A growing band with squarefree bases and large boundary index

Fix C₀>0. Use the same reconstruction hypotheses as [Round 24 Growing](../024/Growing.md), in particular the [local order result](../024/Result.md) with the rational period inputs, nonzero rational matching images, and the common indexed and ramification hypotheses of [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md). Write I_k for its exact boundary evaluation index at weight k and D_k^bdy for the scaled boundary line. Take all even weights 4≤k≤C₀ h^(1/5), with direct sum finite lattices and an orthogonal sum of the benchmark or CB100 Deligne metrics. Along an unbounded sequence of primitive positive triples of height h=log C,

    log ∏_k I_k ≥ h − O_{C₀}(h^(4/5)),
    deg ⨁_k D_k^bdy ≤ −5h/6 + O_{C₀}(h^(4/5)).

The same triples work for the whole band. The first estimate uses only the finite hypotheses. These estimates concern the total index and total arithmetic degree. The degree loss per weight in this argument is sublinear. The squarefree construction supplies an index lower bound absent from the degree-only cancellation in Round 24, at the cost of a smaller guaranteed degree loss.

## Choice of scale and roots

Let ℓ run through sufficiently large odd primes and put

    D=ℓ−1,    e=⌊2D⁴/(3 C₀⁵ log ℓ)⌋−12,    q=ℓ^(e+1),
    N=10⁶ q^(3/2).

Take e≥1. We can use a real endpoint N in all interval counts. Require n odd and n≡1+ℓ^e modulo q. For F(x)=x^D−(x−2)^D one has F(1)=0 and F′(1)=2D, an ℓ-unit, so ord_ℓ F(n)=e. Both bases are units at ℓ. We choose N/2<n≤N such that n and n−2 are squarefree. This provides the two other depth witnesses directly, without an extra fixed progression.

## Uniform squarefree count

This is the [Round 23 varying progression sieve](../023/prior.md) with the auxiliary prime now also varying. The simultaneous parity and root conditions leave at least N/(4q)−1 candidates. Put y=N^(1/3). For each prime p≤y other than 2 and ℓ the two forbidden square classes exclude at most 2N/(4qp²)+2 candidates by the Chinese remainder theorem. Summing uses

    2 Σ_{m≥3} m^(−2) ≤ 2(1/9+1/3)=8/9.

For p>y write the affected base as m p², m≤N/y². The prime ℓ is impossible and m is an ℓ-unit. For each m and either base the required square modulo q is a specified unit. It has at most two roots modulo an odd prime power by simple lifting. Counting all integers up to √(N/m) in those classes, the two bases together exclude at most

    Σ_{m≤N/y²} 4(1+√(N/m)/q) ≤ 4N/y²+8N/(qy).

Thus at least N/(36q)−1−6N^(1/3)−8N^(2/3)/q candidates survive. With the given scale this is

    (10⁶/36−600)√q−80001,

positive for large q, with no dependence on ℓ in the sieve constants.

## Heights and the band endpoints

Take A=(n−2)^D, B=F(n), C=n^D. The bases are odd and differ by two, so they are coprime. This proves primitivity and makes P=n(n−2) squarefree. The three odd witnesses, one divisor of each base and ℓ for B, have depths D,e,D. The smaller summand is B since B/C≤2D/n. Relabel the summands accordingly for the real formulas. Uniformly in the chosen survivor,

    log n = (3/2)(e+1)log ℓ + O(1)
          = D⁴/C₀⁵ + O(log ℓ),
    log n ≤ D⁴/C₀⁵ − (33/2)log ℓ + log(10⁶).

In particular h=D log n=D⁵/C₀⁵+O(D log D) and

    0 < D−C₀ h^(1/5) = O_{C₀}(log D / D³).

The strict side prevents the weight D entering the band. Since D is even, the number of even weights starting at four is exactly r=D/2−2 for large ℓ. Also (e−1)log ℓ=(2/3)log n+O(log D).

## Accounting at each weight

For each k exclude primes ≤D, the prime ℓ, divisors of e and its weight-specific scalar, smoothing and normalization exceptions. By [CB47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/28-cyclotomic-inverse-mass.md) and AP20 their total log mass is O_{C₀}(D log D), since log e=O_{C₀}(log D). This estimate is applied separately at each weight. The squarefree survivor was fixed before these exclusions.

At every other p dividing P the matching depth is d=D, so p>d≥k+1. The local order result gives t_(p,k)≥1. To see the global exponent is zero there, the three witness depths and split Tate ramification factors are p-units. The [AP19–20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) tests therefore force integral indexed coordinates. The f-row has denominator at most three and a nonisolated cyclic difference has unit f-value and is integral outside the excluded primes. Apply AP70.3 to obtain a_(p,k)=0. Elsewhere the index exponents are nonnegative by localization. Thus

    log I_k ≥ log P−O_{C₀}(D log D)
            = 2h/D−O_{C₀}(D log D).

For all coefficient primes together, the same three witness tests place the indexed lattice inside (2De)⁻¹ times the standard lattice. The reverse comparison costs at most AP20's weight denominator of log size O(k log(2+k)). Pushing by the f-row and using a unit-coordinate cyclic lift bounds the full finite discrepancy by O_{C₀}(D log D). The [CB46](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/27-all-weight-real-rank.md) real estimates with CB43's quotient identity, and the [CB100](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md) correction where applicable, cost O(k log(2+k+h))=O_{C₀}(D log D). Therefore CB98 gives

    deg D_k^bdy = log R_*−h−log I_k + O_{C₀}(D log D).

The radical satisfies R_*≤2P B/ℓ^(e−1). The factor two allows the dyadic convention. Using B≤2D n^(D−1) gives

    deg D_k^bdy ≤ −log n−(e−1)log ℓ+O_{C₀}(D log D)
                 = −5h/(3D)+O_{C₀}(D log D).

## Total estimates

Add the bounds over r=D/2−2 weights. The direct sum index is multiplicative and the orthogonal determinant degree additive. Explicitly,

    log ∏_k I_k ≥ h−4h/D−O_{C₀}(D² log D),
    deg ⨁_k D_k^bdy ≤ −5h/6+(10/3)h/D+O_{C₀}(D² log D).

Since D∼C₀h^(1/5), these imply the two announced estimates. There is no conclusion here about a coupled lattice, a determinant with a different normalization, a lower bound for the full compact-support dual, or a real metric unrelated to the stated comparisons.
