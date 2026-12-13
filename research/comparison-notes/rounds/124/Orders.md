# Prime multiplicities in differences of powers from the surface inequality

**Conditional deduction for BN-01, pending independent review.** The geometric input is [IR44, Proposition 2, equation (3)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md) over the rationals. We use its normalization and all its hypotheses. The argument adapts the common-residue count in [IR43 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md). It uses neither the product-of-valuations bound nor the conjectured Hodge repair.

Let a>b≥1 be coprime integers. Put H=n log a, L=log n. For any prime p dividing aⁿ−bⁿ write e=vₚ(aⁿ−bⁿ). As n tends to infinity, uniformly in a,b,p, we obtain

    e ≤ (1+o(1)) H log L / L².                                  (1)

In particular let Rₙ be the product of primes where a/b has multiplicative order exactly n. Then

    log Rₙ ≥ (1−o(1)) (φ(n)/n) L²/log L.                        (2)

The point is uniformity even when the base changes. This is a lower bound on the radical contributed by one order. It is far below the nearly full radical in the [fixed odd support test](../123/Odd.md).

## A finite inequality

First assume p≥n. Take z=(a/b)ⁿ, so its height is H. The quantity A in IR44 is at most H. Indeed its finite term is log(aⁿ−bⁿ). When the real place is close the extra term makes the sum n log b. For each integer d≥2 put

    α=1/e,    0<β≤α,    s=ceil(2n/(ed)),    N=floor(n/s).

Assume N≥d. Take rational β, with real limits allowed below. The following estimate holds:

    log(N/d) ≤ ½ log d + α log(d)/(2β) + α H/d
                 + (d−1)/(2d) [ (α²/β) log 8 + β(H+log 8) ].       (3)

Use the N labels θᵢ=is/n for 0≤i<N. They are separated on the circle by at least s/n≥(α+β)/d, including the last gap. Set R=floor(p(d−1)/N)+1. Then NR>p(d−1), and since p≥n≥N, R≤pd/N≤p. Group all pairs (i,r), 1≤r≤R, by

    r (a/b)^(is) modulo p.

Some class contains d pairs with distinct labels, since each fixed label gives distinct residues. The [Lean file](../../formal/OrderLabels.lean) proves the counting and cyclic spacing steps.

Use the corresponding λᵢ=rᵢ(a/b)^(is) in IR44. At each prime outside S₁, the first branch of IR44 (2) subtracts θᵢ v(z), leaving v(rᵢ)≥0. At primes in S₁ the λᵢ are integral. At the chosen p their differences are divisible by p and α vₚ(1−z)=1, so the minimum there is at least one. This works even for the zero residue.

The real vector after dividing by the powers of z is exactly (rᵢ) in the real branch. Its modified norm is at most its Euclidean norm, also in the close case. Thus the comparison height is at most ½ log d+log R−log p. Combining with IR44.2 and R≤pd/N proves (3). The exact power labels remove the need to partition rounded exponents into boxes.

## Optimizing at a single prime

Write T=H/e. If T≥L²/log L there is nothing to prove in (1). Otherwise choose d=ceil L. We have T≥log p≥L and e≥n log(2) log L/L². Thus s=O(L/log L), N≥d for large n and log(N/d)≥L−O(log L).

Take β=α sqrt(log(d)/T) by continuity in (3). The two terms α log(d)/(2β) and βH/2 sum to sqrt(T log d). The terms containing log 8 are o(1), since α≤L²/(n log(2) log L). Consequently

    L ≤ sqrt(T log d) + T/d + O(log L).

Here T/d=O(L/log L)=o(L), which proves (1) when p≥n. All constants in this argument are independent of the base.

## Removing the prime restriction

For any odd prime p dividing aⁿ−bⁿ let t be the order of a/b modulo p. Then t divides n, p≥t+1 and

    e = vₚ(aᵗ−bᵗ) + vₚ(n/t).

For t≤√n this is at most √n log a/log 2 + log n/log 2. For t>√n use the result already proved at t. The function x log log x/(log x)² increases for all sufficiently large x, so (1) follows with the same leading constant. For p=2 and a,b odd, e≤v₂(a²−b²)+v₂(n) by the elementary two-adic lifting formula. This is negligible as well.

Consequently, across **all** coprime positive bases,

    log rad(aⁿ−bⁿ) ≥ (1−o(1)) L²/log L.

Indeed log(aⁿ−bⁿ)≥(n−1) log a, and each prime contributes at most the bound in (1) times its logarithm. This estimate does not require a product bound on the valuations.

## Isolating a single order

Write Φₙ(a,b) for the homogeneous cyclotomic value. Möbius inversion and 1−(b/a)ʲ≥1/a give

    log Φₙ(a,b) = φ(n) log a + O(τ(n) log a),

where τ counts divisors. For n>2 the contribution from primes of order smaller than n to this logarithm is at most log n. Here are details. For odd p dividing aⁿ−bⁿ let t be the order of a/b. At every multiple tm the valuation is vₚ(aᵗ−bᵗ)+vₚ(m) by lifting the exponent. Inverting on divisors gives the initial valuation at t, a single copy at t pʲ for j≥1, and zero elsewhere. For p=2 and both bases odd, the valuations at indices 1 and 2 are v₂(a−b) and v₂(a+b), then one at higher powers of two and zero elsewhere. Thus every nonprimitive factor at n>2 occurs once and divides n.

All remaining primes have p≥n+1. Applying (1) to their valuations gives

    (φ(n)−τ(n)) log a − log n ≤ (1+o(1)) H log L / L² · log Rₙ.

This yields (2) since τ(n)=n^o(1) and φ(n)=n^(1−o(1)). For an elementary justification, fix η>0. For all sufficiently large primes q one has j+1≤2ʲ≤q^(ηj) and (1−1/q)⁻¹≤q^η. For each remaining prime the ratios to q^(ηj) are bounded independently of j. Multiplying gives τ(n) and n/φ(n) both Oη(n^η).

Orders are disjoint. Summing (2) over any divisors m of n with m≥Y gives a lower bound for log rad(aⁿ−bⁿ) with uniform relative loss tending to zero as Y grows. More explicitly, with τ(n) the divisor count,

    log rad(aⁿ−bⁿ) ≥ (1−o(1)) [τ(n) φ(n)/(4n)] L²/log L.

Take Y=exp(√L). For m|n, φ(m)/m≥φ(n)/n, and log log m≤log L. The sum of (log m)² over all divisors is at least τ(n)L²/4 since the mean of log m is L/2 by pairing complementary divisors. Discarding m<Y costs at most τ(n)L. For powers of a fixed prime the resulting lower bound has order (log n)³/log log n.

The [checker](check.py) exercises the residue construction and the cyclotomic decomposition. It does not validate IR44.2 or the asymptotic argument.
