# A sublinear count for the full exceptional Hodge grid

**Local deduction on the pinned Frey formulas.** Among primitive positive ordered triples L+R=H≤X with the even gap divisible by 16, at most

    X^(6/7) exp(O(log X / log log X))

admit any interior integral lift on the actual reduced grid. In particular this bounds the number with full rational Hodge-extension size S≤1, including exact splittings. The estimate applies before evaluating any elliptic integral. It improves the X^(1+ε) exceptional count in [CP-082 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/110-hodge-power-part-density-and-review.md) on the rational high-dyadic domain. A second count gives a typical size of H^(2+o(1)). Neither estimate is a uniform bound for Milestone 2.

## Three simultaneous congruences

The three vertices are 0,L,H. Label them v₁,v₂,v₃ in any order. Let x,y,z be the [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) divisors of the edges opposite v₁,v₂,v₃ respectively. For an odd gap use its radical. For an even gap use its odd radical times four at dyadic valuation four, and times eight above four. Each divisor divides its gap and contains every prime of that gap. The three divisors are pairwise coprime. Put M=xyz.

A lift u is an integer congruent to either endpoint of each edge modulo its divisor. Thus the three signed quotients

    a=(u−v₁)/(yz),     b=(u−v₂)/(zx),     c=(u−v₃)/(xy)

are integers. For now exclude u at a vertex. For the signed residual factors we have

    U=(v₂−v₃)/x = yc−zb,
    V=(v₃−v₁)/y = za−xc,
    W=(v₁−v₂)/z = xb−ya.

In particular aU+bV+cW=0. The prime support of each of U,V,W is contained in that of x,y,z respectively. All three residual factors are nonzero and pairwise coprime in absolute value. An interior lift cannot equal L since the divisor of H exceeds one and is coprime to L.

## A uniform elementary support bound

In the argument below a factor E(X) denotes exp(O(log X/log log X)) for large X. It absorbs fixed powers of log X and fixed products of such factors. Given any nonzero integer m of absolute value at most X^C for fixed C, there are at most E(X) nonzero signed integers of absolute value ≤X supported on its prime divisors.

Indeed there are at most √log X primes below √log X, each allowing O(log X) exponents, at log cost O(√log X log log X). There are O_C(log X/log log X) larger prime factors of m. The sum of their exponents in a candidate is at most 2 log X/log log X. Counting weak compositions by a binomial coefficient gives the claim, including signs. A fixed constant in the height bound is harmless. The exclusion m=0 is essential.

## Recovering two edge divisors

Given x,U,a,b,c, form the two known integers

    P=aU+xbc = yac−bV,       T=xbc−aU = cW+zab.

Their difference is 2aU≠0. If P≠0, every prime in V divides y, hence P. There are at most E(X) possible V when the distances |u−vᵢ| are polynomially bounded in X. Each fixes

    z=(V+xc)/a,      y=(U+zb)/c.

If P=0 then T≠0 and every prime in W divides T. Choose W in at most E(X) ways and recover

    y=(xb−W)/a,      z=(yc−U)/b.

The signed factors fix the oriented edge differences and therefore the normalized vertices since the minimum vertex is zero. The lift follows as well. The example (0,7,16) with u=28 has P=0 in the displayed vertex order. Discarding this branch would leave a gap for exterior points.

## Counting in two ways

Work in dyadic boxes for x,y,z, relabeling so x≤y≤z. Below, bounds involving x,y,z,M refer to their scales within a box, up to absolute factors. Suppose all distances |u−vᵢ| are ≤B with X≤B≤O(X³). Count triples admitting such a nonvertex lift, once per triple.

* Two edge lengths determine the third up to finitely many orderings. For x,y there are O(xy) pairs of divisors and at most E(X) choices for U,V by the support bound. This gives E(X) M^(2/3).
* Choose x and then U in O(x) and E(X) ways. Since a,b,c are nonzero, the number of choices for them is at most a constant times B³/M², by multiplying the three individual bounds. Reconstruction gives a total at most E(X) B³/M^(5/3).

Split at M=B^(9/7), using the first count below and the second above. Summing the boxes costs only E(X). The result is E(X) B^(6/7). For interior lifts B=X. AHE14 proves that S≤1 forces an interior lift, proving the announced exceptional count. This counts triples, not all of their lifts.

## A third count for the typical scale

For M≥B fix U,V,W in O(X³/M) ways using only their sizes. Fix a,b, which determines c since W≠0. For fixed a,b,c the possible x lie in one class modulo |a|. Indeed subtraction of the edge equations for two solutions gives

    (x′−x)b=(y′−y)a,     (x′−x)c=(z′−z)a.

Thus a divides (x′−x)U and (x′−x)V. Coprimality gives the claim. Each x then determines y,z. There are O(1+x/|a|) choices. As |a|≪Bx/M≪x, summing over a costs O(x log(2X)), while b has O(By/M) choices. Thus this third bound is

    E(X) (X³/M) Bxy/M ≤ E(X) X³ B / M^(4/3).

Balance it with the first count at M=(X³B)^(1/2), which is at least B when B≤X³. For B a constant times X³ use the trivial X² bound. The resulting estimate is E(X) X B^(1/3).

Since 0<f<1 and w₀≤1/π in [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), a lift of size ≤T has all distances ≤X(1+T/π). If u=0 then R=1. If u=H then L=1. These contribute O(X) triples and cannot be ignored for T>1. For 1≤T≤X² we have

    #{S≤T} ≪ X + E(X) min((XT)^(6/7), X^(4/3) T^(1/3)).

At T=1 the separate interior result removes the X term. At T=X^(2−ε), 0<ε<2, the third count gives O(E(X) X^(2−ε/3)). Conversely S≤M/(2Hw₀)≪H² log(2H) by nearest-point rounding and the [elliptic bound](../011/Result.md). Since AHE14 gives ≫X² eligible triples, for every fixed ε>0 the proportion with H^(2−ε)<S<H^(2+ε) tends to one. This concerns the full multiplicative size. It allows sparse families of arbitrarily small values.

## Scope

The [field comparison](Fields.md) handles the fixed stable field and bounded discriminant costs separately. [GridCount.lean](../../formal/GridCount.lean) proves algebraic identities, conditional support transfers, uniqueness and spacing. The factor counts, Hodge inputs and asymptotic deductions are written proofs. No asserted arithmetic height inequality is used as input.
