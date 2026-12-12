# Actual mixed order for every depth at least five

Use the weight-four hypotheses of [Index](../021/Index.md), the actual rational period inputs AP63/65/67 of [AP69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/42-all-active-inverse.md), and the absolute lattice inputs of [Bound](Bound.md). Write

    t=5^d w,    d≥5,    a=ord₅(d),    c=ord₅(log₅ w)−1,
    m=min(a,c),    ε=1_{a=0 and c≥1}.

Here log₅(5)=0 and c=∞ is allowed. Then m is the largest exponent for which t is a 5^m-th power in ℚ₅. Write b for the order of Z in the pure zero-valuation quotient by H=X−rZ, ord₅(r)=d, and t₅ for the order of the unscaled line in the actual AP70 mixed image. Then

    t₅=max(m,b).
    If 5∤d,    ε≤t₅=b≤5+ε.
    If 5|d,    m≤t₅≤max(m,3).

In particular t₅=m when m≥3. When c<a the upper bound uses c even when a is arbitrarily large. This gives a uniform bounded excess over m. An absolute constant independent of m is impossible by [Deep](../022/Deep.md).

## Pure estimate and the extra digit needed for independence

Write Λ for the free image of integral pure cohomology and L for its valuation-zero kernel. Set s=ord_L(H), Z=C+A with C the normalized bottom. Use the sign convention of [Round 22](../022/Result.md). The estimates in Bound extend to d≥5. Indeed the possible loss 5 ord₅(n) for n≥2 is strictly less than (n−1)d, since n−1≥4 ord₅(n). Thus the Hodge coordinates of X and A have orders d and 2d. The [corrected GT24 cube](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/16-marked-prismatic-endpoints.md) has exponent 6. Together with integrality and [Bottom](../022/Bottom.md) this gives

    s≥max(0,d−6),   ord_L(A)≥2d−6>ε,   ord_L(Z)=ε.

Let h=5^(−s)H. The integral top valuation N and normalized logarithm λ=log₅/log₅(6) on Λ satisfy

    N(h)=N(Z)=0,    ord₅ λ(h)=d−1−s,    ord₅ λ(Z)=2d−1.

If b>ε, a unit multiple of h subtracted from 5^(−ε)Z produces a vector divisible by 5^(b−ε) in L. Applying λ gives b≤ε+d−1−s≤ε+5. This also excludes infinite divisibility. If a=0 then N(η)=d is a unit, so the mixed and pure quotient orders coincide by the integral projection along η.

Suppose henceforth a≥1, so ε=0. Contract to degree two by the integral second derivative in the top direction. Its factors on grades 0,1,2 are 12,6,2. The [CB69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/44-sharp-absolute-local-lattice.md) diagonal lattice applies in this degree since 5>2+2 and 5 divides 2d. Its last coordinate is divisible by 5³. Applied to h this gives d−s≥3. When b>0 write Z−u h=5^b V with u a unit and V integral. The contracted last coordinate on the left has order d−s since the Z term has order 2d. Thus b≤d−s−3≤3. For b=0 take V=Z and u=0.

In both cases V represents the primitive quotient vector and λ(V) is zero modulo five. Indeed for b>0 its order is d−1−s−b≥2. Also λ(h) vanishes modulo five. Hence λ modulo five is defined on Λ/ℤ₅h, and kills V there. Only a degree-two diagonal statement has entered.

## The reference and the two remaining columns

Set W=Z−(31/21)η. By Deep, W=−(31/21)R plus the even positive series (3/64)Σ over odd l of P_(2l). This tail lies in 5^(2d−6)L. To see the parameter bound directly, [AP42b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) gives the sum of the two moving analytic parts as a unit factor in each grade j times

    2^(−j) (H_j(t²)−2^(4−j) H_j(t⁴)).

The remaining scalar −36 is integral, and the same leading-term estimate and cube apply. In particular 2d−6>m. For m≥1 choose roots with shear divisible by 5^m. The binomial half connecting cocycle for R is divisible by 5^m, including the last coefficient of order at least 5m−1. For m=0 integrality follows from W itself, since Z and η are integral by Round 22, or by the coboundary correction in [Even](../022/Even.md). Thus U=W/5^m lies in Λ and

    N(U)=−(31/21)d/5^m,    λ(U)≡−(31/21)λ(t)/5^m mod 5.

When m=a, N(U) is a unit. When m=c<a, λ(U) is a unit. Either functional vanishes modulo five on h and V. This proves primitive independence of U and V in Λ/ℤ₅h because V was already primitive there. In particular the nonmatching case does not require an integral valuation-one lift or an assumption that the reference splits off the top.

In this free quotient the remaining mark η is a unit multiple of 5^b V−5^m U. Its order is min(b,m), and its wedge with Z has order b+m. Removing the saturated mark therefore gives b+m−min(b,m)=max(b,m). The use of the whole free quotient is justified by [AP70c](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md). The valuation-zero lattice is saturated in Λ, and Z represents a unit multiple of the unscaled line. These statements concern the local order before adding the global exponent a₅.

For example d=625 and w=6 gives a=4, c=0 and t₅≤3, whereas w=6^125 gives c=3 and t₅=3. Capped checks tested the numerical consequences of both cube exponents seven and six through depth 10000 and the leading-term inequality through index 10000. The sharper exponent six above uses GT24's corrected intersection allowance. The remaining uncertainty for m<3 in the ramified depth case is the pure order b.
