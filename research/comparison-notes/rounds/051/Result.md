# Small lifts on a fixed algebraic curve

**Local deductions pending review, BN-07.** Work with the [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). Write t=L/H, z=u/H and S=|f(t)−z|/w(t) for the physical size of the specified lift. The bounds apply to the minimum when its selected lifts obey the same restriction. Fix a proper algebraic subset of the (t,z) plane over the algebraic numbers. Constants can depend on it.

[IR32](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md) appeared during this calculation. Its fixed-relation argument gives the limiting coefficients 2/3 at the midpoint and 1 at other algebraic interior shapes. The statements below use its reduction to rational curves. The [comparison](Comparison.md) gives alternative checks of the period and contact arguments.

* For any κ>2/3, there are **O(1+log log X)** admissible triples with their specified lift on the fixed set, H≤X and S≤H^(−κ), for X≥3. This includes transcendental limiting shapes. For a fixed component of degree d in the parameter sense below it suffices to take κ>max(1/2,2/d) in the one-exception case and any κ>0 in the two-exception case.
* Near any fixed interior algebraic target of t, along this relation at sufficiently large height, S is bounded below by a positive constant times H^(−1/2). At 1/2 the stronger exponent is 1/3. At irrational algebraic targets the exponent is 1/3+ε for every ε>0. With two exceptional branches a negative power of log H suffices at every algebraic target.
* Along any sequence with S tending to zero on this fixed set some fixed prime has depth comparable to log H on a subsequence. With one exceptional branch, only primes dividing d can be responsible for unbounded parameter denominators. In particular d≥3.

These results leave room for very sparse exceptions approaching transcendental zeros. A count does not give a bound on the last exception. The branch and arithmetic arguments are detailed below and in [Spacing](Spacing.md).

## Inputs from IR32

Discard finitely many singular images and constant-t components when studying unbounded height. A fixed t fixes the primitive gaps, and only finitely many lifts there have bounded size. By IR32 §§1–3 a sequence with S tending to zero stays away from the cusps, has 0<z<1, and forces the normalization to be a projective line over the rationals with one or two exceptional points. This uses [Siegel finiteness, Levin pp. 2–3](https://arxiv.org/abs/math/0503699v1). The grid excludes reduction to those branches at almost all primes. The normalization parameter x has height log H/d+O(1), where d is the degree of the rational function t. No pole of z is worse than that of t. Each exceptional point lies over 0,1 or infinity. The compact real zeros of f(t)−z avoid them.

For one exceptional point take it to x=∞. Then x=a/b in lowest terms with b>0 supported on a fixed finite set. Permute the three boundary values as in IR32 §4 **for algebra only**, so the exceptional point lies above infinity. Write the transformed pair as A/C,U/C with A+B=C and deg A=deg B=d>deg C. We keep t,z for the original pair. Let P,Q,R be the monic squarefree parts of A,B,C respectively. IR32 gives

    PR | U,   QR | C−U,   PQ | U−A,
    dlog A=(1−U/C)ω,   dlog B=−(U/C)ω,   dlog C=((A−U)/C)ω,
    ω=dlog(A/B).

All three polynomials A,B,C are nonconstant. All three divided numerators are nonzero. The grid rules modulo p are preserved under the permutations because they simply permute the three vertex differences and the lift differences, up to sign.

## The denominator primes

Put m=d−deg C. The leading term of ω at infinity, writing it as a differential in x, is −m(C/A) dx/x to first order, since A/B=−1/(1−C/A). Comparing the equation for B gives

    (U/A)(∞)=d/m.

In a compact neighborhood avoiding infinity the integer b is comparable to H^(1/d). For any fixed p with v_p(b) unbounded take a subsequence tending p-adically to infinity in x. The transformed gap C relative to A then has p-adic order m v_p(b)+O(1), precisely the depth of that gap since the other two are units after primitive scaling. At such primes U/A is divisible by p by the grid, and divisible by eight at two once the depth exceeds four. Taking the limit gives

    v_p(d) ≥ 1+v_p(m),   or v₂(d) ≥ 3+v₂(m) at two.

Consequently b is a bounded factor times a number supported on primes dividing d. In particular d=1,2,4 cannot occur on an infinite sequence of small lifts in this case. This argument uses the actual dyadic congruence for each pair of vertices, also when their order is permuted. The total log depth on primes dividing d is at least (m/d) log H−O(1).

With two exceptional points take a rational parameter, represent it by a primitive integer pair and take the primitive binary quadratic form cutting out those two points. Its value has fixed finite prime support by the reduction avoidance, and absolute value comparable to H^(2/d) near the compact zeros. Some fixed prime therefore has valuation comparable to log H on a subsequence. The quadratic divides the product of the three homogenized gap forms, since each exceptional point lies over a boundary value. The forms representing t are relatively prime of the same homogeneous degree without common projective zeros. Their evaluated gcd on primitive pairs divides a fixed nonzero integer by Bézout in both charts. Hence the large valuation persists in the primitive gap product. This proves the deep-prime assertion in both cases.

## A strict improvement at algebraic targets

At an interior algebraic zero in the original coordinates, put e=ord(t−t₀), ℓ=min(e,ord(z−z₀)) in the parameter x at x=α. The size has order ℓ by [Comparison](Comparison.md). Both e and ℓ are preserved by the simultaneous boundary permutations. Each of P,Q,R has degree at least e by the logarithmic identities, so 2e≤d.

In fact **2ℓ<d**. Suppose equality. Then ℓ=e and P,Q,R each have degree e. The three divisibilities are equalities up to nonzero constants, say U=i PR, C−U=j QR, U−A=k PQ. Hence

    U/(C−U)=(i/j)P/Q,    (U−A)/U=(k/i)Q/R.

All these ratios are finite and nonzero at α, since PQR is a unit there. They differ from their values at α by terms of order at least e. Thus P−P(α)Q/Q(α) and R−R(α)Q/Q(α) are multiples of (x−α)^e by constants. The displayed ratios, and therefore the original t,z, lie in the field generated over the algebraic numbers by (x−α)^e/Q(x). This function has degree e since Q(α)≠0. But t,z generate the whole rational function field of the normalization. It follows that e=1, giving d=2, already excluded by the denominator test.

For irrational algebraic α each logarithmic numerator in IR32 has a zero of order at least e−1 at every conjugate, since its coefficients are rational. Thus d≥2(2e−1). If e≥2 this gives d≥3e, and for e=1 use d≥3. At the midpoint the extra vanishing of one of U,C−U,U−A gives d≥2e+ℓ, as in IR32. For irrational α at the midpoint this last inequality is strict relative to 3ℓ by counting the extra conjugate zero too.

For rational α the distance of a distinct parameter is at least a constant times 1/b. For irrational algebraic α the [Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf) gives at least b^(−1−ε) for each ε>0 eventually, by IR32 (4). Combining these inequalities with 2ℓ<d gives the stated exponent 1/2 with no loss. At the midpoint rational α gives exponent 1/3 directly and irrational α gives strict slack. At irrational algebraic targets we allow the arbitrarily small loss in 1/3+ε. These estimates apply in a sufficiently small fixed neighborhood of the target, with constants depending on the curve and target. There are only finitely many preimages and the zeros are isolated. The two-exception proof is in [Spacing](Spacing.md).
