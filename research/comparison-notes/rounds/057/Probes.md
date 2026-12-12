# Uniform probes for prime radicals

Fix a prime l, a degree cap d and a height exponent C, all independent of X. Let P range over nonconstant integral polynomials of degree at most d and coefficient magnitude ≤X^C which are not l-th powers over C(x). Allow nonzero rational multipliers c of numerator and denominator magnitude ≤X^C. Put w=ceil(log₂(X+1)) and B=w². The following is a written argument.

There is a common ordered list of B distinct integers n in [0,X] such that for every (P,c), any number field K containing an l-th root of every nonzero cP(n) satisfies

    log_l [K:Q] ≥ (1−o(1))B,
    D_K ≥ ((l−1)/l²−o(1)) B log X.

The list may avoid a prescribed set of O(B) points. In particular it can be disjoint from the previous sparse sample. All estimates are uniform for the fixed caps. Selection by exhaustive minimization is finite and can be expensive.

## The price of a repeated radical class

Write P=hR with positive content h and R primitive. For each nonzero R(n) take the positive l-th-power-free part t(n) of |R(n)|, so |R(n)|=t(n)u^l with u integral. For fixed t and sign the pairs (n,tu) lie on

    y^l = ±t^(l−1) R(x).

This curve is absolutely irreducible. Over C(x), a root generates a splitting field since all l-th roots of unity are present. Its Galois group embeds into the group of l-th roots of unity, and is nontrivial by the nonpower assumption. Its order is therefore l. Primitivity in y gives the polynomial assertion.

The number of n for each t is O_{d,C,l}(X^(1/l) log X). Apply the [disk determinant proof](../056/Fields.md) with s=l and rational integer ordinates. To spell out the height adjustment, t≤(d+1)X^(C+d) and all roots on |x|≤3X are bounded by X^A for fixed A=C+d+3 for large X. Replace the 2 log X in that proof by A log X. Use k=ceil(log X), N=l(k+1), and disk windows of radius exp(−10(A+1)(l+d)) times R₀^(1−1/l) for disks of radius R₀≥1. The term (1/l−1)log R₀ is nonpositive. The negative window term dominates A(l−1)log X+4log N+O(1). There are O_d(1) branch points, and dyadic summation gives O(X^(1/l)) windows, with O_{d,l}(log X) integers per window by Bézout. The two signs cost a factor two.

## New primes at one step

For each pair separately keep a set S of primes, initially containing those dividing lhc (including the denominator), and subsequently also every prime of each earlier nonzero R(n). The sum of log p over S is O_{d,C,l}(B log X). For uniform random n in [0,X], excluding the at most d zeros in sums, let

    old(n) = ∑_{p in S, p divides R(n)} log p.

The average of old is O(log log X). Indeed R is nonzero modulo every prime, so each p hits at most d residue classes. Thus the average is at most

    d ∑_{p in S} (log p)/p + d ∑_{p in S} log p/(X+1).

Split the first sum at Z=max(2,∑_{p in S}log p). The tail is at most one and the initial sum is ≤log Z+O(1). To see this, bound log((floor Z)!) from below by summing floor(floor Z/p) log p, with an O(Z) rounding cost by the prime number theorem, and from above by floor Z log Z.

Let U=2^ceil(√w). The proportion with old(n)>log U is O(log w/√w). Also only O(log X/U) of the arguments in proportion have t(n)<X^(1−1/l)/U by the repeated-class estimate. Hence outside a proportion o(1), the product J of primes outside S dividing t(n) satisfies

    J ≥ X^(1/l) / U².

Indeed t(n)≤(J exp(old(n)))^(l−1). This reasoning holds after *any* previous choices, and still holds on deleting O(B) prohibited or already selected arguments. A successful step is a nonzero value passing the test J^l U^(2l)≥X. This is an integer comparison. No limit-dependent constants enter the rule.

## Choosing one list for all polynomials

There are X^O_{d,C}(1) pairs. At each step weight each pair by 2 to the number of its failures so far. Choose an available integer minimizing the total weight after the step, breaking ties by least integer. Update the sets even on unsuccessful nonzero steps. Since a uniformly chosen argument fails for each pair with probability at most ε_X=o(1), the total weight grows by at most a factor 1+ε_X by averaging. After B steps the log of the total weight is O(log X)+o(B)=o(B). Thus every pair has o(B) failures. The nonpower condition can be checked by factoring over Q and inspecting multiplicities, as all characteristic-zero irreducible factors are separable.

## From new primes to costs

At every successful step choose a prime p counted in J. For large X the bound on J is greater than one. The valuation of cP(n) at p is nonzero modulo l and every earlier nonzero radicand is a p-unit. The earlier chosen radicals generate a field unramified at p, since p∤l and adjoining an l-th root of a local unit is unramified there (the defining polynomial has unit discriminant). Every prime above p after adjoining the new root has relative ramification index divisible by l by taking valuations. Thus the relative degree is l. Each successful step multiplies the degree by l, even when K is not Galois.

For every p counted in J, every prime in K above p has ramification index divisible by l. The different exponent is at least the index minus one. Consequently p contributes at least (1−1/l)log p to D_K after dividing by [K:Q]. These sets of primes at successive steps are disjoint. Summing the lower bounds on log J gives the asserted result. This uses the same different normalization as [SC1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/finite.md). Only nonzero values are ever used for the field argument.
