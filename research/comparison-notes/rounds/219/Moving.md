# Counting Frey lifts with deep divisibility at varying primes

On the primitive high-dyadic [Frey grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), order the four distinct integers 0,L,u,H for an interior lift. Let Δ be the product of successive distances and put

    R=H−L,   D=lcm(u,|u−L|,H−u),   W=LRH D.

For a set of primes S write [W]ₛ for its part of W with full multiplicity. S can be chosen separately for each lift. Its cost here is the product of the primes in S. Take X≥2 and B≥1. All counts are of distinct primitive pairs (L,H) with H≤X admitting an interior lift and a set S of cost at most B satisfying the indicated conditions.

**Moving primes.** At most B X^o(1) such pairs have [W]ₛ ≥ Δ.

**Small physical size.** For 0<σ≤1 and Q≥1 the number with physical size at most σ and [W]ₛ ≥ Q is at most

    B X^o(1) (1 + X/Q^(1/3) + σ X³/Q).                              (1)

This bounds the number of actual minimizing lifts up to a factor of two. At most two points of the grid progression tie for nearest to the real center, and AHE14 excludes exterior lifts at these sizes. In particular, if σ=X^(−κ) and Q=X^(3−3κ/2) for 0<κ≤2, the count is at most B X^(κ/2+o(1)). There is no hypothesis on a curve containing these points. These are proposed bounds pending independent review.

The [fixed-prime result](../218/Depth.md) gives an eventual pointwise estimate with a power loss. Here a determinant replaces the Subspace Theorem, giving a count uniform in the allowed cost. A sparse sequence of exceptions could still contain every counterexample of interest.

## How many points can a plane hold?

Use vectors (L,H,u). Any collection of rank at most two in the box represents X^o(1) primitive pairs, uniformly. In rank one primitivity gives at most one. In rank two a normal vector given by the cross product of two members has entries at most 2X² in absolute value. Evaluate its linear form at

    (0,1,0), (1,0,0), (1,1,1).

At most one value vanishes. Otherwise the plane forces u=0,L or H, excluded since d_H divides u and is coprime to L, with d_H>1. Every prime dividing L,H or R divides the corresponding value by the grid congruences, including at two. Thus two specified gaps are supported on the prime divisors of a nonzero integer of absolute value at most 36X⁴. Each has X^o(1) possibilities. They determine L,H. This is why the count concerns pairs. A plane independent of u can contain many lifts above the same pair.

## Divisibility classes

Discard primes not dividing W. There are at most B squarefree products. For each p retained, record one gap with largest p-valuation a and one lift distance with largest p-valuation b, breaking ties in a fixed order. Then v_p(W)=a+b. The product q=∏p^(a+b) divides the determinant of any three rows in this class. Indeed the gap and signed lift distance extend to a unimodular basis of forms by adding another gap. Factor p^a and p^b from the two columns, independently at each prime.

There are X^o(1) records per product. To see both counting estimates, k distinct primes of product at most X^6 satisfy (k+1)!≤X^6, so k=O(log X/log log X). The 9^k choices of forms and the binomial coefficient counting 2k nonnegative exponents of sum ≤6 log₂ X contribute X^o(1), by the bound (en/k)^k for binomial coefficients. The same estimate applies to integers ≤X supported on the divisors of an integer ≤36X⁴, changing the absolute constant.

## Real determinants

For the first assertion separate the two orderings and use the three successive distances as columns. This change is unimodular. Split each distance into intervals [A,9A/8), using O(log X) intervals per column. In a box with lower endpoints A₁,A₂,A₃ subtract the first row from each of the others. The absolute determinant is at most

    6(9/8)(1/8)² A₁ A₂ A₃ < Δ ≤ q

for any row in the box. Divisibility forces rank at most two in each box and record. The plane estimate proves the claim.

For (1) put t=L/H and z=u/H. Then |z−f(t)|≤σ since the area factor is at least π. Reflect if necessary so t≤1/2, replacing L,u by H−L,H−u. Use dyadic intervals [r,2r] intersected with [1/X,1/2]. On each,

    |f″| ≪ r^(−2).

Indeed f is the average of two functions y in [0,1] satisfying 2y′=1+(y−t)²/(t(1−t)) by the [Riccati identities](../051/Spacing.md). Thus y′=O(1/r) and differentiating gives the claim.

Divide each interval into M equal pieces. In a piece subtract the tangent line at its left endpoint from z, leaving O(σ+M^(−2)). Dividing each vector by H and subtracting the left endpoint from t now bounds the determinant of three original rows by

    C X³ r (σ/M + 1/M³).

Take M the ceiling of a sufficiently large absolute constant times 1+X/Q^(1/3)+σ X³/Q. This makes the bound strictly less than Q≤q. Again the plane estimate applies. The logarithmic number of intervals is absorbed by X^o(1). The loss is uniform in B,σ,Q.

## Verification limits

[Lean](../../formal/MovingDepth.lean) checks the column operations and the integer divisibility step. The [exact replay](check.py) tests both orders and the plane argument, including a control with several lifts over a single pair. Neither check proves the analytic or counting arguments. The cost B is a product of distinct primes. A bound just on their number would not justify the enumeration.
