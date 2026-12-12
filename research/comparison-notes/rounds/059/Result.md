# Sharper SC3 bounds and a one-sided quotient estimate

**Local deduction pending independent review.** Use [SC3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md) with the same line, normalized metrics and reduced radical. Put C=(2/3)log 2+(3/4)log 3. For every N≥2 and z over K away from zero and one, we obtain

    deg ℒ_N ≥ D_K + R_K(z) − (h(z)+(log 2)/3)/N − log rad(6N) − (log N)/2,
    deg ℒ_N ≤ D_K + R_K(z) + log N + log 6 + log 3 + C/2.

Here rad is the product of distinct rational primes. In particular the upper log N coefficient falls from five in SC3 (12) to one. The lower error is at most the height term plus log 6 and (3/2)log N, or log 6 and (1/2)log N for powers of two. These bounds still depend on R_K. They do not prove independent positivity.

## Proof for the determinant

Use [the exact effective mass](Block.md). At v away from 6N with boundary order k>0 the cubic index is a=3/gcd(3,k), and the order of D is h_v=ak/3. The division algebra is unramified and T=b(h_v/N) by SC3 (7). Thus the local mass in base units is

    1−1/a + b(h_v/N)/a ≥ 1−k/(3N).

It vanishes off the boundary there. All omitted masses are nonnegative and the lost radical is at most log rad(6N). The sum of k log Norm(v)/[K:Q] is at most 3h(z)+log 2 by the heights of z, 1−z and the poles. Subtract (log N)/2 for the metric. This proves the lower bound.

For the upper bound charge the average half division different globally by (log N+C)/2 using [the local different estimate](Division.md). The term T is at most ord_λ N+b(s). The valuation term contributes log N globally. It remains to bound the cubic different plus the b(s) terms. At v away from six the cubic different contributes 1−1/a and the bounded term contributes at most 1/a, because division ramification only decreases the normalized weight. Off the boundary both terms vanish even if v divides N by [the unit calculation](Division.md).

At v over six work on each cubic factor of index a. Its different divided by a is at most 1−1/a+ord_v(a) by [SC1 (1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/finite.md). At two the index is one or three since cube roots of units are unramified. At three ord_v(a)≤ord_v(3) as a≤3. Adding the bounded term costs at most 1/a. Thus these primes together cost at most log 6+log 3. Subtracting the archimedean half log N gives the claim.

## Subspaces and quotients before descent

Fix one field F and character j. Let A_j^* be SC3 §4's normalized good-prime sum of b(jk_v/N). For every nonzero subspace V and quotient W, also after ordinary scalar extension,

    μ(V) ≤ A_j^* + (3/2)log N + log rad(6N),
    μ(W) ≥ A_j^* − (1/2)log N.

In particular the quotient bound has no negative contribution from the primes over 6N. For proof split the coordinates as in SC3 §4. At λ the negative orders of a primal coordinate and its trace-dual coordinate, in v units, are bounded respectively by

    (d+T)/e,      −T/e.

Indeed the dual coefficient lattice is π^q and its coordinate multiplier is the inverse of the chosen w^j. Both bounds persist on the pulled-back lattice. At good v away from N these bounds are exactly the usual b(jk_v/N) and its negative. At v dividing 6N the dual bound is nonpositive. For the primal use d≤e ord_v N+e−1 and T≤ord_λ N+b(s) to get at most 2 ord_v N+1. A nonzero coordinate minor of a determinant has finite pole orders at most rank times these bounds. At each archimedean embedding its operator norm per rank is N^(−1/2) for primal coordinates and N^(1/2) for dual ones. The product formula gives the upper bounds for V and W dual, hence the assertions. These are slope estimates inside the normalized block. An independent relation-sensitive map from the target is still required.
