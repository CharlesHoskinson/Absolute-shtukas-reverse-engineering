# Why a universal sample needs order (log X)² points

**Local deduction pending review.** Fix η in (0,1). Suppose an arbitrary set S in {0,…,X} has cardinality B≥2. The following obstructions hold for all sufficiently large X, uniformly over the locations.

* If B≤(1−η)(log X)² there exists an additional point n and a nonaffine list on S∪{n} satisfying full SC4 pair divisibility with oscillation o(X²) and Lipschitz constant o(X).
* If B≤(1−η)(log X)²/4 one can require Lipschitz constant at most one.

Thus no such sample has the corresponding universal extension property in [Result](Result.md). One can include any prescribed triple in the initial sample at the cost of three points. The lower examples are affine on the initial sample itself, so they need not be transverse on that prescribed triple. They are transverse on triples containing the extra point and two initial samples.

## Uniform average

Use the [least common multiple argument](../054/Sparse.md) with arbitrary locations. For n outside S put

    J(n)=lcm_{a∈S} (|n−a|/rad(|n−a|)).

Retain only n at distance at least X/(log X)^4 from S. These comprise (1−o(1))X integers. For each p^k≤X with k≥2 the proportion of all arguments hitting some residue a modulo p^k is at most min(1,B/p^k+B/(X+1)). A zero difference can be counted here since we only need an upper bound before restriction. The conditional average of log J is therefore bounded by

    (1+o(1)) [∑_{p,k≥2} min(1,B/p^k) log p + O(B log² X / √X)].

The finite rounding error uses at most √X log₂ X prime powers of exponent at least two. The sum is (2+o(1))√B for B tending to infinity by the same partial summation and tail bounds as in Round 54. For uniformity even when B stays small, replace B by the allowed upper bound using monotonicity.

For some retained n, J(n)≤X^(2−δ) in the first case and J(n)≤X^(1−δ) in the second, for a positive δ depending only on η. Take F zero on S and J(n) at n. The full pairwise rule holds by construction. Its Lipschitz constant is at most J(n)(log X)^4/X. This proves both statements.

The order of the sample size is sharp for universal detection under the stated size bounds. The leading constant is open.
