# What if the field changes at every argument?

The [selection proof](Probes.md) gives a statement at the level of individual probes. In rank two, suppose the affine alternative in [Result](Result.md) fails. For any assignment of number fields K_n containing even one root of F_n, at least (1−o(1))B of the additional arguments satisfy

    D_{K_n} ≥ ¼ log X − log U,       U=2^ceil(√w).

Indeed the other root is obtained from the sum, and 2y+a(n) is a square root of Δ(n). At a successful step the new primes alone have log weight ≥½ log X−2 log U and ramify with even index at every place above them. This yields the bound without forming any compositum. In particular the two roots are conjugate quadratic numbers there. For any subcollection T of successful arguments whose fields are all contained in a field L, the disjoint prime sets give

    D_L ≥ |T| (¼ log X − log U),       [L:Q] ≥ 2^|T|.

The degree inequality follows by adjoining one root per argument in the original order of selection. Omitting earlier arguments only decreases the set of primes already used. For a collection of fields covering the roots, assign each successful argument to one containing a root and sum these estimates for disjoint assigned subsets. In particular the sum of the log root discriminants over distinct covering fields is at least (¼−o(1))B log X. The same field is counted just once.

There is also an individual estimate on the **full interval**, without appending the sample. For the primitive residual polynomial R of [Interval](Interval.md) discard the fixed primes dividing twice the rational multiplier. Their total log weight is O(log X), so the average log weight hitting any value of R is O(log log X) by the root count. The repeated-class estimate excludes a proportion O(log X/U) with squarefree part below √X/U. Markov's inequality excludes a proportion O(log log X/log U) with more than log U in these fixed primes. At every remaining nonzero argument the same bound ¼ log X−log U holds for the field containing a root.

## Limits of this comparison

This is an independently obtained field cost for candidate nonlinear unordered fibers under the given hypotheses. The discriminant of the auxiliary field can disappear or be offset in a descended object. For example, in [SC3 (10)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md) the relative field term and reduced contact on the cover combine to recover a single reduced contact on the base. That identity does not authorize adding the relative term once more. These estimates do not prove that the determinant in SC3 (11) receives the new costs, or give the required lower bound in terms of the original point height.
