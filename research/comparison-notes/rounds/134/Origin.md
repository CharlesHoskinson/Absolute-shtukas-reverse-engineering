# Polynomial offsets at every move

The [mixed transport bound](../133/Mixed.md) extends to arbitrary nonzero polynomial offsets if every nonzero move has a matching. The [two-stage example](../133/Mixed.md#how-much-matching-is-necessary) depends on leaving some moves unmatched. This distinction matters in [IR77-U §§3–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md), where a move uses a family of nodes including zero.

## Full polynomial matching

Keep the mixed-path assumptions on the outside start, terminal box and reverse steps. Require exact polynomial matches, before any evaluation, in both directions. For every simple move with nonzero polynomial parameter a, use one offset with any nonzero polynomial b. Sum its missed fraction over these moves and take expectation over the word. With this loss at most 1/(24s²) per forward step, the conclusion is unchanged:

    log M ≥ D log(3/(8ε)),    D = ∑_{w=1}^s (s+1−w) binom(u+w−2,w−1).

Here M is the initial list length, unrelated to the number of interpolation nodes, and ε bounds the first loss. For a first loss exponentially small in L this gives log M ≫ₛ u^(s−1)L for fixed s and large L.

**Proof.** The family of offsets is finite. Their product is nonzero, so there is a common rational point z where none vanishes. One can use an integer grid with each side longer than the corresponding individual degree of the product, by successive univariate interpolation. Replace every entry p(X) by p(X+z) throughout the path. This ring automorphism preserves words, matching identities and missed fractions, as well as the outside degree bounds. Every move with translated constant term nonzero came from a nonzero polynomial and has a translated offset nonzero at zero.

There is one issue with the terminal distribution. Translated coefficients need not be independent. Condition on the **original** high coefficients. Each translated low block is an invertible affine transformation of the original low block of the same entry, since translation and its inverse preserve polynomials of degree <w. The translated high coefficients are fixed under this conditioning. For each starting point and each nonzero weighted test of degree at most s, the terminal substitution in the mixed proof gives a nonzero polynomial of ordinary degree at most s in the translated low blocks. The affine change leaves it nonzero and of degree at most s. The original box thus gives the required zero probability at most 1/2. The rest of the mixed proof uses only this probability bound. No heights of translated polynomials are needed.

Equivalently, one can assume matches through degree s−1 at a common center z where the selected offsets are nonzero. Matches truncated at an arbitrary preassigned origin do not in general translate to such matches. For instance Xˢ vanishes in the truncated ring at zero but takes value one at one.

## Averaging over nodes

Suppose a forward move has a probability law on offset nodes, independent of the starting mask conditional on the word. For each node assume a fixed partial permutation on the starting list. Suppose the mass of nodes having nonzero polynomial offset is at least θ>0. Choose a nonzero node with missed fraction at most the node average divided by θ. This follows by conditioning on the nonzero nodes. Choices may depend on the word and occurrence. Thus if the expected sum of node averages is at most θ/(24s²), the result applies, with ε replaced by ε/θ at a forward start.

For equally weighted nodes j=0,…,m−1 and nonzero scale b the offsets j b give θ=1−1/m, at least 1/2 for m≥2. Repeated copies at a fixed node do not improve the best missed fraction for a fixed translation. For each source value v the maximum matches equal the minimum of its multiplicity and that of its translated target. Distinct v have distinct targets, so these maxima are simultaneously attainable and scale exactly with uniform repetition.

In the two-stage example the first destination includes jX. From the singleton start, every nonzero offset for j≠0 misses the entire list. The expected first loss is at least 1−1/m under the one-offset rule, or θ(1−1/m) for the node average. This explains why there is no contradiction.

## What this adds to the reviewed comparison

[CP-S05](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md) incorporates [R77-C](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79b-transport-review.md), an optimization within a stated sufficient-cost template. The result above constrains another proposed change, introducing directions via intermediate formal lists and scaled offsets. It applies only when the conditional matchings and separate boundary budgets hold. In particular the common-list principle bounds leakage from above by unmatched fractions. A bound on leakage alone cannot be substituted for a bound on those fractions. No exponent for the true field cost follows. See [packet separation](../135/Pivots.md) for a partial converse and the Hermite counterexample.

[Exact examples](check.py) test the common center, loss of independence, uniform repetition and the zero-node exception. The argument awaits independent review.
