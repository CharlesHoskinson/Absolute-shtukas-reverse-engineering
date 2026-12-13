# A lower bound on the first exterior list in IR77

[IR77 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/270534f7fbd422b7e55f006fb1e8a28285e9fc56/research/independent/79-growing-degree.md) uses about u^(s−1) scalar coefficients in each outside mask before passing to the full degree bounds. Can a different word or a correlated list reduce that power of u? Under the formal offset rule of [IR54 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md), the last column alone forces this many independent translations.

This is a local counting argument pending review. It uses no height or Diophantine inequality.

## Assumptions and bound

Work in the upper unitriangular group of size s+1 over ℚ[X₁,…,Xᵤ], with s≥2 and u≥1. Start with a nonempty finite uniform list of M masks, repetitions allowed. Independently choose a destination matrix U whose top-right coefficients of total degree exactly s are independent uniform integers in a box with at least two choices per coordinate. Other coefficients may be arbitrary.

For each destination choose a word for U in right moves I+a Eᵢ,ᵢ₊₁ with a affine linear. At each last-root move with preceding product F, require the old list to match by right translation with

    F (I+j Eₛ,ₛ₊₁) F⁻¹

for a nonzero rational scalar j. A match is a partial permutation of list indices realizing that translation exactly as formal matrices. The scalar and matching may vary by move and destination. Suppose that with probability strictly greater than 1/2 over destinations, each such matching misses at most a fraction δ of the old list, 0<δ<1.

Then

    log M ≥ binom(u+s−1,s) log(1/δ) / u.                       (1)

In particular an expected sum of missed fractions ≤η, 0<η<1/3, suffices with δ=3η by Markov. This applies to the boundary matchings of IR77 (Q6) at the first transition, with the stated exponentially small loss in L after absorbing polynomial factors in u. For fixed s it gives log M ≫ₛ u^(s−1) L at that scale. The outside box of IR77 attains this order. This does not show optimality of the choice of L or the final error in (Q1).

## What a successful move reveals

A last-root move adds a F₁ₛ to the top-right entry. No other right move changes that entry. Moreover

    F Eₛ,ₛ₊₁ F⁻¹ = (F eₛ) eₛ₊₁ᵀ

since the last row of F⁻¹ is unchanged. All the offset translations therefore belong to one commuting additive last-column group. Let W be the rational span of their column vectors j F eₛ from good destinations, and b its dimension.

The first coordinate of W contains each F₁ₛ in question, since j is a nonzero scalar. The prefix entry has total degree at most s−1 by multiplication along the first s−1 steps. Thus the degree-s part of every good top-right entry lies in the sum of Xᵢ times the degree-(s−1) projection of that coordinate space. Its dimension is at most ub.

A proper linear subspace of the degree-s coefficient space lies in some nontrivial hyperplane. Fixing all coordinates but one with nonzero coefficient leaves at most one choice for that coordinate. The probability of membership is at most 1/2. Consequently ub≥binom(u+s−1,s). This uses neither a bound on the word length nor a common matched index across moves.

## Why the dimension costs entropy

Choose b independent translation vectors from the successful offsets. They generate a free abelian group acting freely by right multiplication. Choose an origin in each orbit met by the old list. A random list entry is then described by its orbit O and integer coordinates Z₁,…,Z_b. Its Shannon entropy in natural units is at most log M.

For direction i fix O and every coordinate other than Zᵢ. On this line let nₖ count copies at coordinate k. A matching can use at most ∑ min(nₖ,nₖ₊₁) indices. Hence at least ∑ max(nₖ−nₖ₊₁,0)≥max nₖ indices are missed by telescoping from a maximum to the end. Averaging over lines with their probability weights, the mean of the largest conditional atom is at most δ.

On each line entropy is at least minus the log of its largest atom. Jensen's inequality gives

    H(Zᵢ | O, all other coordinates) ≥ log(1/δ).

The chain rule and the fact that conditioning reduces entropy now give log M≥b log(1/δ), proving (1). For a uniform integer cube of side length m in b independent translation directions the latter inequality is an equality with δ=1/m.

## What would change the argument?

[The forward-stage extension](../129/Stages.md) treats intermediate lists with controlled missed fractions at each stage.

For moves of degree at most h≥1 the same proof projects the first coordinate separately in degrees s−j. Replace u in (1) by the sum of binom(u+j−1,j) for 0≤j≤min(h,s). The j=0 term may be omitted if the prefix degree bound s−1 is retained.

The formal matching assumption is essential. Matching only after evaluation in a number field can identify distinct polynomials. Other possibilities include changing the list during the word, introducing the arithmetic directions in several stages, or changing the offset scales to nonscalar polynomials. The proof does not exclude these alternatives.

[Exact examples](check.py) check conjugation, recovery of the central coefficient space and the line counts. [Lean](../../formal/LastColumn.lean) verifies the subspace accumulation and recovery steps only.
