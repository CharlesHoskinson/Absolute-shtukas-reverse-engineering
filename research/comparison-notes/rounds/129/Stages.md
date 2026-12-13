# Splitting the first IR77 expansion into forward stages

The [last-column argument](../128/Offsets.md) leaves open whether several intermediate lists can introduce the variables more cheaply. Under the scalar offset rule of [IR54 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md), the following bound holds for any number of forward stages. It concerns the first expansion into the full degree profile in [IR77 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/270534f7fbd422b7e55f006fb1e8a28285e9fc56/research/independent/79-growing-degree.md). This is a local argument pending review.

## Statement

Use upper unitriangular matrices of size s+1 over ℚ[X₁,…,Xᵤ], with u≥1. A step-w entry has column minus row equal to w. In every list assume its total degree is at most w. Each list is finite and uniform on indices, with repetitions allowed.

At each stage take an independent destination U from the next list. Write U as a product of simple right moves I+aEᵢ,ᵢ₊₁ with affine linear a. The word may depend on the destination index. For each move with preceding prefix F and nonzero constant term in a, require a partial permutation of the starting list for that stage, matching g to

    g F (I+j Eᵢ,ᵢ₊₁) F⁻¹

as formal matrices for some nonzero rational scalar j. Let η be an upper bound on the expected **sum** of the missed fractions over these moves. All stages have η≤1/4. Use a possibly smaller positive bound η₁ for the first stage. No final left matching is needed for this lower bound.

At the terminal list suppose the coefficients in degree w−1 on every step w are independent uniform on integer intervals of size at least two, conditional on all the degree-w parts. Set

    D = ∑_{w=1}^s (s+1−w) binom(u+w−2,w−1).

**Claim.** For any chain of one or more stages, the initial list of size M satisfies

    log M ≥ D log(1/(2η₁)).                                      (1)

In particular, for fixed s and η₁ exponentially small in L this forces log M ≫ₛ u^(s−1)L. The bound does not deteriorate with the number of stages. The terminal hypothesis can be weakened to any one block of independent coefficients conditional on all remaining coefficients, with D replaced by the size of the block.

## The first two homogeneous parts

Introduce a formal parameter z. Replace a step-w entry f by zʷ f(X/z) and retain only the constant and linear terms in z. This respects products since steps add. Write the result as g₀+z g₁. The space V of strictly upper triangular matrices homogeneous of degree w−1 on step w has dimension D. Define

    Z(g)=g₁ g₀⁻¹,        Y(g)=g₀⁻¹ g₁.

Conjugation by g₀ is a linear automorphism of V. The product rule reads

    Z(gU)=Z(g)+g₀ Z(U) g₀⁻¹.

For the move a=a₀+a₁(X), with a₁ homogeneous linear, its Z is a₀ Eᵢ,ᵢ₊₁ because the matrix unit squares to zero. Consequently

    Z(U)=∑ a₀ F₀ Eᵢ,ᵢ₊₁ F₀⁻¹,                                 (2)

with the appropriate prefix at each occurrence. The matching for this move fixes g₀ and translates Y(g) by v=j F₀ Eᵢ,ᵢ₊₁ F₀⁻¹. In Z coordinates it translates by g₀ v g₀⁻¹. In particular the visible translations in Y are independent of the starting index. They commute on this projection even when the original matrices do not commute.

## Propagating a dimension bound backwards

Say a list is spread in dimension b if every linear subspace of V of dimension less than b contains at most half of its Z values, counted with multiplicity. The terminal list is spread in dimension D. Indeed conditional on g₀, right multiplication of g₁ by g₀⁻¹ is invertible. A proper subspace imposes a nontrivial linear equation, which fixes at most one value of some independent coefficient. The same reasoning works with a block of size b since its conditional affine image has dimension b.

Suppose the destination is spread in dimension b. Fix any subspace S of dimension less than b in the starting Z coordinates. Group starting indices by g₀. Within one such group, at least half of destinations have g₀ Z(U) g₀⁻¹ outside S. By (2), for each such destination at least one required move translates Z by a vector outside S. Select one, separately for each group and destination.

For this translation each integer orbit in Z meets S at most once. If its point in S has multiplicity c₀ and the forward points have multiplicities c₁,c₂,…, then at least

    ∑_{k≥0} max(cₖ−cₖ₊₁,0) ≥ c₀

indices are missed on the orbit. This follows by telescoping until the counts vanish. The matching cannot change g₀. Thus for a fixed destination the missed indices charged in distinct groups are disjoint, even when they arise at the same move. Averaging over destinations gives

    Pr[Z(g) in S] / 2 ≤ η.

This proves spread in dimension b for the starting list whenever η≤1/4. Apply backwards through the chain. In particular the first destination is spread in dimension D under the full terminal hypothesis.

## Paying for the first stage

Fix 2η₁<δ<1. With probability greater than half, every required move of the first word misses at most δ of the initial list, by Markov. The vectors v from these words span dimension at least b by (2) and spread. Take b independent ones.

Project the initial list to Y. Each chosen translation still has a partial matching with loss at most δ. Apply the [line entropy argument](../128/Offsets.md#why-the-dimension-costs-entropy) in the additive group of V. In coordinates on each orbit of the chosen translations, the average largest conditional atom along each axis is at most δ by telescoping. Each axis costs at least log(1/δ) in conditional entropy. The chain rule gives log M≥b log(1/δ). Let δ decrease to 2η₁. This proves (1).

## Scope

The result excludes a saving by inserting forward lists of this type, even with correlations inside them. The [mixed path result](../130/Reverse.md) covers reversals with an additional left matching bound. The present proof does not cover offsets with a nonconstant scale, words chosen using the starting mask, higher-degree moves, or matching only after evaluation. It does not prove optimality of the field error in IR77.

[Lean](../../formal/OffsetSlice.lean) proves the telescoping and finite summation inequalities. The [checker](check.py) tests the projected product rule, conjugation, a noncommuting pair, repeated entries and the half-mass cutoff. Neither verifies the full entropy argument.

The value 1/4 is sharp for the spread implication under just these matching assumptions. In size two, take m+1 copies of the identity and m copies of the unit translation as starting masks. The destination is equally likely to be the identity or the unit translation. Use the empty word or one move with unit offset. The destination is spread in dimension one and the starting list is not. The expected missed fraction is (m+1)/(4m+2), decreasing to 1/4. This example concerns the implication used in the proof only.
