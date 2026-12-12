# Transferring the actual comparison through a power map

Local deduction pending review. Take all finite contacts at 0,1,∞, the sup height metric on O(1), and the field different. For an algebraic point z away from these marks let C_z be the unmodified line, f_z the value of X−Y in it, P_z its zero ideal, Γ_z the reduced contact ideal, and I_z the inverse different times Γ_z⁻¹ over ℚ(z). Let L(z) denote the optimum in [Extraction](Extraction.md), over all levels and weights. For every n≥1 and y=x^n away from the marks,

    L(x) ≤ L(y) + log n.                                         (2)

The fields K=ℚ(y) and F=ℚ(x) can be different. This transfers an actual integral comparison without a field-dependent loss or an imported Diophantine inequality.

## Construction

Start with an integral map at y sending f_y to α. Since C_y=P_y⁻¹ f_y, one has α∈P_y I_y. Send f_x to the same α in F. At w over v let e be the relative ramification index, d the relative different exponent, p_z the local order of P_z and g_z the indicator of Γ_z. By transitivity it suffices to check

    e(p_y−g_y)+d ≥ p_x−g_x.

For y reducing to 0 or infinity, x reduces to the same mark, and d≥e−1 suffices. Away from all three marks both points have zero contact. For y reducing to 1, x is a unit. If x does not reduce to 1, then p_y≥1 already suffices. If x reduces to 1, the factorization x^n−1=(x−1)Σ x^i gives e p_y≥p_x and again d≥e−1 suffices. These cases include residue characteristics dividing n.

At an infinite embedding the ratio of the new multiplier norm to the old one equals

    ‖f_y‖/‖f_x‖ = |Σ_{i=0}^{n−1} x^i| / max(1,|x|)^(n−1) ≤ n.

Taking maxima proves (2). This rule composes strictly for successive power maps because the distinguished sections always have the same image. Unit changes from permuting the three marks give the corresponding conjugated power maps with bounded metric changes per permutation.

## Consequences and limits

For y=A/B in lowest terms, B>0, put C=A−B and M=max(|A|,B). The exact optimum at y is log(M/rad|ABC|), by the primitive coordinates and the one-dimensional trace dual. The explicit transferred multiplier sends f_x to C/rad|ABC|. Therefore

    h(x)−R(x)−δ(x) ≤ L(x) ≤ log(M/rad|ABC|)+log n,
    h(x)=log M/n.

For each fixed upper bound on n, the uniform sublinear upper estimate on this entire union of power preimages of rational points is equivalent to rational abc. The forward direction includes n=1. In the reverse direction reorder the signed triple as a positive triple, whose largest entry is at most 2M, and use the desired epsilon divided by the bound on n. No irreducibility of the binomial is needed. In particular this covers every trace-zero quadratic point, including points with a non-invariant marked ideal. The same transfer from [reciprocal quadratics](../091/Reciprocal.md) applies for bounded n via [round 91](../091/Equivalence.md).

When rad|ABC|≥M, (2) gives an unconditional log n upper bound. For example take y=−p for odd primes p. All n-th roots have degree n by Eisenstein, and the upper bound is at most log n. For n=2 the two contacts at 1 need not be Galois invariant. At p=5 and the prime 3, the two roots of X²+5 reduce to 1 and −1, so exactly one prime above 3 is marked. For unbounded n this argument loses n in the conversion of relative errors and cannot establish a uniform all-field bound.
