# Cubic transversality and the square root threshold

**Local deduction with interval certificates, pending review.** In the [Round 51 notation](../051/Result.md), fix any proper algebraic set over the algebraic numbers in the original (t,z) plane and any constant C₀>0. Among admissible high-dyadic Frey lifts on it with H≤X, X≥3,

    #{S ≤ C₀ H^(−1/2)} = O(1+log log X).

For a fixed plane curve of degree at most three one can replace 1/2 by any κ>1/3. These counts refer to specified lifts. A minimum is covered when a minimizing lift belongs to the set. The constants may depend on the set. An infinite sparse sequence remains possible.

## Why degree three suffices

Apply [IR32](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md) and the [branch analysis](../051/Result.md). In the two-exception case the [spacing argument](../051/Spacing.md) works for every positive exponent. With one exception the allowed degrees d of t are 3 or at least 5. At algebraic zeros the contact order r satisfies 2r<d. At transcendental zeros r≤2. Thus d/(2r)>1 except possibly at d=3, where we prove below that r=1 everywhere. The denominator box proof then applies with λ=d/(2r) even at the endpoint, since a fixed multiplier only changes the approximation constant. For plane degree at most three the projection degree is at most three by intersecting a generic vertical line. In the one-exception case λ=3κ suffices.

In particular the one-exception degree-three case is confined to a single finite list of curves independent of X. We make no uniformity claim for the thresholds in the reduction by Siegel's theorem.

## Exhausting the cubics

Use the transformed chart of [Round 51](../051/Result.md). The degrees of the squarefree parts of A,B,C are positive with pairwise sums at most three by the three divisibilities there. Thus at least one of A,B is a pure cube times a constant. Exchange them if needed. Normalize A=x³ by a common scaling and an affine coordinate change.

* If B also has a single root, put it at 1. Leading terms cancel, so B=(1−x)³.
* Otherwise B has two distinct roots and C has just one. Put the root of C at 1. Then C=k(x−1)^j with j=1 or 2. A repeated root of B=C−A is neither 0 nor 1 and satisfies 3/x=j/(x−1). Substitution gives k=27/4 in both cases.

The transformed lift is forced by the logarithmic identity to be Z=−AB′/(A′B−AB′). The three expressions are x, x(2x+3)/9 and 2x(2x−3)/(9(x−1)), respectively. [Elimination](cubics.py) computes the primitive irreducible equation F of (A/C,Z) in each case and verifies substitution. For each permutation (a,b,c) of (0,t,1) it takes

    G(t,z)=(c−a)³ F((b−a)/(c−a),(z−a)/(c−a)).

These transformations concern the algebraic curves only. The analytic f is always evaluated in the original coordinates. This gives [15 distinct cubics](forms.json) up to sign. At a real contact, a nonzero derivative of G(t,f(t)) implies smoothness of the curve there and transversality. Indeed the gradient is nonzero and the tangent of the graph of f is outside its kernel. Normalization is an isomorphism at a smooth point, so the order on the parameter line is one, even for a vertical tangent.

## Checking the entire real interval

Reflection preserves the list and f(1−t)=1−f(t). For t≤2^(−128) write s=log(1/t)>88. By [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), f≤2/s<1/32. Also K(t)≤π and K(1−t)≤4s. For the latter put y=π/2−θ in the integral. The squared denominator is t+(1−t)sin²y ≥ t+2y²/π². Integrating the bounds 1/√t up to √t and π/(√2 y) thereafter gives the claim. Thus f>w≥1/(16s).

For each G the coefficient checks in cubics.py give |G(0,f)|≥f³/2 by factoring out the lowest power of f and bounding the remaining tail by 16f≤32/s<1/2. The t-dependent terms total at most 128 exp(−s)<1/(2(16s)³), since exp(s)/s³ increases for s>3 and the inequality holds at 88. This excludes the cusp.

On [2^(−128),1/2], [the interval verifier](intervals.py) covers each closed dyadic block and bisects when necessary. Both f and w are increasing there by the AHE14 derivative identities and f≥t. Consequently endpoint balls enclose the ranges by taking their interval hulls. The derivative enclosure uses

    f′=(1+((f−t)²+w²)/(t(1−t)))/2.

At 320-bit working precision the [transcript source](intervals.py) records 1,979 tiles excluding zero in G and 65 excluding zero in its derivative along the graph. Tiles are counted separately per equation. The deliberately squared midpoint test contains zero in both evaluations. The computer-assisted step relies on Arb enclosures via python-flint. This is a written proof with reproducible calculations, without a Lean certification of the analytic step.
