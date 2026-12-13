# A three-eighths bound for contact on a fixed shape–lift curve

A repeated root of a gap spends degree in two places. A quadratic through the collision vertices detects its second copy. The determinant of the first and second derivatives detects every further copy. Counting both gives a sharper contact bound in the one-incompatible-point case of [AHE40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/4ec0a090953c76ad3f5e1b2ccc6c543ccd936b1c/research/arithmetic-hodge-extension/25-algebraic-curve-half-degree-contact.md).

This is a proposed deduction for H-004, pending independent review. It applies to a minimizing lift only if the pair consisting of its shape and lift belongs to the specified algebraic set.

## Statement in the polynomial chart

Use [IR32](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md) and the [one-point reduction](../051/Result.md). Work over the algebraic numbers. The finite exceptional parameter has been moved to infinity. After permuting the vertices in a common affine frame, write

    A+B=C,   X=U,   Y=C−U,   Z=U−A,   T=A/C,   V=U/C.

The nonconstant gap polynomials are pairwise coprime, with deg A=deg B=d≥3 and deg C=c<d. Assume deg U≤d, and that T,V generate the parameter function field. Write P,Q,R for the monic squarefree parts of A,B,C and s=deg(PQR). The chart identities are

    PR | X,   QR | Y,   PQ | Z,
    A′=AY w/C,   B′=−BX w/C,   w=A′/A−B′/B.

Let α be a finite parameter with ABC nonzero. Put e=ord_α(T−T(α)) and l=min(e,ord_α(V−V(α))). Allow infinite order for a constant difference of zero. Then

    4(e+l) ≤ 3d,    hence    l ≤ 3d/8.                              (1)

The algebraic argument also works at a complex parameter. At a real algebraic zero of the physical discrepancy, AHE40 identifies l with its order. The simultaneous permutation of vertices preserves l by an invertible local change of coordinates. The period function is evaluated in the original ordered real frame.

## The two derivative counts

Let n_A,n_B,n_C count the distinct roots of multiplicity at least two on the respective gaps. First,

    d+e ≤ s.                                                        (2)

Indeed W=A′B−AB′=A′C−AC′ has degree d+c−1. At a root of any gap of multiplicity m, it vanishes to order m−1 by using the other coprime gap in that expression. These roots contribute 2d+c−s. At α the derivative of T contributes another e−1.

Next,

    d+2e+l ≤ s+n_A+n_B+n_C.                                         (3)

Use D=A″B′−A′B″=A″C′−A′C″. Its degree is d+c−3 because the leading coefficient contains dc(d−c) up to nonzero factors. A root of multiplicity m on any gap contributes at least max(m−2,0). Their total contribution is at least 2d+c−s−n_A−n_B−n_C.

At α the function w=W/(AB) has order e−1. The chart identities imply that A,B,C are constant modulo (x−α)^e, so X,Y,Z are constant modulo (x−α)^l. Write (A′,B′)=(w/C)(AY,−BX). Differentiating this pair in the determinant cancels the derivative of the common factor. Its square contributes 2(e−1), and the derivatives of AY and −BX contribute at least l−1 more. This remains true if either product vanishes at α. Subtracting from the degree of D proves (3).

## Three pencils of quadratics

For each gap F we have

    s+n_F+l ≤ 2d.                                                   (4)

Take a nontrivial linear combination of the indicated pair that vanishes at α.

| F | First member | Second member |
|---|---|---|
| A | YA = Y(X−Z) | XZ |
| B | XB = X(Y+Z) | YZ |
| C | ZC = Z(X+Y) | XY |

These are independent pairs of homogeneous quadratics in X,Y,Z. No nonzero combination vanishes identically on the image. Indeed [X:Y:Z] is an invertible linear change of [A:U:C]. A generic line pulls back to a polynomial of degree d with no fixed base point, including at infinity. The map is birational onto its image by the function field hypothesis, so that image has degree d≥3.

Every member in the table is divisible by PQR, since each product of two distinct coordinates is. At any repeated root of F, the first member contains F and both factors of the second vanish. Thus each repeated root adds at least one further copy. Finally, vanishing at α costs at least l because the three coordinates are constant to that order. This proves (4).

Summing (4) and using (3) gives d+2e+l≤6d−2s−3l. Substitution of (2) gives (1).

## Consequences for the physical minimum

Use the hypotheses of the [fixed-set count](../053/Result.md), including the actual high-dyadic grid. For every fixed proper algebraic set in the shape–lift plane, K>0 and **κ>2/5**, the number of distinct admissible triples (L,H,u) on it with H≤T₀ and physical size at most K H^(−κ) is O(1+log log T₀) for T₀≥3. Constants may depend on the set, K and κ. This improves the earlier threshold 23/52.

Here are the inherited steps and the new exponent. By AHE40 and IR32, after finite exceptions and constant shapes we need only consider one or two incompatible points on a rational normalization. The two-point case uses [spacing](../051/Spacing.md) for any κ>0. In the one-point case the parameter a/b is reduced with b supported on a fixed finite set of primes. Near a real interior zero of order r, height is comparable to b^d and the size condition implies

    |a/b−α| ≪ b^(−dκ/r).

At algebraic zeros (1) gives r/d≤3/8. At transcendental zeros the [differential uniqueness argument](../051/Spacing.md) gives r≤2. The [denominator condition](../051/Result.md) excludes d=1,2,4 from an infinite small sequence. In degree three the [cubic check](../148/Cubic.md) gives r=1. Thus dκ/r>1 in every case. The denominator boxes in the spacing proof give the count. The possible transcendental double zero in degree five is why the claim uses a strict threshold above 2/5. The same replacement is available in the finite-image corollary of [round 149](../149/Rigidity.md) under its stated hypotheses.

Near a fixed algebraic interior zero in the one-point chart the specified size is at least a constant times H^(−3/8) at sufficiently large height. For rational α use |a/b−α|≫1/b and (1). For irrational algebraic α the earlier [conjugate and Subspace Theorem estimate](../051/Result.md) already gives exponent 1/3+ε. No assertion is made that all closest lifts belong to such curves, or that the count excludes sparse infinite exceptions.

## Verification

The [Lean lemmas](../../formal/ContactPencil.lean) check common-factor cancellation, divisibility of the derivative determinant, the repeated-root step for a pencil and the arithmetic deduction from (2)–(4). The [symbolic replay](check.py) uses the AHE40 cubic and its ramified covers to test the local counts. The covers are tests of the identities only. A conic makes an entire pencil combination vanish, illustrating the need to check image degree. The chart reduction, global degree arguments and analytic and arithmetic applications remain paper deductions.
