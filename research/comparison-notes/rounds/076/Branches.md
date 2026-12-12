# A branch obstruction on the separate-generator chart

Local conditional deduction using [Residue](Residue.md) and the proper-input, projection and localization hypotheses of [Round 75](../075/Cover.md). Work over the original B of [IR35 (1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/37-branch-periods.md). On its formal projective line let S be any finite list of distinct positive factors t_a=Z^M−a from those rows, each with its **own** log generator. Restrict to the affine coordinate for residues. At infinity the factors are units in their line bundle charts, so the support computations glue. Write C_a for the individual Cartier centers.

## Scalar projections before localization

For each a the square of cochains forgetting all other generators defines a component map

    L(S) → fib(C(X;S−a) → C(X;S))
         ≃ C(C_a;(S−a)|C_a)(b−1)[−2].                     (2)

Here S−a means the list with a removed. On C_a the remaining equations are the constants a−a′, each a unit times a positive power of five. Moreover r^M=5 already on B. Hence every integral output of (2) has the same localized period as an ordinary integral class on C_a by [Residue](Residue.md). This applies to the value on the unit even when the whole morphism has a nonzero intersection boundary.

After localization the sum of the individual support inclusions ⊕ L(a) → L(S) is an equivalence on these scalar complexes. To see this add a last generator a. The triangle with first two objects L(S−a), L(S) has third object the fiber in (2). The composite from L(a) to that third object is ordinary-to-vertical-log on C_a, an equivalence after localization. This splits the triangle and induction proves the claim. In these coordinates (2) is the ath projection, since the other inclusions factor through L(S−a). Consequently forgetting support and integrating is the sum of the single monic traces of IR36 §3. Only inclusions into the separate chart are used. No inverse on integral supports is asserted.

## Proper inputs force branch agreement

Assume a morphism on the proper source K_X(D) of a forbidden IR35.1 row into the separate support, with twist {i+1} and shift [3], realizing its prescribed integrated map on localized idempotents. Require base change to the IR36 branch tests and linearity over the common localizing class. For every output root z, (2) on the test Z=z+5^N u remains defined. Indeed the selected equation pulls back to a regular vertical multiple of u times a unit as in [Cover](../075/Cover.md). The other root extensions are completely flat. After the first residue pull back further from this center to the section u=0. The other equations there are the same nonzero constants as above, so (2) followed by this pullback and localization computes precisely the z component. There is no second regularity assumption on the vertically thickened test center.

The input idempotent e_k restricts to zero after localization on that test unless z is the kth input root. Naturality of (2) thus eliminates all nonmatching components. Summing the e_k shows that a matching component equals that of the unit. By the integrated normalization the latter is the prescribed kth strict period. For the input parameter, the single ordinary class furnished by (2) and Residue on the unit therefore has **all** those prescribed periods simultaneously, contradicting IR35.1. If the parameter is absent, all strict periods would vanish and the zero class gives the same contradiction.

This excludes the forbidden rows even for maps which need not split through a sum of single support maps. In particular the contact-seven last multiple at M=25 and the uniform scalar obstruction in [Round 75](../075/Cover.md) persist on these finite separate charts. A grouped product chart mapping to the separate chart by multiplying roots is subject to the same test whenever the map preserves the stated realization. The argument does not require the intersection term in the mapping spectrum to vanish.

## What remains for values

On the native endpoints every contact is at least two. By (2) the integrated generic scalar image for independent log generators equals the sum of the individual ordinary images. One inclusion uses the preceding integral period lift on every component. The other uses the natural maps of the singleton supports into the separate chart. Thus [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md) still obstructs the primitive depth-two projection modulo five. The [singleton witness](../068/Trace.md) still hits the fivefold line modulo 25. Matching that scalar value supplies no map on proper inputs.

These conclusions require the specified one-coordinate, distinct-factor, finite charts and the geometric comparisons in Residue. They do not identify the actual simultaneous marked logification, exclude extra operations on derived intersections with a different comparison, or settle a degree estimate. Nothing here identifies unpublished work.
