# Half the different at the first dyadic step

Local argument pending independent review. This sharpens [IR71 (19)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md) at depth one even when the base is ramified. It complements [the all-depth unramified-base result](../104/Degree.md).

Let C ⊂ C′ be integer rings of finite extensions of ℚ₂. Let e and E=be be the absolute ramification indices and d the relative different exponent in upstairs uniformizer units. Use a fixed saturated plane of rank r and denote the top lattices at depth one by A and A′ in its integral coordinates. For an upstairs uniformizer z,

    z^⌊d/2⌋ A′ ⊆ A C′ ⊆ A′.                                      (1)

Thus each elementary divisor of the gain costs at most half the different. At depth one the decrease of the normalized extra index is at most r⌊d/2⌋/(2E), leaving at least rd/(4E) of the discriminant charge before multiplication by log 2. At depth j≥1, retaining the original trace estimate at stages 2 through j improves the upper bound in IR71 (18) to

    r ((2^j−2)d + ⌊d/2⌋)/(2^j E).                                (2)

For j=2 this still allows 5/8 of rd/E. Paying the full charge requires 1/2.

## The two equations

A coordinate permutation puts the plane in graph form (I,B). Write D for the entrywise square of B minus B modulo two. The top at q=−1 determines the bottom modulo two by squaring. The remaining bottom can be changed by twice any vector using V. Consequently x belongs to A precisely when D x^[2]=0 modulo two, where brackets mean entrywise powers. This calculation also works for separate integral top and bottom charts by subtracting the bottom chart instead.

With π a downstairs uniformizer the quotient C/2 is k[π]/π^e over the residue field. Split D entrywise as D₀^[2]+π D₁^[2] by even and odd exponents, taking square roots of residue coefficients. Use any integral lifts. The exact conditions are

    D₀ x ≡ 0 mod π^⌈e/2⌉,      D₁ x ≡ 0 mod π^⌊e/2⌋.              (3)

Flatness preserves this kernel after extending C to C′. In particular unramified extension changes neither condition. We may therefore first take the maximal unramified intermediate extension and assume total ramification.

## Where the different enters

Represent π modulo two upstairs by H(z) over the residue field with order b. We need the derivative of this representative through precision E. To avoid differentiating a truncated congruence, take the Eisenstein polynomial P of z over C. Expand its coefficients in π with residue representatives and replace π by a variable X, reducing coefficients to k. This gives a series P̃(X,Z) with P̃(0,Z)=Z^b and unit X derivative at the origin by Eisenstein. Solve P̃(H(Z),Z)=0 formally. Its unique solution has order b and reduces to π in C′/2 by uniqueness in the nilpotent ideal. Differentiation of the exact identity gives

    min(ord H′, E) = min(d,E),

since P̃_Z(H(z),z) is the reduction of P′(z), a generator of the different. In particular d≥b−1 and d is even whenever d<E. Write H=U²+Z V². Then ord U≥⌈b/2⌉ and H′=V².

For x′ in A′ take one row of D₀ x′ and D₁ x′, represented by X₀,X₁ in k[[Z]]. Write x,y for their orders, capped at E. The upstairs condition says

    (X₀+U X₁)² + Z (V X₁)² ≡ 0 mod Z^E.

The two parities cannot cancel. Thus E≤1+d+2y, and either E≤2x or b+2y≤2x. With t=b(e mod 2), these imply

    E+t ≤ 2(x+⌊d/2⌋),      E ≤ t+2(y+⌊d/2⌋).

For the second inequality use d even when d<E, rounding up if E is even. For the first, when 2x≥E use d≥b−1 and E≡t modulo two, observing that odd d forces d≥E. Otherwise use 2x≥b+2y and round up when E and b have the same parity. The [Lean check](../../formal/DyadicDescent.lean) covers the integer implications only. These are exactly (3) after multiplication by z^⌊d/2⌋. This proves (1). Sum the top lengths by IR71 (6), using the trace bound r 2^(i−1)d for i≥2, to get (2).

## Sharpness and scope

Take π²=2 and the graph of π. The downstairs length is one since D has valuation one. For z³=π the upstairs length is two and d=2. For z²+πz+π=0 it is one and d=2 since 2z+π has valuation two. Both gains equal one. Taking direct sums gives equality at every rank.

[Checks](check.py) compare binary elimination with the upstream ghost matrices for pure towers and test (1) on kernels after truncated substitutions. [Further experiments](search.py) only sample binary lines in cubic towers. At higher depth the lower ghosts must lift together. Applying (3) separately to adjacent ghosts does not prove that simultaneous lifting statement.
