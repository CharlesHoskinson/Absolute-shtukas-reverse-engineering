# Tame descent at dyadic depth two

Local argument awaiting review. Use [IR71 §§1–2 and (18)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md). The dyadic base can be ramified. Fix a rank r plane of codimension m. Let the relative ramification index b be odd. Write Gᵢ for the length in upstairs units of the gain of the top lattice at stage i over its scalar extension. Put h=(b−1)/2 and t=⌈b/2⌉−⌈b/4⌉. Then

    G₁ ≤ rh,          G₂ ≤ 2rh + min(m,2r)t.                       (1)

In particular G₁+G₂ ≤ 2r(b−1) whenever b≡1 mod 4 or m≤r. This pays the full discriminant charge at depth two, including every binary line in a tame tower. At b=4a+1 the bounds sum to at most (6a+2a)r. At b=4a+3 and m≤r the sum is at most (6a+3+a+1)r ≤ (8a+4)r. If m is unrestricted in this last case the estimate misses by at most r.

## Splitting the ghost coordinates

Pass first to the maximal unramified intermediate field, which changes no normalized index by (18). Its integer ring is C. Upstairs take a uniformizer z with z^b=π a uniformizer of C. Indeed for any initial uniformizer the ratio of its b-th power to a base uniformizer is a unit. Divide this unit by a base lift of its residue and take a b-th root of the resulting principal unit by Hensel. The resulting powers 1,z,…,z^(b−1) are an integral basis.

At stage i, group terms in the order by k in [0,b). In the ghost s steps below the top use the coefficient of z^(2^s k mod b), including the whole cyclotomic factor. Because b is odd these components partition each ghost. The order splits additively across these components. Indeed it is spanned by

    V^u q^v τ(c z^l),    c in C, 0≤l<b, 0≤u≤i,

by top surjectivity and induction on the kernel V. Each generator belongs to just one component, specified by l≡2^u k mod b. Plane membership also splits because the equations have base coefficients.

Write A for the base top lattice and z^k Aₖ for the upper component at the top. Then A⊆Aₖ, by multiplication by τ(z^k). If 2^i k<b, every generator in the component is τ(z^k) times its base counterpart, since l=2^u k for every u. Dividing preserves plane membership. Thus Aₖ=A for those k, in particular A₀=A. Multiplication by τ(z^(b−k)) gives π Aₖ⊆A for k>0. Every component therefore contributes at most rank(A)=r 2^(i−1) to Gᵢ. The sum of these C-lengths is the upstairs length since the residue fields coincide. This proves the first estimate and bounds the h components with 2k≥b in the second estimate.

## Only the bottom ghost can fail

At i=2 consider the t indices with 2k<b≤4k. Untwist by dividing the ghosts by z^k, z^(2k), z^(4k), respectively. The generators with u=0,1 become integral base generators. Those with u=2 have l=4k−b and become bottom corrections in (4/π)Cⁿ. Hence each top in Aₖ admits a base lift whose top and middle satisfy the plane equations and whose bottom discrepancy lies in (4/π)Cᵐ, using an integral split quotient onto Cᵐ.

Let R be the additive group of possible bottom discrepancies of integral base lifts whose top is zero and whose middle belongs to the plane. It contains 4Cᵐ by V². Sending the top to the bottom discrepancy modulo R is additive and has kernel exactly A, by subtracting a lift realizing the discrepancy. Thus Aₖ/A embeds additively in

    ((4/π)Cᵐ + R)/R,

whose cardinality is at most the residue cardinality to the power m. This proves (1) without requiring R to be a C-module. In the [coordinate calculation](../106/Carry.md) this quotient retains the middle carry.

For comparison with (18), divide the summed gain by four times the absolute ramification index upstairs. The different exponent is b−1. The [tests](check.py) compare lengths on pure towers and check the residue-class split. They do not cover general fields. Deeper dyadic levels, the unrestricted remaining congruence class and wild extensions require further arguments.
