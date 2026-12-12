# Independent check of the marked norms over F

I find the character identifications and ordered primitive in [Restriction](Restriction.md) correct under [A210 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md) and [RA198 §1](../029/E27.md). This review concerns the norm step, conditional on the preceding finite identity for v.

A210 fixes A₂=(0,0), B₂=(1,0) and its column convention makes gA₈−A₈=A A₂+C B₂ and gB₈−B₈=B A₂+D B₂ on H. The four-division field contains i by the Weil pairing, r and s by the marked abscissas. Their squareclasses as radicands −1, λ, μ are independent by valuations at 3 and 7 and the sign. The mod-four image has eight elements, proving equality of the fields.

Under translation by A₂ the function f₁ changes sign and f₀ is fixed. Translation by B₂ does the reverse. For example substituting x↦λ/x and y↦−λy/x² in ((x−1)²−μ)/(2y) gives −f₁. Consequently the signs on f₁(A₈), f₁(B₈), f₀(A₈) are A,B,C in that order and the respective squares are r−1,s,r. Inverting the signed λ quartic root preserves its binary character. The determinant is 1+4(A+D) modulo eight, so the sign on √2=ζ₈+ζ₈⁻¹ is A+D. These statements are independent of the higher root phases.

Put I=A+D. In F one has 2=−i(1+i)² and −1=i². The rational parametrization in Restriction gives the following ordered substitutions

    χ_t=A+B,    χ_u=C+D,    χ_(t/2)=B+D,    χ_(e/2)=D.

Hence the proposed three cups evaluate on (g,h) as

    (A+B)(g)(C+D)(h) + (B+D)(g)D(h) + D(g)D(h)
    = A(g)C(h) + A(g)D(h) + B(g)C(h).

No swap in cohomology was used. I independently checked all 256 pairs of binary matrix residues.

For the first norm the numerator product is (1+iu)²−t=2iu and the denominator is (1+i)²=2i. The second norm is 1−e/2=t/2. I also verified both polynomial identities symbolically. For a chosen square root R of the norm input a, set S=√b. In g(hR) the factor S enters exactly when χ_c(h)=1 and acquires sign χ_b(g). Two inversions cancel, giving dj(g,h)=χ_b(g)χ_c(h). Thus only the first primitive needs the pointwise product correction. With i fixed on H the quartic Kummer coordinate has ordinary addition modulo four and its upper bit has differential D∪D by the carry law. Both norm inputs are integral away from S and have unit norms there, so all auxiliary root extensions are unramified there.

This constructs the required primitive on H under the stated finite identity. It does not certify descent or the proposed enumeration of squareclasses.
