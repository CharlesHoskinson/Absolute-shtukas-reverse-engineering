# Trace of the descended class

Local deduction pending review, with the [descent hypotheses](Descent.md). Work on the test field L′ of IR40 for n=2, with the compatible roots and the perfect prism B of [Round 67](../067/Window.md). All computations in the syntomic cokernel have coefficients modulo 25. We show that the unweighted sum on the 25 branches of (1) in [Descent](Descent.md) is represented by

    −5u.

This is a nonzero member of the fivefold first marked line. Here u is the unit in the contact-two equation for the correction. It need not be the marked endpoint unit.

## Summation in the prism

Use the same letters T and d for the Teichmüller lift of compatible roots of 5^(1/25) and for 5−T²⁵. Take y and ξ the Teichmüller lifts for a chosen 25th root of 25u and a primitive 25th root of unity respectively. All evaluations W ↦ y ξ^k are δ-maps. The absolute target is computed on B, so the degree-zero chart representative suffices. The orientation is pulled from the T prism for all branches. In the cokernel we may replace d²b by φ(b). Terms of weight strictly above 7/2 vanish by [the length-two division argument](../067/Window.md).

Set S=Σ_{k=0}^{24} ξ^k. There exists E in B with

    S = d φ⁻¹(d) E.

Indeed S=Φ₅(ξ) Φ₅(ξ⁵) using the cyclotomic polynomial. The first factor is killed by θφ and the second by θ. Since ker θ=(d), the divisibilities follow. In particular, putting C=φ²(E),

    θ(C) = 25 / (θφ²(d) θφ(d)) ≡ 1 mod 5,

because the two denominator factors are 5−5²⁵ and 5−5⁵. This calculation is integral before reducing the coefficients. In particular the sum S itself must be retained in the prism.

From (1) the trace is

    d T⁶ y S + (d−T⁵)y⁵ φ(S).

Replace d² in the first term by the divided map. The result is

    d y⁵ φ(E) [T³⁰+(d−T⁵)φ(d)].

Since T³⁰=(5−d)T⁵ the bracket is d(5−T⁵)+(d−T⁵)(φ(d)−5). The latter product vanishes after multiplication in the cokernel because φ(d)−5=−T¹²⁵ has weight five. A second application to d² gives

    (5−T²⁵)y²⁵ C = d y²⁵ C.

Write y²⁵=T⁵⁰ U, where U is the Teichmüller unit of the quotient of the compatible sequences and θ(U)=u. Since T⁵⁰=(5−d)², the class becomes d²(d−10)UC modulo 25. A third application gives (φ(d)−10)φ(UC), hence −5φ(UC). The reduction of UC in the tilt differs from the rational residue of u by valuation at least one, because θ(UC)≡u modulo five. Frobenius increases this to at least five. Thus the result equals −5u in the cokernel.

## Identifying the constant

We need a nonzero constant in the mod-five cokernel on the test field. The [rational descent of the first marked residue](../064/Transfer.md) shows that the IR41 class D₂,₁ is the restriction of a weight-two class over Q₅. In detail the antecedent in F=Q₅(ζ₅) has multiplicative character 3 under ζ₅ ↦ ζ₅², so tensoring with ζ₅ makes it invariant. Descent uses the prime-to-five degree four. Its restriction to L′ is nonzero by [IR40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). By [Bhatt–Mathew Theorem 1.8](https://arxiv.org/abs/2202.04818v2) lift the rational class to H¹_syn(Z₅,F₅(2)), using regularity only on this DVR.

Project to the relative prism with coordinate t ↦ 5 and equation 5−t. By [Round 65](../065/Reduction.md) a representative modulo five is a+bt. In fact b=0. On the double chart write f=t′−t. The orientation change has no term of degree one in the twisted presentation, since φ₁(f) starts in weight five, with t,f of weight one and higher generators weighted by level. This follows from the product formula used in [Descent](Descent.md) with d′−d=−f. Inclusion from N² has weight at least two. The divided map on d² times a coefficient is a fifth power, and terms involving f or its higher generators have divided weight at least five. Equivalently use the overlap filtration in Round 65. No linear f can occur in the coboundary, so b vanishes.

The δ-map t ↦ T²⁵ carries 5−t to d and preserves the chosen orientation, by naturality of the normalized filtered orientation under this substitution. Both orientations specialize to the same normalization at zero. Hence the test restriction is a constant. It cannot be zero since its generic image is D₂,₁. Thus the constant 1 spans this line after generic realization. The inclusion on field H¹ from mod-five to mod-25 coefficients is injective since μ₂₅ lies in L′ and H⁰ reduces surjectively. The trace −5u therefore spans the indicated order-five subgroup. This determines membership up to a nonzero residue scalar, without specifying the numerical change of basis from the oriented prism to a chosen Kummer generator.
