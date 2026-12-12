# A weight-two detector on the base modulo 25

Local deduction pending review. Write S_h(R)=H¹_syn(R,Z/5^h(2)). The claim is that

    S_h(Z₅) → S_h(Z/25)

is injective for h=1,2. The two uses of 25 at h=2 are different. One is a coefficient precision, the other is the base ring. All filtration calculations below use Antieau, Krause and Nikolaus, [On the K-theory of Z/p^n](https://arxiv.org/abs/2405.04329v1), abbreviated AKN. For relative syntomic descent also use their [relative comparison](https://arxiv.org/abs/2310.12770v2).

## Modulo five on the source

Use the relative δ-base A=Z₅[[T]], φ(T)=T⁵, T mapping to 5, d=5−T. Choose the Breuil–Kisin orientation for d as in AKN §§4.1–4.2. By Proposition 4.24 the relative syntomic complex is the fiber of can−φ₂ from Nygaard level two to the completed twisted prism. Here φ₂ divides Frobenius by φ(d)² before reduction. In cosimplicial degree zero for Z₅ the relative degree-one group modulo five is

    F₅[[T]] / { T²G(T)−G(T⁵) }                         (additive quotient).

Every class has a representative a+bT. Terms of degree ≥3 disappear by the convergent geometric series for the operator T^j ↦ T^(5(j−2)) on that tail, and T² represents 1. These representatives are unique by comparison through T².

The edge map from absolute H¹ into this relative H¹ is injective. Here are the descent details. Use the cosimplicial bases in AKN Lemma 4.25 and the relative paper Theorem 1.2(6), Corollary 1.3. The terms are connective after reduction by the free completed bases of Proposition 3.34. To exclude a degree-one contribution from cosimplicial degree one it suffices that the relative H⁰ at the double base vanish. There write f=T₁−T and use the monomials in d,T,f and the higher equation generators of levels 5,25,... . Modulo five count T and f with weight one, and the higher generators with weight their level. By Proposition 3.34 this is the complete F-filtration, with d reducing to −T. The Nygaard-two part is the weight ≥2 tail here. Indeed the only equation has weight one, so the basis is obtained by filling each missing level with a d, which reduces to a T up to sign. Thus the inclusion is injective modulo five.

For a term with b copies of d used toward the two required levels, the divided image has weight at least 5(w−b) at weight w. This follows by φ₁(d)=1 and the filtered divided Frobenius on equation generators, as in [IR39 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fc6a4e52827e2e1760f4345015d9abc93a084035/research/independent/41-prismatic-trace.md). More explicitly, in the basis of Proposition 3.34 the element d^b T^k times equation monomials of total level l has b=max(2−l,0). Its divided image has weight ≥5(k+l), with an additional factor φ(d)^(l−2) if l>2. For w≥3 this is strictly larger than w. At weight two the d² term alone gives a constant, and all terms involving f have image of weight ≥5. A fixed vector must therefore have zero d² coefficient, then zero other weight-two coefficients, then vanish by strict increase. This proves the H⁰ assertion.

## Reduction of the relative classes

For R=Z/25 there is the extra equation T², with generator f₀=T² of Nygaard level one and F-weight two. Truncate through F-weight two. The untwisted notation below suppresses the same oriented twist on both sides. The target basis is 1,T,T², and the level-two basis is d²,d²T,d f₀ by [Proposition 3.34](https://arxiv.org/abs/2405.04329v1). These are free integral filtered windows, so derived reduction has no extra term. In this window modulo five the three images under can−φ₂ are respectively T²−1,0,0. For the third image the divided Frobenius of f₀ has weight at least ten, since δ(T²)=0. Higher filtration terms cannot contribute. The reduction map preserves T and the orientation. No nonzero a+bT dies. This proves injectivity for h=1.

## Why the target has a nonzero coefficient inclusion

We compute the integral weight-two group on Z/25. AKN Corollary 2.14 permits the F-window [1,3]. In the square of Corollary 4.44 the connection on the full twisted prism is invertible there, with graded entries 1,2,3 by Lemmas 4.60–4.62. Thus the syntomic complex is equivalent on this window to the Nygaard-two connection complex. By Proposition 3.34 the bases on its two sides, with the connection shift on the right, are

    d²T, dT², dT³        and        d, dT, T².

To compute the connection use its commutation with inclusion and reduction (Lemmas 4.55–4.56). On the full prism write the three columns for T,T²,T³ in the target basis 1,T,T² as

    (1,b,c), (0,2,e), (0,0,3).

Indeed below weight four the monomials reduce unchanged, and on the associated graded the coefficient of the first overlap generator in (T+g₀)^j is j. Its powers of degree two and three are distinct basis elements killed by θ, and the twist comparison is 1 on the associated graded. See Definition 4.41 and the proof of Lemma 4.61. No off-diagonal values are needed.

Substitute d=5−T in the input, apply these columns, and express the result in the shifted Nygaard basis by the inclusion. The matrix is

    [ 5                   0       0 ]
    [ 5b−3                2       0 ]
    [ 25c−10e+5b          5e−1   15 ].

The determinant is 150, and the bottom left two-by-two minor is 3 modulo five. Hence H¹ is cyclic of order 25 and H² vanishes. As a check, [AKN Appendix A.3](https://arxiv.org/abs/2405.04329v1) records exactly these K₃ and K₂ values, with the convention on [page 61](https://arxiv.org/abs/2405.04329v1) and the identification of Corollary 2.16. The calculation uses the matrix, independent of that table.

Consequently F₅(2) → Z/25(2) induces an injection on H¹ of this base by the coefficient sequence, since the two groups identify with the integral cyclic group modulo five and modulo 25. If a source class at h=2 dies, its residue vanishes by the h=1 assertion. It comes from a mod-five class by the coefficient sequence. The target injection and the h=1 assertion force that antecedent to vanish as well. This proves the claim.
