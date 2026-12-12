# The last degree-five map, with coefficients modulo 25

Local conditional deduction pending review. Fix n≥2 and M=5ⁿ. Use O=O_n, π, L′ and rational unit u as in [IR40 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). Write v≥2 for the contact. Consider **any** weight-two class in H¹_syn(O[W]/(W^M−5^v u), Z/25(2)). No unit presentation is required.

By [AP164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) push along Y=W^(M/5) first. Denote the resulting absolute class on Q=O[Y]/(Y⁵−5^v u) by x. The original sum is now the sum of the five substitutions of x. Two properties of x will be used.

## Constant coefficient

Under Q → O/25 sending Y to zero, x reduces to zero with **mod-five coefficients**. Indeed by base change the preceding trace becomes the nilpotent power trace of degree M/5, a multiple of five. Apply [the scaling argument](../065/Scaling.md) with R=O/25. The same proof works here because (Z₅,R) is bounded and the coefficient projection after the two flat perfect δ-base changes still preserves the completed filtration and commutes with Frobenius. Nilpotent base change uses the flat monic presentation.

Use the oriented relative presentations of [IR39 §§2–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fc6a4e52827e2e1760f4345015d9abc93a084035/research/independent/41-prismatic-trace.md), with T mapping to π, Eisenstein equation d(T) with constant 5 and degree e, and variables sent to fifth powers by Frobenius. Take J=Y⁵−5^v u. On the overlap add f=Y′−Y. The regular sequences modulo d and modulo (5,d) follow by monic division. Use [AKN §§3.4–3.5 and Proposition 4.24](https://arxiv.org/abs/2405.04329v1) and the [relative comparison](https://arxiv.org/abs/2310.12770v2). In the twisted prism D write N for Nygaard levels. The relative image is a class modulo can−φ₂ on N², where φ₂ divides Frobenius by φ(d)² before reduction.

One may choose a polynomial representative h=Σ h_l(T)Y^l modulo 25. In fact N⁴ dies in the cokernel. On N^m for m≥4 the divided map contains the factor φ(d)^(m−2), hence lands in N^(5(m−3)) modulo 25 by φ(d)=d⁵+5δ(d). This strictly raises level, so the geometric series converges. The first higher equation generators occur at level five. Below level four the basis uses only d,J and lifts of the power basis, giving polynomials.

The constant h₀ modulo five dies already on the relative prism for O. To see this, specialize Y to zero in the relative presentation for O/25 with extra equation T^(2e). Modulo five put weight 1/e on T, one on d and two on that equation, with higher equation generators of weight twice their level. Through weight 5/2 the only contributions of can−φ₂ on N² come from d² B(T). Indeed the new level-one factor by itself needs one d and has combined weight three. Its divided image has weight at least ten since δ(T^(2e))=0. Its square also contributes nothing. Higher levels ≥4 map above the cutoff by the level estimate, and powers of the new equation below level four need no higher generators. The low-weight coefficient monomials are independent by the filtered basis of AKN Proposition 3.34, with T^(2e) the ordinary monomial at that weight. Thus h₀ equals d² B−φ(B) through that weight modulo five. On O every term of higher weight dies by iterating w ↦ 5(w−2), since d mod 5 is a unit times T^e. This proves the assertion. In the sum modulo 25 the constant contributes 5h₀, which therefore dies. This step uses the preceding trace and would fail for an unrestricted x on Q.

## Linear coefficient on the overlap

We claim that for l=1,2,3,4 one has h_l=dG_l modulo 25, and G₁ mod 5 has T-order at least e/5. These are two different precision assertions.

The difference h(Y′)−h(Y) is (can−φ₂)z for z in N² modulo 25 by absolute functoriality. Take the linear f coefficient in N¹/N² after setting f=0 in the constant terms. Equivalently expand modulo N², retaining the independent f summand over Q. The left side gives the ordinary derivative. On the right inclusion contributes nothing. Higher equation generators under φ₂ are killed by φ(d)³ modulo (25,N²). For the remaining terms use the integral identity of AKN Lemma 3.26

    φ₁(f) = (δ(f)−f₁)/δ(d),     δ(f)=Y⁴ f+2Y³ f²+2Y² f³+Y f⁴.

Here f₁ denotes the level-five generator for f. All coefficients can be chosen independent of Y′ apart from explicit f factors. Thus every linear contribution is a multiple of Y⁴. Monic reduction uses Y⁵=0 in Q/25. Since 1 through 4 are units, h₁ through h₄ vanish modulo (25,d), as claimed.

For the extra bound work modulo five. Retain the pure f coefficients at Y⁰ through d¹, and at Y⁴ through d⁰, discarding J and higher generators. In the basis below N⁴ these comparisons lose no term. Indeed J=Y⁵ modulo five, δ(J)=0 modulo five as v≥2, and φ₁(J) is then a multiple of its level-five generator. A power f⁵ reduced via Lemma 3.24 carries d⁵ modulo five. Terms at levels ≥3 under φ₂ have a factor d⁵. At level two the only possible divided contribution to these coefficients comes from d f B(T,Y), with deg_T B<e and deg_Y B<5. It gives Y⁴ f B(T,0)⁵/δ(d). The f² term cannot give a linear f term. At Y⁰ the inclusion gives d f B(T,0) through the indicated order, so G₁≡B(T,0) modulo (5,d). At Y⁴ the derivative of h contributes zero since the derivative of Y⁵ vanishes modulo five. Hence B(T,0)⁵=0 modulo (5,d), which proves the bound.

This uses only necessary overlap conditions. The next step evaluates the resulting [three coefficients](Window.md).
