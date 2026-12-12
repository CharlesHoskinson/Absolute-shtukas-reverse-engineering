# A mixed derivative obstruction on the joint order

Local deduction pending independent review. Work at M=25 with weight two and coefficients modulo 25. Use the compatible specialization of [IR40 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). Put

    A = Z₅[T,H]/(T²⁵−5,H²⁵−6),    X=H−1,    d=5−T²⁵,    F=H²⁵−6,
    R = A[W]/J,    J=∏_{i=1}^m (W²⁵−a_i),    a_i∈25 Z₅.

Use distinct nonzero parameters. The [IR35 base](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/37-branch-periods.md) maps to A by r ↦ T and the prescribed compatible roots of rational units, products of Teichmüller units and H^α. The latter powers converge in A because X is nilpotent modulo five. This is one specialization, sufficient as a necessary test for a comparison required on that chart. Arbitrary inputs on the larger order with an independently adjoined ζ₂₅ are outside the assertion.

## Equations before evaluation

Use the two-chart calculation of [Round 68](../068/Descent.md), adding F to the regular sequence and using φ(H)=H⁵. The base is completed at 5,T,X,W. The regular reductions are T²⁵,X²⁵,W^(25m), plus the chart differences. The same N⁴ truncation and twist calculation apply. We need only two differences, f in T and g in W, keeping H fixed. Any absolute class gives a representative h=Σ h_j W^j and an overlap cochain z in N² with Δh=(can−φ₂)z. Write the linear terms of z as

    f Σ U_j W^j + g Σ_{j≥1} R_j W^(j−1).

Write I=(d,F). Below W-degree 25m the coefficients U_j and R_j lie in I modulo 25, determined modulo I³. Indeed J reduces to W^(25m). Before coefficient reduction φ₁(J) enters the divided map. Modulo 25 and N⁴ its only possible term from δ(J) is −5(Σ a_i/25) W^(125(m−1)) divided by δ(d). When m≥2 this exponent is at least 25m. Higher generators have already disappeared. Thus J terms cannot feed the low degrees considered here.

Write P for the divided Frobenius φ₁ on I. The image of I³ vanishes modulo (25,I³) by its factor φ(d)². From the linear terms of φ₁(f) and φ₁(g), using δ(d)=1 in the truncation, one obtains for 1≤j<25m

    j h_j = R_j − [5 divides j] P(R_{j/5}),
    ∂_T h_j = U_j − [5 divides j] T⁴ P(U_{j/5}).               (1)

Terms in brackets are included only at multiples of five. Coefficients are compared modulo (25,I³). Higher powers of the differences cannot yield linear terms at these levels, by the same monomial rule as in Round 68. Ordinary differentiation respects this calculation since d_T=−25T²⁴ and F_T=0.

## Reduction modulo five

Now I=(T²⁵,X²⁵). Work modulo I². For q=T²⁵a+X²⁵b the rule is

    P(q) = −a⁵ + (−1+X²⁵)b⁵.                                 (2)

Indeed P(−d)=−1, and δ(F)=(H¹²⁵−6−F⁵)/5 has constant (6⁵−6)/5≡−1 and linear coefficient 6⁴≡1 in F. Also P(I²)=0 in this quotient because φ(d) reduces to d⁵. This justifies (2) using lifts of the two generators, without attributing a δ-operation to the reduced ring.

For m≥2, (1) implies

    R₁=h₁,    R₅=P(R₁),    R₂₅=P(R₅),
    U₁=∂_T R₁,    U₅=∂_T h₅+T⁴ P(U₁),
    U₂₅=∂_T h₂₅+T⁴ P(U₅).

Every exponent in R₅ is a multiple of five in each variable. Since R₅ lies in I, dividing its monomials by T²⁵ or X²⁵ and using (2) shows that R₂₅ is a linear combination r T²⁵+s X²⁵ modulo I². Its constant term is zero by membership in I.

Use [i,j] for the coefficient of T^i X^j. Since U₂₅ lies in I, its [24,0] coefficient is zero. Ordinary derivatives cannot contribute at T-exponent 24 modulo five. Hence

    0 = [20,0]P(U₅) = −[29,0]U₅ − [4,25]U₅.

These two coefficients equal [30,0]R₅ and [5,25]R₅ respectively. To check this, set a,b,c,e,k equal to the [31,0], [6,25], [26,5], [1,30], [1,25] coefficients of R₁. By (2) the two coefficients of R₅ are −a−b and −c−e+k. In U₅ the derivative of h₅ contributes zero at T-exponents 29 and 4. Applying (2) to ∂_T R₁ gives the same expressions with multipliers 31,6,26,1,1, all one modulo five. Therefore

    r = [25,0]P(R₅) = 0.                                      (3)

For m≥5 we can also read the W¹²⁴ coefficient of the g equation. At the boundary m=5 the linear g term is still below W¹²⁵. Differentiating W¹²⁵ contributes zero modulo 25, and δ(J) cannot contribute below W¹²⁵. Thus the first equation of (1) still applies there even though the second equation was stated only for j<25m. It gives R₁₂₅=P(R₂₅) in I. Taking the constant in (2) gives −r−s=0. Thus

    R₂₅ = 0 modulo (5,I²) for m≥5.                           (4)

Five is sufficient. For m≤4 the level-one factor J can already be present at W¹²⁴, so the argument that R₁₂₅ belongs to I no longer applies.

## Nonextension of the single block witness

The [Round 68 representative](../068/Descent.md) has h₁=dT⁶, giving R₁=−T³¹, R₅=T³⁰ and [25,0]P(R₅)=−1 by (2). This contradicts (3) already when m=2. On restriction to one block the coefficient h₁ modulo (5,I²) is unchanged. Use the same δ-base for the quotient map. J reduces to a multiple of W²⁵, and any change of representative from inclusion of N² contributes only I² in W-degree one. The divided image has only W-exponents divisible by five in this range, since δ(W²⁵−25u)=0 modulo five and higher equation generators vanish. Hence even replacing the representative by a cohomologous one cannot fix the contradiction. This concerns extension of that class. Excluding every way of matching its trace needs the [separate sum argument](Sum.md).
