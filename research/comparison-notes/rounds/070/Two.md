# Two factors suffice in the weight-two test

Local conditional deduction pending review. Assume the chart, orientation, truncation and specialization of [Joint](../069/Joint.md). In particular I=(d,F), d=5−T²⁵, F=H²⁵−6, X=H−1. For m≥2 distinct factors of contact at least two, we show R₂₅ vanishes modulo (5,I²). This removes the use of R₁₂₅ in Joint.

## The lost digit

Write R₁=h₁=d a+F b modulo (25,I³). Joint (1) gives U₁=∂T R₁ and

    ∂T h₅ = −T⁴ P(U₁) modulo (25,I).

Here we may lift U₁ as d ∂T a+F ∂T b. Differentiating d gives a multiple of 25. Both choices in I differ by 25I+I³ since the quotient by I is five-torsion-free. The divided image of the difference vanishes at this precision.

Use the free basis T^i X^j, 0≤i,j<25 of A/25. The derivative on the left descends to this ring and has zero T²⁴ coefficient. On the right a term T^i in a or b contributes T^(5i−1) with multiplier i before reduction. Only positive multiples i=5l contribute, with multiplier 5l·5^(l−1). Thus only i=5 survives. Since P(d)=1 and P(F)=(6⁵−6)/5 modulo I, the coefficient forces

    5 (φ(a₅)+P(F)φ(b₅)) = 0 in (Z/25)[H]/(H²⁵−6),

where a₅ and b₅ denote T⁵ coefficients. Cancel five into the reduction modulo five, then set X=0. By Joint (2), writing [i,j] for the T^i X^j coefficient modulo (5,I²),

    c=[25,0]R₅=[5,0](a−b)=0.

This is where reducing the overlap modulo five at the outset would lose information. The [earlier control](../069/check.py) with R₁=T³⁰+X²⁵−T²⁵ has c=−1. Its apparent pure X solution fails this test. The constant term of R₂₅=P(R₅) is −c−[0,25]R₅=0, so [0,25]R₅=0 too.

## Varying H

Add the chart difference e in H, with linear overlap coefficients V_j in I. The orientation d is fixed. The linear term of δ(e) is H⁴e and ∂X F=25H²⁴ vanishes modulo 25. The same linear comparison as Joint (1) gives

    V₁=∂X R₁,    V₅=∂X h₅+H⁴P(V₁),    V₂₅=∂X h₂₅+H⁴P(V₅).

Work modulo (5,I²). Ordinary derivatives contribute zero at X-exponents 4 modulo five. Only X⁴ in H⁴ contributes there since P has exponents divisible by five. Hence

    0=[0,24]V₂₅=−[25,4]V₅−[0,29]V₅.
    [25,4]V₅=−[30,1]R₁−[5,26]R₁=[25,5]R₅,
    [0,29]V₅=−[25,6]R₁−[0,31]R₁+[0,26]R₁=[0,30]R₅.

The derivative multipliers 1,26,6,31,26 are all one modulo five. Consequently the remaining coefficient s=−[25,5]R₅−[0,30]R₅+[0,25]R₅ vanishes. Joint (3) already kills r. The argument works also at indices k,5k,25k for k prime to five with 25k<25m, replacing h,U,V at those indices by k times their values.

[Sum](../069/Sum.md) uses only the low equations through index 31 and this vanishing. Each block trace therefore vanishes separately for m≥2. [Round 68](../068/Trace.md) supplies a single contact-two exception. Sharpness concerns only this specialized scalar test.
