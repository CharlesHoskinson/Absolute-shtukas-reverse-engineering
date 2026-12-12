# A small upper bound for the pure quotient at five

Use the actual zero-valuation lattice L and b of [AP69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/42-all-active-inverse.md), weight four, t=5^d w with w a unit, q=t² and d≥25. Assume the actual rational Hodge formulas of [AP65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md) including AP63/67, and the absolute period inputs of [GT24](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/16-marked-prismatic-endpoints.md), including its A172 sharpening. Define

    ε = 1 if 5∤d and w⁴≡1 mod 25, and 0 otherwise.

Then the following bounds hold on the unmodified pure quotient.

    5∤d       ε ≤ b ≤ 5+ε
    5 | d     0 ≤ b ≤ 3

The second line uses the good-prime degree-two lattice in [CB69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/44-sharp-absolute-local-lattice.md). Without that extra input the same argument gives b≤5+ε for every d≥25. These are upper bounds. No assertion of attainment is needed. They apply before the AP70 valuation saturation, before a reduced layer, and before any global indexed basis correction.

## Constants and lifting

Write Z=C+A for bottom and analytic part, H=X−rZ for the marked generator with ord₅(r)=d, s=ord_L(H), z=ord_L(Z). Orientations in AP65 and Round 22 may negate a whole vector, leaving these orders unchanged. The factor u=16α/4!=−16 and all Γ_j=(−2)^j(4)_j are units. For 0≤j≤4 the exact Hodge coordinate orders are

    ord₅(X_j)=d,      ord₅(A_j)=2d.

Indeed the leading coefficients in AP65.1 are units, including the half at j=4. For the remaining terms of degree m≥2 in the input series the possible loss is at most 5 ord₅(m), strictly below (m−1)d. Thus the general AP69 allowance B=1 can be replaced by zero here.

In GT24 the corrected intersection allowance K₅(5)=1+ord₅(1!)=1. Its original lifting exponent is 9+1=10. The sharper A172 version recorded there gives 5+⌊4/5⌋+K₅(5)=6. Equivalently, the numerator argument in CB69 needs no logarithm denominator allowance through degree four. Start with coordinates in 5⁵ℤ₅. Each term of row i has coefficient valuation at least 5−n_X≥1, where n_X≤i is the degree in the valuation variable. After Frobenius it has divisibility at least 5+n_Y≥i+1 since both period variables acquire a factor five. The absolute correction gives an eigenlift. GT24's corrected rational intersection then costs just one more five. This uses the stated Fontaine–Messing and absolute kernel inputs. Using the older coarse allowance involving ord₅(5!) would lose a digit. No good-prime equality in degree four is assumed.

Thus ord_L(X)≥d−6 and ord_L(A)≥2d−6. By [Bottom](../022/Bottom.md) the normalized bottom has order zero on its own Tate lattice and precisely ε in the full free pure image. Its valuation projection is zero, so intersection with the zero-valuation space preserves that order. The analytic part cannot change it. Hence z=ε and s≥d−6.

## Projection after primitive cancellation

If b=z there is nothing to estimate. Otherwise the primitive elements 5^(−z)Z and 5^(−s)H agree up to a unit modulo 5^(b−z)L by quotienting the saturated line of H. The top logarithm of their difference has order d−s since 2d−z>d−s. Integral top logarithms have order at least one, giving

    b ≤ z+d−s−1 ≤ ε+5.

This is AP69.2 with the improved cube. With only GT24's original exponent ten the same proof yields ε+9.

When 5 divides d, apply the integral symmetric contraction to degree two, retaining twist one. In ordinary monomials it is the second derivative in the top direction, with multipliers 12,6,2 on grades 0,1,2 and zero thereafter. Equivalently contract twice using the top quotient as in AP69b. The Hodge-adapted coordinates transform by the same factors by functoriality. All are units at five. Here p=5>2+2 and 5 divides ord₅(q)=2d, so CB69's **degree-two** lattice has third coordinate in 5³ℤ₅. The grade-two coordinate of the contracted difference has order d−s by the same strict inequality, since this grade sees no C. It follows that

    b ≤ z+d−s−3 ≤ 3,

using ε=0. This improves the top-only inequality without using a degree-four diagonal lattice or assuming q is a fifth power. At d prime to five that particular diagonal conclusion does not follow from CB69.
