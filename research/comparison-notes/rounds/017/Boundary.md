# The two power endpoints at p=5

Use the [scaling tower](Tower.md) and the row-one power endpoint from [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) at the depth-one cusp as in [Round 14](../014/Jet.md). Work on the z disk, θ=(1+z)∂_z, θa/a=5l. Here l≡1 modulo 5, since the half-nome is X/16 times a unit series with constant one in X/16, X=x^5(1+z)^5, and x has valuation one. In fact θ applied to the unit factor gives 5X times an integral series. Use ord(5)=1 throughout. At both depths v=5. At M=5 the minimum base scale is h=0 and λ=l. At M=25 it is h=3 and λ=25l.

Allow every tower derivative respecting the second-root group scheme. Thus at positive levels in the moving chart

    D t = 5^4 G(V,z,t)

where G has zero constant in t and W-degree zero. Its coefficients in V have degrees below M. We allow arbitrary sections. At the first algebra splitting level j₀, the following test is exact. When it fails the first horizontal level is j₀+1. A successful test gives an equivariant section.

| M | Normal order k | j₀ | Test |
|---|---|---|---|
| 5 | 1 to 4 | 1 | five coefficient tests modulo 5 |
| 5 | ≥5 | 2 | automatic |
| 25 | 1 to 24 | 4 | five coefficient tests modulo r^20 |
| 25 | ≥25 | 5 | automatic |

For M=5,j=1 put P=G(VR₀(t),z,t), where R₀ is the canonical first root from [Round 16](../016/Result.md). For M=25,j=4 put P=G(V,z,t). Form P_i by taking the coefficient of V^i. For q=0,1,2,3,4 use i=q at M=5 and i=5q at M=25. The test is

    Every coefficient of z^(5s+4) in (1+z)^(q−1) P_i vanishes
    in the indicated quotient, for s≥0, separately at each t degree.

In particular G=t fails at both nonautomatic levels. G=(1+z)t passes. These actions are expressed relative to θ. Changing the base vector field also scales the prescribed action on t.

## Proof allowing root-dependent actions

In the inverse substitution of [the scalar calculation](Result.md) write R=R₀(1+X) where X has order ≥5−n. Transport the derivative to the constant presentation with Dt=5^4 G(VR,z,t). This is forced by a horizontal section, since the isomorphism fixes t. Conversely, with this rule the same generator equations suffice. The substitution in G may be made before reduction in the torsion-free truncation. Its reductions needed below are independent of the arbitrary lift.

At M=5,j=1 put X=5^4 F. The condition DR=0 modulo 5^5 is exactly

    (θ + V∂_V) F = −P modulo 5.

Indeed R₀'/R₀=1/(1+5t), and we have displayed the W-degree zero part of the equation. The derivative on the left acts diagonally on the V basis. Other W-degrees cannot enter. Conversely choose F in W-degree zero solving this equation. Form Y as the normalized Mth root of (1−bVR)/(1−bV) over the rational truncation. It is integral since the ratio to the canonical second power differs from one in order ≥5, so the binomial correction is integral. The same differentiated identity as (2) of Result.md with E=1 gives horizontality, since b/M=1. At j=2 the canonical section already works for all G by the t derivative factors of both roots, of order ≥1.

At M=25,j=4 put X=5^3 F. Now R₀≡1 modulo 5 by the first root coefficient bound. In (2) of Result.md the W-degree zero part of DE/E has order ≥5, because E−1 has order ≥3, h=3, ord(λ)=2 and Dt has order ≥4. The mixed error from replacing E by one has order ≥6. Multiply (2) by (1−bVR)/V as there, replacing R by R₀ in the DE/E term at cost ≥6. Keeping all of W-degree zero gives

    ord((DR) at W-degree zero) ≥ 5+2−1/5 = 6.8.

Thus the W-degree zero part of F must satisfy, after division by 5^5,

    (5θ + l V∂_V) F = −5G modulo order 1.8.

Indeed R₀'/R₀=5²/(1+5^4 t), and Dt times ∂_t X has order ≥7. These are equations on the lifted coefficients, with F chosen before reduction. Conversely any such F in W-degree zero gives the required bound for the entire DR. The normalized second root for this R is integral since the perturbation of its power has order ≥3+1/5>n+1. Again (2) with E=1 proves the claimed horizontality. In both constructions (1+X)^M is one modulo 5^5. At j=5 the presentation is constant.

For i prime to 5 in the M=25 case the operator 5θ+i l is invertible modulo order 1.8 by factoring off i l and using the finite geometric series for a 5-divisible operator. For i=5q divide by 5 and reduce modulo order 0.8, which is r^20. Both depths now require solving (θ+q)F_i=−P_i in the specified ring of characteristic five. Multiplication by (1+z)^(q−1) turns the left side into the ordinary derivative of (1+z)^q F_i. Its image misses precisely the listed coefficients, even over this nonreduced coefficient ring. This proves the tests and [the tower bound](Tower.md) gives the next level.

For scalar actions the only test is q=0, so this agrees with [the scalar reduction](Result.md). The calculation is internal to scaled coherent charts. Neither the group action nor the choice of normal deformation is inferred for a supported comparison.
