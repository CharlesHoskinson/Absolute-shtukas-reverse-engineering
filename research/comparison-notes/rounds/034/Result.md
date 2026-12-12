# The missing AT-1 evaluation requires an infinite-order class

**Local conditional deduction.** On the weight-four 96+119=215 fiber at two, the finite contribution is m=0. Under the indexed theta comparison the mixed index exponent is j=1. The one missing digit must therefore come from the free part of the strict quotient of [Round 25](../025/Result.md). This addresses the source of the evaluation on this fiber. The independent real estimate, the exact two-zero scalar and the general arithmetic comparison remain open.

## Inputs and exact odd rank

Use the pinned A210/CB93 duality and stable ranks, [Round 32 integral existence](../032/Result.md), [the Round 33 reference](../033/Result.md), the signed Tate identifications and the [Round 27 lattice and interpolation arguments](../027/Result.md). Keep Y normalized to y₈*. The [new computation](Projection.md) forces R₅(Y)=R₄₃(Y)=32 mod 64. Every odd coordinate of Y is divisible by 32. The original 3,5,7,17,43 ordering gives R(y₁)=4(1,0,0,0,0) modulo eight for the complementary integral generator.

All two-row minors of the integral dual odd restriction are divisible by 128. In the 3,5 minor the diagonal product has exact valuation seven while the cross product has valuation at least eight. Therefore its elementary divisors are **4 and 32**. The second exponent e of [Round 27](../027/Projection.md) is exactly five. After saturating the dual basis to y₁,Y/4 the divisors are 4 and 8. Rational primal localization at two has rank six and kernel dimension three.

## Integral realization of each mark

Use [the interpolation notation](../027/Scalar.md). For a row X let c_X match it at 3 and 7 on y₁ exactly and on the extra column g modulo sixteen. Let Q_X be the remaining error on Y. For X=η,H′,Z′ the Round 27 result gives Q_X in 32ℤ₂. Since R₅ vanishes modulo eight on U₃, both entries of c₅ are even. Hence

    Q₅=R₅(Y)−c₅(R₃(Y),R₇(Y))ᵗ = 32 mod 64.

Thus the odd compensation ideal is already 32ℤ₂. Set β₅=Q_X/Q₅ in ℤ₂ and use c_X−β₅c₅ at 3,7. This solves the equation on Y exactly while preserving the equations on y₁ and g. The parity on U₃ is unchanged. Residual induction extends it to all U_n. By finite Poitou–Tate and compactness each mark individually belongs to λA in the integral dyadic free lattice. This is existence of a global pure class with the prescribed free dyadic localization, allowing odd compensators and local torsion. The specified rational indexed class itself need not be integral, as explained by [Marks](../027/Marks.md).

In particular Z′ belongs to λA even before adding the saturated marked plane, giving m=0 by [Round 26](../026/Reduction.md). The [rank audit](rank-review.md) also proves the kernel lost in projection from the saturated full localization quotient has order four. The remaining dyadic index is one of 32,64,128 under the CB64/AP130 bound. This proof provides existence and an interpolation formula. It does not compute full integral cocycles or the exact dyadic index.
