# An all-depth bound and exact deep boundary index at five

## Statement

Take a primitive positive triple A+B=C with three active channels and retained weight four. Assume the actual indexed lattice and common ramification hypotheses of [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) and the Tate specialization inputs listed below. Suppose 5 divides ABC. At its matching place write

    t=5^d w,    a=ord₅(d),    c=ord₅(log₅ w)−1,    m=min(a,c).

Here t is the actual half-nome, d≥1 is the depth of the isolated integer, w is a unit and c can be infinite. By the principal logarithm m is the largest exponent such that t is a 5^m-th power in ℚ₅. Use the unmodified CB41 coordinate z with f(z)=1. Let t₅ be its order in the actual mixed local lattice and write Q₅⁰=5^a₅ ℤ₅ z for the global indexed lattice. The subscript in a₅ distinguishes this global exponent from the order a of the depth.

Then t₅ is finite, and

    m ≤ t₅ ≤ max(m,6)                    at every depth,
    m ≤ t₅ ≤ max(m,2)                    when 5 divides d.

In particular t₅=m whenever m≥2, with arbitrary unit part satisfying this condition. For the [Round 22 family](../022/Deep.md) with d=5^s and s≥2 the unscaled boundary ideal has **exact index 5^s** in the full evaluation ideal. This settles the local nonvanishing and upper-bound question left there. The index can be arbitrarily large, but its logarithm is small relative to height.

Indeed let h=log C with natural logarithms. The single-place contribution I₅ to the [CB98 index](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) satisfies

    0 ≤ log I₅ = (a₅+t₅) log 5 ≤ max(6 log 5, log(h/log 5)).

The global cyclic difference of [Round 21](../021/Index.md) proves a₅≤0 at every depth. Localization gives the lower inequality. Finally m≤a and 5^a≤d≤h/log 5. The family has a₅=0 by its three valuation witnesses and m=a=s. There log I₅=log((h−log 3)/log 5), showing that the logarithmic dependence cannot in general be replaced by a constant. This is a finite-place estimate on a specified arithmetic index. It supplies no independent global comparison or real lower bound.

## Proof and dependency split

[Matching](Matching.md) proves nonvanishing for the deep family with a weaker upper bound, without AP63. For the sharper conclusions here we use the actual period formulas of [AP65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md), with AP63 and its [AP67 audit](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/40-ap63-audit.md), the ordinary-point computation AP43 and AP49 below, and the absolute comparison inputs of [A172](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A33-absolute-period-kernel.md) and [CB69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/44-sharp-absolute-local-lattice.md). These are upstream inputs, not independently formalized theorems here.

Use the [Round 22](../022/Result.md) sign convention and [General](General.md). In the valuation-zero image lattice L write H=X−rZ for the marked direction with ord₅ r=d, S=ord_L H, and b for the order of Z modulo the saturation of H. In particular Z is the *even* vector, up to orientation, and differs from z by a unit in the marked quotient. For d≥5 General gives t₅=max(m,b), including unmatched Kummer divisibilities c<a. In its proof the reference W=Z−(31/21)η isolates a primitive direction after division by 5^m. A second primitive direction comes from Z in the quotient by H. Independence follows by the valuation if m=a and the principal logarithm if m<a. The saturated two-column calculation is essential because the pure and mixed orders need not agree.

### Saving the last digit for 5 dividing d

Assume a≥1. By [Bottom](../022/Bottom.md) the actual constant part C₀ of Z is primitive in L. It is supported on the last Hodge coordinate. Moreover its scalar in that frame has order exactly four. Indeed the original unmultiplied AP42a constant has scalar order five by [AP43 (43.1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) and [AP49a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/26-fixed-cyclotomic-constants.md). The alternating half sum at precision five is 2 modulo five. In our even vector the scalar is multiplied by 24+252/5=372/5 of order −1. This distinguishes the order in the parameter frame from divisibility in cohomology.

In A172 take p=5, degree four, D=2d. Since a≥1 and 4<5 all the Taylor allowances vanish. K₅(5)=1. Thus the following individual Hodge-axis multiples are in L, in increasing grade:

    5², 5³, 5⁴, 5⁵, 5⁶.

But C₀ itself supplies 5⁴ on the last axis up to a unit. Consequently the entire cube 5⁵ℤ₅⁵ belongs to L. No equality with a diagonal lattice in degree four is claimed. AP65 gives order d on each coordinate of X and 2d on each analytic coordinate of Z by strict leading terms (see [Bound](Bound.md)). Hence S≥d−5. The analytic tail lies in 5^(2d−5)L, and Z has order zero.

For b>0 subtract a unit multiple of the primitive H/5^S from Z to obtain a vector in 5^b L. This is possible by the definition of the image lattice. Contract twice in the top direction to degree two. As detailed in [Bound](Bound.md), the last retained coordinate has multiplier 2 and the contracted integral lattice has last coordinate in 5³ℤ₅ by CB69 at degree two. Its order on the difference is exactly d−S because Z has order 2d in this coordinate and S≥0. Thus b≤d−S−3≤2. The same inequality b≤2 is immediate when b=0. This proves the improved bound, including d=5.

### Other depths

If 5 does not divide d, the projected valuation of η is a unit, so t₅=b. For d≥5 the estimate b≤5+ε of General suffices, with ε∈{0,1}. It also works at d=4. The same strict leading terms apply, the analytic tail has order at least 2d−6=2>ε, and the primitive-cancellation argument gives b≤ε+d−1 since S≥0. At depths one and two [Round 22](../022/Result.md) gives t₅=0.

At depth three contract to degree one. The integral third derivative in the top direction has nonzero coefficients 24,6 on the two surviving grades, both units. By AP65.3 the corresponding determinant on H,Z has order 3d=9. The actual degree-one zero-valuation lattice has determinant order three by [CB25](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/15-cyclotomic-boundary-integral-lattices.md) in that degree, where 5>1+2. Equivalently its successive Tate factors have orders one and two. Thus S+b≤9−3=6 by the exterior determinant identity (extend the primitive H direction to a basis). Here S≥0 by the integrality proved in Round 22. This argument uses a good-prime lattice only for the smaller coefficient. It also excludes zero local image in the earlier exceptional cases.

## Limits

This bound treats one matching prime and one weight. It does not control the product over other active primes, identify the supported Hodge comparison with both cup homotopies, or bound an independently metrized real realization. The [P0 assessment](../022/Result.md) remains open. The exact deep family resolves its immediate local question under the cited inputs.
