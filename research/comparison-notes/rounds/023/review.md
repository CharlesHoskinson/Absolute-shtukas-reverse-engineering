# Audit of the all-depth bound

**Verdict.** The stated bounds and exact family index in [Result](Result.md) follow under the named comparison hypotheses. In particular the last digit saved when 5 divides d is justified. The argument uses the absolute axis inclusions and the actual ordinary-point scalar together. It would not follow from the unrefined exponent-six cube alone.

## Scalar and axis check

In [AP43.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) the constant already includes the factor −1/(4·4!) on the modified moment. The depleted sum at precision five is (−1+3−2+4)/2=2 in the residue field by AP49a. Thus 4³ times that unit divided by 1−5⁻⁵ has valuation five. In Round 22's orientation the additional factor is 372/5, giving order four. Equivalently the combined multiplier on the modified moment is −31/40. The scalar order four is compatible with order zero in the actual cohomology lattice by [Bottom](../022/Bottom.md) for 5 dividing d. These orders refer to different coordinates.

In [A172](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A33-absolute-period-kernel.md) the degree is four, the valuation parameter is 2d, and each F_h(j) vanishes for h≥1 because 4<5. The rational intersection allowance is 1+ord₅(1!)=1. For 5 dividing d the axis exponents are therefore j+2 for j=0 through 4. The bottom scalar supplies the last axis already at exponent four, leaving maximum exponent five on the other axes. This really does give the whole exponent-five cube by addition. For 5 not dividing d the first four axes are only supplied at exponent six.

The AP65 leading terms dominate also at d=5, since 5 ord₅(n)<(n−1)d for n≥2. Thus S≥d−5 and the even analytic tail has order at least 2d−5. For b>0, Z is primitive, so elimination against H/5^S uses a unit. The grade-two multiplier after two contractions is 2, and the competing orders 2d and d−S are distinct. CB69's diagonal conclusion applies in degree two with 5>4 and 5 dividing 2d. It gives b+3≤d−S≤5. This does not invoke a degree-four diagonal equality.

## Saturation, small depths and index

In General's argument the residual primitive V has zero normalized logarithm modulo five since d−1−S−b≥2 in the cancellation case. At b=0 use V=Z directly. The same logarithm kills H/5^S modulo five. The primitive reference W/5^m has a unit valuation when a=m and a unit normalized logarithm otherwise, so the two surviving columns are independent modulo five even in the unmatched case. Their span is saturated. Its marked vector has content min(b,m) and the wedge with Z has order b+m. AP70 thus gives the maximum formula in the actual mixed lattice.

At d=3 the third derivative multiplies the retained monomials by 24 and 6. Substitution of H for X preserves the wedge. AP65.3 gives order nine since the weight factors are units, and the degree-one determinant has order three. Hence S+b≤6. At d=4 the tail has order at least two, exceeding the possible bottom order one. Unit valuation of η identifies the two quotient orders at both depths. Round 22 handles the first two depths.

Finally a₅≤0 uses the integral nonselected difference and the unit denominator, independent of depth. Localization yields a₅+t₅≥0. The integer 5^d divides one of A,B,C, hence 5^m≤d≤log(C)/log(5). Taking natural logarithms yields precisely the claimed maximum. For C=3·5^(5^s), the separate channel witnesses give a₅=0 and the logarithm of the index equals s log 5. The result controls this single boundary factor and does not yield an all-prime bound.
