# Audit of the finite minor test

**Verdict.** [Minors](Minors.md) is correct with its stated restrictions. The correction to column one matters outside the closed resonance range. The finite test still works there. The separated case is a subrange of [A164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md), which only has to exclude 1 through k−1 for the doubled depth.

## Basis and precision

A164 has D=2d. Remove its row factors and divide the first column by p. This leaves exactly E(1)+p^(p−2)η₀^(p−1) E(1/p), with least correction order p−k−2. AP65's Γ_j divided by the row factor gives −d^(−j), so the signs and the factor 3·2^(k−1) in the two leading terms agree. The scalar C must undergo that same last-row division. The input requires an actual cyclotomic parameter to the prescribed precision, beyond knowledge of its order in the equal-depth case.

After scaling by p^d and p^w, with w=min(2d,M+ν), the two raw columns are integral and independent modulo p. At equal raw depths the second column is a combination of E(y) and E(∞) with nonzero analytic coefficient. Their independence together with E(x) is immediate from the first two rows and the last row. Applying S⁻¹ preserves this rank. Thus the minimum weighted wedge order relative to d+w is at most −3 from some pair. Perturbations modulo p^(2M−3) affect weighted minors only in orders at least (2M−3)−(2M−1)=−2. This proves strict separation even in the worst pair. For the moving vector the same uncertainty has relative order at least M−3, whereas the minimum is at most −1. Inverting the unit matrix needs no extra digits. The analytic remainders have relative orders ≥2d≥2M. An unknown C divisible by p^(2d+2M−3) can therefore be dropped. All these are precision claims about the scaled raw inputs, before applying the diagonal denominators.

## Resonances and saturation

The leading moving vector has order at most d−1. The perturbation rZ has order ≥d and drops out of the wedge exactly. The projected basis omitting the last raw coordinate has normalized first M−1 columns invertible modulo p. Column M after weighting lies in their span since p^M/p^i is integral for i≤M−1. Hence the projected order computes the quotient by the saturated bottom. In either size the uncorrected Lagrange coefficients give the asserted minima. At a collision with i≠1 the first coefficient has order r, so the perturbation from correcting that column has order at least r+1. For d≡1 the hypothesis p>2k+1 makes the correction order at least k, enough even at the limiting tie. This proves the formulas for s,s′ and g on the stated domain.

For g=1 both primitive X and the analytic part divided by p^T reduce into the bottom line, allowing zero for the latter. Indeed the last normalized basis column is generally not a raw bottom vector, but its weighted reduction spans that line because the last interpolation coefficient of E(∞) is a unit. Thus the analytic wedge gains the required extra digit even when ν=T−1. For g=0 the ordinary inequality is strict already. At separated equal depth the last-three projection argument works since the last coefficient of the moving column is a unit. The mixed order equals b by integral projection along η, whose valuation d is a unit.

## Check outside the closed range

Take k=6, p=11, d=1+11⁵ and t=11^d. The auxiliary principal unit is one. For matrix size n=7 or 6 write L_j for the Lagrange polynomials at nodes 1 through 1/n in reciprocal order. Set f_j=L_j(1/d), δ_j=11⁹ L_j(1/11). The corrected coefficients are

    f_j−δ_j f₁/(1+δ₁).

A exact rational check gave valuation lists (0,3,3,3,3,3,3) and (0,4,4,4,4,4). Indeed all δ_j have order 9−(n−1), while f_j for j>1 have order five. This gives s=d−4 and s′=d−2, hence g=2. The omitted region really can have a larger gap. For a primitive bottom the wedge order minus s is then two since the analytic order T is larger. The primitive case holds here by AP48b since (2⁶−1)B₄=−63/30 is an 11-unit and the weight scalars are units. This local check makes no global realization claim.
