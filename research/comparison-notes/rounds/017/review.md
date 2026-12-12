# Internal audit of scalar reduction

**Verdict.** The equivalence in [Result.md](Result.md) holds with the stated hypotheses, including the extra bounds on h and λ when β<n. Necessity permits arbitrary algebra sections over the base. No assumption on their W-degree or equivariance is required. The restriction that Dt be scalar is essential to the argument about the inverse isomorphism.

## Which equations are differential?

A section extends from S to the constant family by fixing t. The extension is invertible because it is the identity modulo the nilpotent ideal (t) in the two rectangular bases. It intertwines the derivatives on the generators from S by hypothesis and on t because d(z,t) uses only fixed coefficients and t. Thus the inverse is differential too. In the constant family write the moving generators as VR,WY. The prescribed W derivative gives

    DY/Y = ν V/(1−bV) − ν VR/(1−bVR) = G(R).

The V equation gives DR=0. These identities hold modulo p^v in positive t degrees. When lifting the calculation, use the torsion-free **constant** family modulo t^(k+1). No differential lift of the moving family with unmodified V derivative is needed there, since p^j d can be nonzero before reduction.

For the canonical substitution R=R₀(u), Y=Y₀(u), differentiation of R^M=1+p^j u gives DR=p^(j−n)R Du/(1+p^j u). The identity for Y^M then gives

    DY/Y − G(R) = −b V DR / (M(1−bVR)).

This confirms both signs. All nonscalar factors are units. The required orders of Du are v−j+n and v−j+2n−β. Their maximum is at most v by [Round 16](../016/Result.md). Thus the criterion does not depend on the representative of d modulo p^v. The chain rule respects truncation because d belongs to (t). The canonical construction uses only V and base coefficients for both ratios, so second-root equivariance follows.

## Necessity with arbitrary corrections

Let m=v−j and A be the rectangular scalar coordinate of a lifted R with constant term one. Round 16 gives R−R₀(t) in p^(v−n)t, even for a correction mixing both generators. Projection to A commutes with D. Indeed W-degree is preserved, and at W-degree zero the variable part of D is diagonal on 1,V,…,V^(M−1). Consequently DA has order at least v. This projection is linear and need not be multiplicative.

Because v>j≥n, raising A/R₀(t) to the Mth power gains at least n valuation layers from initial precision v−n≥1. Hence u=(A^M−1)/p^j lies in t+p^m(t). The scalar equation yields

    Du=p^(n−j) A^(M−1) DA.

This proves the first bound without additional hypotheses on h or λ. If β<n the missing assertion is ord(DA)≥v+n−β. A reduction of the second equation followed by division by M inside a torsion module would fail to prove it.

In this range H(A−R₀) has order at least v. In the degree-at-most-k representative of A, its t derivative is p^(j−n) times a unit. For k<p this follows from the factorial units. For k≥p the Round 16 threshold forces j−n≥1 and the coefficient orders i(j−n)−v_p(i!) are at least j−n. The derivative of the correction has order ≥v−n>j−n. Since d lies in (t), changing the representative by t^(k+1) does not affect d∂_t A. From DA=HA+d∂_t A we obtain ord(d)≥v−j+n, in particular ≥n.

Let E be the normalized Mth root of Y^M(1−bV)/(1−bVR) in the torsion-free rational truncation. The ratio differs from one by p^v t and the binomial estimate gives E−1 in p^(v−n)t. Differentiating before reduction gives

    (V^(−1)−bR)(DY/Y−G(R)) = (V^(−1)−bR) DE/E − (b/M)DR.

The full DE has order at least v−n. Its W-degree-zero component has order at least v by the bounds on H, d and λ. No corresponding extra bound on the other W-degrees is needed. In the product with DE, replacing E^(−1) by one and R by R₀(t) costs terms of order at least 2(v−n). This is ≥v since v≥2n. In fact v≤2n would imply β<1 because p^n>2n for odd p, and then j≥2n−β forces the integer j≥2n, impossible. The remaining multiplier V^(−1)−bR₀(t) preserves W-degree and is integral, using V^(−1)=V^(M−1)/a. Its product with DE has zero scalar projection modulo p^v. The left side also vanishes at that precision. Thus (b/M) DA has order at least v, exactly as required. This accounts for the precision lost in the rational division without discarding mixed corrections.

## Two checks at the same scale

Take p=3, n=2, M=9, v=5, j=4, k=1, h=2, θ=∂_z and a=1+p²z. Then λ=p²/a, ν is integral, β=5/9, L=31/9 and m=1. The multiplicative threshold is met.

* For d=p³t the unmodified canonical choice u=t fails the second bound, since 3<40/9. The choice u=t exp(−p z) lies in t+p(t) by the factorial bound and has Du=0. Thus changing the section succeeds.
* For d=p³ z² t the first bound still holds with u=t. If u=t+p t F(z) satisfies the full criterion then division of Du by p³ and reduction modulo r gives F′=−z². In characteristic three the z² coefficient of a derivative is zero. Therefore no section works. This witnesses the need for the extra precision even when arbitrary sections are allowed.

These are direct algebraic tests on the stated disk model. They make no assertion about a prescribed global geometry or non-scalar rules for Dt.
