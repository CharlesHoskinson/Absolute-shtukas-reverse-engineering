# Audit of the normal-order threshold

**Verdict.** I found no defect in [Result.md](Result.md) for the stated normal coordinate, integer j and prescribed lift with ∂t=0. The minimum is unchanged by combining the two extra requirements. At order one the formula recovers [AKS38 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md). At higher orders it measures the specified base change of the normal parameter. It does not give a scalar order of a higher extension class.

## Presentation and arbitrary torsion corrections

Let A denote the root DVR or its parameter power series ring. Over A[t]/(p^v t,t^(k+1)) the moving and constant families have the same rectangular monic basis. V is a unit by its equation. The constant part of 1−bV is a unit by the geometric sum with denominator 1−b^M a, and the t correction is nilpotent. Thus these formulas also cover the Laurent presentation of the truncated total chart. At j=0 the inverse identification t=f/a follows from a being a unit. At j>0 the old parameter maps to p^j t, which need not determine the new t. In particular ∂t=0 is a choice of extension and cannot be deduced by cancelling p^j in this ring.

A section extends uniquely to a map from the constant family fixing t. Its matrix is identity modulo t and is invertible by a finite geometric series. The inverse sends the moving roots to VR,WY in the constant family, giving precisely (2). Conversely the inverse of any such substitution restricts to a section. This handles arbitrary sections without first imposing a symmetry restriction.

For j<v the coefficient comparison MR₁=p^j modulo p^v forces j≥n and v>n. Any representative of R₁ is p^(j−n) times a unit because its uncertainty is divisible by p^(v−n). Thus BR₁ is r^(v+M(j−n)) times a unit. Since v>n the test for membership in p^n modulo p^v is exact, giving β+j−n≥n. No reducedness assumption on S/p is needed.

For an integral nilpotent input E in tS[t]/t^(k+1) whose coefficients have valuation at least n+1, the ith term in (1+E)^(1/M)−1 has valuation at least i−v_p(i!)≥1. With input valuation v≥n+1 the analogous bound is i(v−n)−v_p(i!)≥v−n. Applying the latter to the first ratio changes R only by coefficients of valuation at least v−n. Consequently the second numerator changes by at least β+v−n≥n+(v−j)≥n+1. The original second error also has valuation at least n+1. Both denominators have constant term one. This validates the second correction even though its precision can be smaller than v. The argument only needs existence of integral exact roots. It does **not** assert that every solution modulo p^v lifts with its prescribed residues unchanged. After inverting p, coefficient recursion with linear term M proves uniqueness even in a ring with zero divisors.

## Sharp coefficient bounds

For the first root the ith binomial coefficient has denominator valuation ni+v_p(i!) because each 1−dM is a unit. Legendre's formula gives the maximum of v_p(i!)/i at P, the largest p-power ≤k, since i≤P s_p(i). The maximum is (1−1/P)/(p−1). At k<p the degree-one tests suffice because all relevant factorials are units and every positive R coefficient has valuation at least j−n. At k≥p integrality of R forces the integer j−n≥1, giving that same uniform bound on its positive coefficients.

For the second root, the outer index l costs at worst l(β+j−2n)−v_p(l!). If the first failure is i, all smaller outer indices are integral coefficientwise. The index-i term at degree i contains only the product of i first coefficients and a binomial scalar, so it is a negative r-power times a unit. It cannot be cancelled by the integral terms since S is finite free over A. If the first root itself fails there is no need to test the second. These arguments prove both inequalities in the maximum and the cap at v. For all orders the limiting weak inequality suffices because the unique characteristic-zero truncations are compatible, and j≥v has a constant section.

## Symmetry and horizontality

The explicit substitutions are defined over the first-root algebra before introducing W. Indeed the coefficients obtained there over the fraction ring remain integral there if integral in S, by the free W basis with first vector 1. Thus the substitution and its inverse respect the group-scheme coaction W ↦ W⊗ξ, including in residue characteristic p. This uses no averaging or decomposition by geometric points.

For [AHE29 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md), fix the tangent scale so λ,ν are integral on the base under consideration. Work before quotienting by p^v t. With ∂t=0, ∂R₀=0, so ∂(VR₀)=λVR₀. In the rational truncation differentiation gives

    ∂(WY₀)=−(bλ/M) VR₀ (WY₀)/(1−bVR₀).

This is the image of the moving W derivative because bλ/M=ν. Both expressions are integral, so the equality descends by torsion-freeness and then reduction. The inverse intertwines the derivatives too. For j≥v the actual torsion quotient has the constant presentation and the same formulas directly. This concerns the stipulated horizontal action and second-root symmetry. There is no assertion for other lifts of the derivative, arbitrary first-root symmetry or the global supported products.

## Independent coefficient tests

I specialized a=V=1 and computed in the rational power basis r^M=p with exact fractions. For F=1−B(R−1) I computed Y by the recurrence from F Y′=F′Y/M, independently of the outer binomial expansion. Every tested prefix agreed with the threshold in six cases with (p,n,v,j) equal to (3,2,12,3), (3,2,12,4), (5,1,6,1), (5,1,6,2), (3,2,10,3), (3,2,13,3), through orders 10,10,5,5,9,9 respectively. For (3,2,12,3) the first eight Y coefficients have r-orders 3,6,0,3,6,0,3,6. The ninth has order −9. This tests equality at the first factorial breakpoint and failure at a later one. The checks are specializations only.
