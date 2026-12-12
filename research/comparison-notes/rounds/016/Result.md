# Round 16. Simultaneous multiplicative and horizontal splitting at higher normal orders

## Which extension is being split?

Keep the root DVR O of [AKS38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) with odd p, M=p^n, n≥1, r^M=p and b=r^v, v a positive integer. Work over O or O[[z]] with a unit a and set

    S=O[V,W]/(V^M−a, W^M−1+bV)
    T(j,k)=O[t,V,W]/(t^(k+1), p^v t, V^M−a(1+p^j t), W^M−1+bV).

Here O in the display may also denote the parameter ring. Use k≥1 and j≥0 integral. These monic presentations make both roots units. For j=0 and t=f/a, f=V^M−a, this is exactly the total chart modulo f^(k+1). For j>0 it is base change along t_old↦p^j t. At k=1 this is the pushout of the square-zero extension by multiplication by p^j in the t coordinate. At larger k this is a specified normal coordinate scaling, not a scalar pushout of a square-zero class. Normal order k differs from the base variation order in [Round 15](../015/Boundary.md).

**Theorem.** Put β=v/M, and let P be the largest power of p at most k, including 1. Set ρ=(1−1/P)/(p−1). The least j for a base-algebra section of T(j,k)→S is

    min(v, ceil(max(n,2n−β)+ρ)).                                      (1)

The minimum is unchanged if one requires second-root μ_M equivariance and commutation with the tangent-scaled [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) derivative, extended by ∂t=0. This extension is compatible with ∂f=p^h c f and ∂a=p^h c a. The formula also gives the all-orders threshold with ρ replaced by 1/(p−1). No scaling of the original Frobenius endpoints is made.

## Reducing to characteristic-zero series

If j≥v the presentation already has V^M=a and the trivial section works. Assume j<v. Any section yields an isomorphism

    S[t]/(p^v t,t^(k+1)) → T(j,k)

by fixing t. Indeed in the monic bases this map is the identity modulo t and hence invertible. Conversely such an isomorphism inducing the identity modulo t gives a section by inversion. In the reverse direction write the images of V,W as V R,W Y, where R,Y have constant term one. The necessary and sufficient equations in the constant family are

    R^M=1+p^j t,     Y^M=1−B(R−1),     B=bV/(1−bV).                   (2)

The coefficients may involve both roots. At degree one the first equation forces j≥n and R₁=p^(j−n) modulo p^(v−n). Thus v>n and the second equation forces β+j−n≥n since B has exactly valuation β times a unit and j<v. These divisibilities are scalar tests in free modules, without any domain assumption on S.

Lift the positive coefficients of a solution arbitrarily to S. In S[t]/t^(k+1) the first power equation now has error in p^v t. Multiply R by the binomial Mth root of (1+p^j t)/R^M, which is one plus terms in p^(v−n)t. Indeed the input differs from one by p^v t times an integral series, and the degree-i binomial multiplier has valuation −ni−v_p(i!). The correction is integral since v−n≥1. Call the resulting exact root R₀.

The change in the second right side lies in valuation ≥β+v−n≥n+1 by j≤v−1 and the degree-one test. The lifted second equation already had error in p^v t. Therefore the identical correction procedure, now with input (1−B(R₀−1))/Y^M, produces an integral exact Y₀. By uniqueness over S[1/p] these must be the truncations

    R₀=(1+p^j t)^(1/M),       Y₀=(1−B(R₀−1))^(1/M).

This step precludes bypassing a binomial obstruction by choosing other torsion lifts. Conversely, integrality of these truncations suffices by reducing them in (2).

## Exact coefficient threshold

The coefficient at t^i of R₀ has valuation i(j−n)−v_p(i!), since all factors 1−aM in the binomial numerator are units. The maximum of v_p(i!)/i over 1≤i≤k equals ρ. Indeed the digit sum formula gives v_p(i!)=(i−s_p(i))/(p−1), and i≤P s_p(i), with equality at i=P. Thus j−n≥ρ is necessary and sufficient for R₀.

For k<p the factorials in both series are units and the two degree-one tests suffice. For k≥p assume R₀ integral, so j−n≥1. All positive coefficients of R₀ then have valuation ≥j−n, since v_p(i!)≤i−1. Put δ=β+j−2n≥0. The outer term of binomial index l in Y₀ has coefficients of valuation at least lδ−v_p(l!). Hence δ≥ρ suffices. If it fails, choose the first i with iδ<v_p(i!). At t^i every term of lower outer index is integral, while the term of index i uses only R₁ and has precisely negative valuation iδ−v_p(i!). Its leading factor is a unit times a scalar in S[1/p], so it cannot cancel. This proves (1). Passing through all normal orders uses the same compatible formal series, or the trivial section at j=v.

## Symmetry and derivative

The chosen R₀ and Y₀ use only V and base coefficients. Thus the isomorphism respects the coaction W↦W⊗ξ and supplies the second-root ratio Y₀ before adjoining W. In the torsion-free truncation over S the prescribed derivative has ∂V=λV, ∂W=−ν V W/(1−bV), λ=p^h c/M and ν=bλ/M, with integral λ,ν. Here c=a'/a and the base derivative is p^h times variation in z. The corresponding equations hold in the moving family. Over the rational truncation ∂R₀=0. Differentiating (W Y₀)^M=1−b V R₀ gives exactly the required W equation at the image. These are equalities of integral coefficients by torsion-freeness before reduction. The reduction and inverse therefore commute with the derivative. This proof uses the primitive integral formulas for the derivative, without dividing by M inside a torsion module.

The results concern ordinary coherent rings and the indicated normal deformation. They give neither a multiplicative section of the unscaled total residue nor the simultaneous comparison homotopies of the higher supported products.
