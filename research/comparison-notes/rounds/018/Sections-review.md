# Internal audit of the scaled square at 5

**Verdict.** The six rows in [Sections.md](Sections.md) and the exceptional horizontal threshold are correct for the stated family with Dt=0. The constructions are second-root equivariant, and the obstructions allow arbitrary sections. There is also an exact criterion below for the stronger requirement of lifting the identity section.

## Upstream and scope

[AP181 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md) uses the ambient total equation b^M f=5^v f with f=V^M−a and retains W^M=1−bV. At j=0, f=at and the square gives 5^(2v)t²=0. At j>0, f=a5^j t and pulling back that square literally gives 5^(2v+2j)t²=0. The audited table uses the [chosen scaled square](../017/Ambient.md), removing the transition factor before squaring. It should not be cited for a literal ambient pullback, the unmodified total residue, or the supported comparison maps.

[AHE29 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) gives the p=5 row-one contacts in source, power, second order as v=(1,5,2), g=(0,1,0). In that order its tangent exponents are (2,0,2) for M=5 and (4,3,4) for M=25. These are the prescribed unit-relative scales. Its monomial section cost and the square-zero algebra extension cost of [AKS38 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) concern different problems. The table in Sections.md measures the scaling level j of a multiplicative section in the thicker family at fixed tangent scale.

## Algebraic thresholds

The first coefficient of the normal parameter is torsion-free. As the inverse substitution reduces to the identity, it always has ratios R,Y with constant terms one, regardless of root mixing. Comparing the two first coefficients gives R₁=5^(j−n) and Y₁=−B5^(j−2n), where B=bV/(1−bV). Their orders give the stated J. In degrees ≥2 the precision is 5^(2v). The canonical binomial solution provides the upper bounds in [Round 16](../016/Result.md) before imposing this precision. In increasing v order 1,2,5, its levels in the three k ranges are (2,2,3), (2,2,2), (1,2,2) for M=5 and (4,5,5), (4,5,5), (4,4,5) for M=25. Only the first M=25 row admits an improvement. For v=5 the first-tower projection excludes the lower levels when needed.

* For M=25,v=2,j=4 all positive R coefficients through order five lie in 25 by induction using precision 5⁴. The fifth power term in the second equation has order 1+10/25, strictly below every other contribution of order at least two. This detects an obstruction even without a domain assumption since its scalar factor multiplies a unit in the free strict rectangle.
* For M=5,v=1,j=2 the induction forces all positive R coefficients into 5. Then Y^5=1 modulo 5, so the t^25 coefficient implies Y₅^5=0 there. Degrees two through four successively force Y_i into r by using precision 5r and dividing the coefficient relation by 5 before reduction. Thus 5Y₅≡−Y₁^5 modulo 5r forces a unit residue for Y₅, impossible. This proof does not assume the ring modulo 5 is reduced.
* For M=25,v=1,j=4 the explicit Y=1−Bt and R=1+(1−Y^25)/B are polynomials even without inverting B. The numerator of the quotient has a factor B termwise. The second equation holds exactly. In the first, the linear coefficient is exactly 625. All higher terms vanish modulo 25 by the given binomial estimates. This works compatibly through every finite k.

## Exceptional derivative

Write μ=5^h c/M². In the inverse substitution the moving logarithmic derivative of W is −μBR/Y^25 and the constant one is −μB. Using BR=1+B−Y^25 gives

    DY=μ(1+B)(Y−Y^(−24)).

No division by a torsion element is needed. At h=4, μ is a unit, and λ=25μ. The W-degree-zero part of DY₅ vanishes modulo 25 since both the base derivative and iλ vanish at that precision. Other W degrees remain separate even for a mixed section. The degree-five right side projects to μ(1+B) binom(28,5)(−B)^5, with exact r-order 30 below 50. The linear and lower nonlinear coefficients before degree five are multiples of 25. The same contradiction works on a moving first jet when the algebra equations hold as jet equations.

For the explicit candidate one can avoid infinite series by multiplying the Y equation by Y^24. Dividing the resulting formal polynomial identity by its common factor μ(1+B) before reduction gives the defect polynomial

    −25 X(1−X)^24 − ((1−X)^25−1),       X=Bt.

Its linear coefficient is zero. For degrees 2 through 24 its coefficients are multiples of 5, and X^25 is divisible by 5. Thus μ divisible by 5 suffices in all degrees at least two. The R derivative also vanishes since R₁ is constant and DB=25μB(1+B). This independently confirms the claimed horizontal upper bound. At h=4 the canonical j=5 solution works instead.

## Stronger reduction requirement

For j≥v the first tower is constant. A section projecting to its identity exists at every order k≥1 **exactly when j≥v+J**, where J=ceil(max(n,2n−β)). This holds also with horizontality and second-root equivariance under the prescribed integral derivative.

Indeed the inverse substitution must then be the identity modulo 5^v t. Its forced first coefficients both have order at least v, giving j≥v+J. Conversely take the canonical binomial roots at that level. Every positive R coefficient has order at least j−n≥v by the factorial bound v₅(i!)≤i−1. For Y the outer index l contributes order at least l(β+j−2n)−v₅(l!)≥v. Thus both substitutions reduce to the identity, with the canonical derivative and symmetry properties of Round 16. In particular for M=25,v=1 the threshold for lifting the identity is 5 even at orders below five and regardless of extra tangent scaling.

I checked the exceptional R power by exact convolution, separating outer index l and degree in Bt. The minimum termwise r-order above normal degree one was 74. The finite Y defect polynomial had minimum r-orders 52, 30 and 25 over degrees 2–4, 5 and 6–25 respectively before multiplying by μ(1+B). These checks complement the unrestricted-section obstruction.
