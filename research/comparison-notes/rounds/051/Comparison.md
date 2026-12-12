# Comparison with IR32 and scope of the Lean proof

The opening branch record ends at IR31. The closing record contains [IR32](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md). The baseline reduction and limiting exponents overlap. This round attributes those results to IR32. No independent review credit or priority claim is made.

## An alternative period input

At an algebraic regular shape t₀ where f(t₀) is algebraic, the identity for f′ in [Spacing](Spacing.md) shows that algebraicity of f′ would imply algebraicity of w and of g=f−w. Use [Schneider's result as stated by Waldschmidt, section 4, p. 20 of the PDF](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf). The period ω and corresponding quasi-period η for a nonsingular Weierstrass equation with algebraic invariants are linearly independent over the algebraic numbers.

Indeed take the algebraic curve y²=x(1−x)(1−t₀x). The out-and-back cycle over [0,1] has periods 4K and 4E on dx/y and (1−t₀x)dx/y. Under the substitution X=t₀ x−(1+t₀)/3, Y=2t₀ y, this is Weierstrass form with leading coefficient four and no quadratic term. The first differential is 2dX/Y. The second is twice (1−(1+t₀)/3−X)dX/Y. Their periods are thus 2ω and 2((1−(1+t₀)/3)ω+η), using the zeta derivative. The quotient E/K cannot be algebraic. This proves the required transcendence of f′, including at CM shapes. The leading coefficients in a local algebraic parameter are algebraic. In either case there is no cancellation at equal order.

## Direct degree calculation without permuting the gap coordinates

For this check keep the original t=L/H,z=U/H with H=L+R and the sole exceptional point at parameter infinity. As polynomials L,R,H are pairwise coprime with degrees at most d. By the same residue calculation as IR32, U L′R+(H−U)R′L=0. Indeed z dlog(L/R)+dlog R has no finite pole, and has at most a simple pole at infinity, also when t has a pole there since z/t is bounded. Thus it vanishes. This gives

    LR H′=(L−U)(L′R−LR′).

H cannot be constant by this identity. H divides UH′ by the finite pole rule. For any constant y it therefore divides (U−yH)H′. A constant interior shadow is impossible in this one-exception chart because every finite zero of L or R would require shadow zero or one, and L,R cannot both be constant.

At an interior target let a,b,c denote the orders of t−t₀,z−z₀,t−z, allowing c=0. The Wronskian has order at least a−1 there. Hence the nonzero polynomial (U−z₀H)H′/H has degree at most d−1 and order at least b+c+a−1. In the symmetric case we can use (2U−H)H′/H and count all conjugate roots. This recovers the baseline upper exponents. The strict bound in [Result](Result.md) uses additional information about the normalization.

[CurveContact.lean](../../formal/CurveContact.lean) checks the Wronskian identities, divisibility and degree inequalities on explicit inputs. The symmetric result counts the degree of a chosen polynomial factor. The shifted version takes both targets in the coefficient field and drops the nonnegative c. Siegel, the archimedean estimates, the passage to a rational parameter, the strictness argument and the arithmetic hypotheses remain written arguments.
