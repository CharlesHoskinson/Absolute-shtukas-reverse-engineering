# Where Frobenius lifting and nonzero variation part company

[Shimada, Theorem 3.3, PDF page 5](https://arxiv.org/abs/2608.21772) (rendered evidence) gives an exact criterion for his class on flat schemes over the integers localized at p. It vanishes precisely when the special-fiber Frobenius admits a lift modulo p². This concerns a specific obstruction class. It does not identify the particular operation contemplated in [Scholze's discussion](https://mathoverflow.net/a/519575).

## A pair of tests and a higher-order calculation

The torus used in our experiments has lifts q ↦ q^p over the integers. Its class therefore vanishes even though its ordinary normal derivative and the logarithmic jet of [a]/[c] are nonzero. Conflating these two operations would incorrectly certify a nonzero arithmetic class.

Fix a prime p and r ≥ 1. Use the affine node with coordinate ring

    A = Z_(p)[x,y] / (xy − p^r).

This ring is free over Z_(p) on 1, the positive powers of x, and the positive powers of y. Reduction of mixed monomials gives spanning. Substitution of y=p^r/x in the Laurent polynomial ring over Q gives independence. In particular the scheme is flat, as required by the theorem.

**Exact threshold for an ordinary ring lift on this chart.** The absolute Frobenius of the special fiber lifts to an endomorphism of A/p^n exactly for 1 ≤ n ≤ r.

For n ≤ r take the two p-th powers, fixing coefficients. The relation is xy=0 at this precision. For the converse it suffices to exclude n=r+1, since every unital endomorphism preserves the ideals of powers of p. Suppose the images are X,Y with X≡x^p and Y≡y^p modulo p.

Set x=0. In (Z/p^r)[y], XY=0 and Y is regular since its reduction y^p is regular. Indeed the first nonzero p-adic layer of a putative annihilator would be killed by y^p over the field. Thus X belongs to the ideal (x) in A/p^(r+1), since quotienting by x already kills p^r. Interchanging the variables gives Y in (y). Write X=xU, Y=yV. The relation forces p^r(UV−1)=0 and freeness implies UV=1 modulo p. But on the x-axis modulo p, cancellation in F_p[x] yields U(x,0)=x^(p−1). At the origin U vanishes, contradicting UV=1. This excludes even arbitrary corrections to the two images.

Consequently the class detected by Shimada's theorem is nonzero for r=1 and zero for every r≥2, although the obstruction reappears at precision r+1. Compare [Brox AKS4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/83-arithmetic-base-pointed-fw-cotangent.md) for the related fixed logarithmic base chart. The argument above treats an ordinary two-variable node and does not assume a logarithmic lift.

## A design constraint

This suggests using Frobenius **comparisons on coefficients** or between different charts, while retaining a separate obstruction to an endomorphism of the fixed chart. On the special fiber the obstruction here is local. It supplies no lower bound on a global real norm. The next question is whether the level-r obstruction maps to a marked line with reduced support without an index growing like p^(r−1). A test must specify its lattice and its norm before computing the map.
