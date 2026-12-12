# Round 14. The cost of correcting the total Cartier section

[Brox AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) computes the cost for one monomial lift of the [AKS38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) coherent residue. We allow every integral base-linear section, including sections that vary on the unit-relative disk. This changes one entry of the first-derivative table. The saving disappears at jet order p. Allowing the W components to mix still reduces the rank of the leading defect.

## Exact first-order answer

Take odd p, M=p^n with n≥1, a root DVR with r^M=p, b=r^v with 0<v≤Mn, and a varying unit a. Impose W^M=1−bV and write f=V^M−a. Use the p-completed Laurent chart of AHE29 with V,W invertible. The total residue T has p^v f=0, the strict S has f=0 and T₁ further imposes f²=0 on T. The kernel of T→S is f times the exceptional ring E modulo p^v, with the f indicating the injection. The kernel of T₁→S is f times S/(p^v).

Scale the coefficient derivative by p^h with h a nonnegative integer. At the point let c=a'/a≠0, g=v_p(c), λ=p^h c/M and ν=b p^h c/M². The prescribed derivatives are ∂V=λV and ∂W=−νVW/(1−bV). Put

    τ=g+v/M−2n,     t=h+τ=v_p(ν).

One needs t≥0 since v/M≤n. A section is an arbitrary lift of the S basis, σ+fQ₀, and its free kernel coefficient derivatives contribute p^h fQ₁. The derivative of f is p^h c f and must be retained. This is the first jet evaluated at the given point.

**Criterion.** For both T and T₁ a commuting section exists exactly for t≥min(v,h). Thus if τ<0 the least h is ceil(v−τ), as for the monomial lift. If τ≥0 the least h is zero. The constructions can preserve 1.

Indeed the monomial defect in f coordinates is ν times an integral map by (29.1). For t≥v it vanishes. For t≥h set Q₀=0 and choose Q₁ to cancel it by dividing its integral representative by p^h. Otherwise t<min(v,h). Pass to T₁. All defect contributions are divisible by ν in kernel coordinates and we can divide there modulo r^(M(v−t)). The coefficient variation dies on further reduction modulo r, as does the extra weight p^h c/ν=M²/b. This division uses the free S/(p^v) presentation and does not cancel torsion in T.

On W-degree one the resulting connection is ℓ V∂_V−V with ℓ the residue of M/b. Its p-th power minus ℓ^(p−1) times itself is multiplication by −V^p, as proved in [the rank calculation](Rank.md). Hence an intertwining section would commute with V^M. It cannot commute with f, which kills S but sends any lift of 1 to the nonzero class f in k[V]/(f²), after removing the W symbol. Restriction and projection onto W-degree one are valid even for mixed sections. See the [independent point review](point-review.md).

## The original unit-relative family

The columns below are the root, power endpoint and other endpoint of AHE29 in that order, with row one at p=5. The contacts are 1,5,2 and the derivative valuations are 0,1,0.

| M | Monomial h | All sections at order 1 | All sections at orders 1 to 4 | All sections from order 5 |
|---|---|---|---|---|
| 5 | 3,5,4 | 3,0,4 | 3,0,4 | 3,5,4 |
| 25 | 5,8,6 | 5,8,6 | 5,8,6 | 5,8,6 |

The first-order obstruction persists at every higher order. The monomial upper bounds hold on the unit-relative disk since the derivative valuations stay at least their point values by [AKS28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/90-relative-kummer-ks-and-finite-boundary.md). The exceptional entry follows from [the order-p calculation](Jet.md). At that endpoint, once the earlier terms vanish, the next reduced defect on W-degree one is exactly the canonical injection by f, independent of the starting section. See [the jet review](jet-review.md). Ordinary displacement changes the derivative valuation and the coefficient convention matters. Its first-order table is given separately in the point review.

## Rank and integral length

For t<min(v,h), the minimum leading rank over the residue field is M/p with arbitrary mixing and M−M/p for sections preserving W-degree. [Proof and construction](Rank.md) and [independent review](rank-review.md) cover both the full exceptional module and the square-zero quotient. Hence the integral defect image has root-DVR length at least

    (M/p) M(v−t).

Indeed the normalized matrix over the ring modulo r^(M(v−t)) has at least M/p independent columns modulo r, hence a unit minor of this size. Use the square-zero quotient for this lower bound. It applies equally to a full lift by projection.

There is a sharper exact length for sections preserving W-degree in a range covering every entry above except the power endpoint at M=5. Assume v/M≤1 and τ+n−1<0. For any integral h with t≥0 the minimum length is

    M Σ_{j=1}^{M−1} max(0,v−t−v_p(j)).

To prove this, work separately in degree j>0 with e=v_p(j)≤n−1. If t+e<v, divide the j-block defect by jν. The variation and f weight again disappear modulo r because t+e<h and v_p(M²/(jb))>0. The derivative of V now contributes ℓ=the residue of M/(jb), integral by v/M≤1. The reduced operator ℓV∂_V−V gives the same contradiction as above, also for ℓ any nonzero prime-field scalar by factoring out ℓ and applying the shifted monomial argument. Hence each such block contributes at least M(v−t−e) by the unit minor argument. Directness lets us add. For the matching upper bound, the sum in (29.1) equals

    b^(M−i−1) (1−bV)^(−1)    modulo b^M

by the truncated geometric series. Thus every monomial defect in that block is a scalar multiple of the i=M−1 defect. Its factor after removing jν is a unit, giving exactly the displayed length. The j=0 block is zero. No sharp total length for mixed sections is claimed.

## Verification and limits

[check.py](check.py) verifies 672 full Laurent correction blocks, 456 reduced jet recurrences and the first-order tables by exact arithmetic. [Output source](check.py). The [Lean file](../../formal/CartierJet.lean) proves the ladder identity, preservation of iterates and curvature by intertwining maps, a conditional contradiction and a scalar threshold. The geometric inputs, rank optimization and integral length are written arguments outside Lean. The integral length refinement was added after the three reviews.

This concerns ordinary coherent sections for a specified derivative. Neither the necessary algebraic lift nor the simultaneous supported cup homotopies on the two marked targets have been constructed. No real Hodge estimate or global degree inequality follows from this length alone.
