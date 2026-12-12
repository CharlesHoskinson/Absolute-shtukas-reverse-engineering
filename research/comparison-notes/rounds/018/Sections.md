# Section thresholds for the square of the total equation at 5

Use the [round 017 scaled square](../017/Ambient.md). The normal variable is horizontal, and the two root derivatives are the prescribed AHE29 lifts. This is the equation 5^(2v)t²=0 at every scaling level, distinct from the literal pullback of the original square. Write k≥1 for the normal truncation degree, t^(k+1)=0. With M=5^n, r^M=5, b=r^v and a a unit, the moving equation is V^M=a(1+5^j t), W^M=1−bV. The strict ring S sets t=0.

## Result

The entries are the least j for a base-algebra section. They also give the least j with horizontality at the unit-relative tangent scale, except for the marked entry. Use g=0 for v=1,2 and g=1 for v=5 as in AHE29, and h=h_tan. The same minima hold with second-root equivariance imposed.

| M | v | 1≤k<5 | 5≤k<25 | k≥25 |
|---|---|---:|---:|---:|
| 5 | 1 | 2 | 2 | 3 |
| 5 | 2 | 2 | 2 | 2 |
| 5 | 5 | 1 | 2 | 2 |
| 25 | 1 | 4 | 4* | 4* |
| 25 | 2 | 4 | 5 | 5 |
| 25 | 5 | 4 | 4 | 5 |

**Marked entries.** For M=25, v=1, g=0 and h=4, the horizontal minimum is 5 whenever k≥5. With h≥5 the algebra minimum 4 again suffices. The nonexistence argument applies even to a moving first-base-jet section, assuming the algebra equations hold throughout the input jet. The positive constructions work over the parameter disk when the prescribed coefficients have the indicated divisibility there.

## Common reductions

As in [round 016](../016/Result.md), a section gives an isomorphism from the constant family to the moving one by fixing t, since the map reduces to the identity modulo t and both families have the same rectangular basis. Write the inverse on moving roots as V R,W Y in the constant family. Put B=bV/(1−bV), β=v/M. Then

    R^M=1+5^j t,      Y^M=1−B(R−1),      R(0)=Y(0)=1.

The coefficient of t is torsion-free. Thus R₁=5^(j−n), Y₁=−B 5^(j−2n), and necessarily j≥J=ceil(max(n,2n−β)). Coefficients of degrees at least two have precision 5^(2v). Throughout, valuations of elements identified as a scalar times a unit are exact by freeness over the root DVR.

An upper bound without using torsion is j≥ceil(max(n,2n−β)+ρ), where ρ=(1−1/P)/4 and P is the largest power of 5 at most k. The integral binomial truncations of round 016 then solve both equations over the torsion-free family, commute with the derivative and respect equivariance. The bound follows by applying v₅(i!)≤iρ to both binomial expansions as in that proof. It gives every unmarked upper bound in the table. Where the bound exceeds J, only j=J needs exclusion or construction.

For (M,v)=(5,5) and (25,5), projection to the first tower already excludes j=J precisely where needed. Its threshold is the same binomial bound capped at v. This removes j=1 from order 5 onward in the first case and j=4 from order 25 onward in the second. The cases below cannot all be settled by that projection.

## Two low-precision exclusions

**M=25, v=2, j=4, k≥5.** Through degree five, all R_i with i≥1 are divisible by 25 modulo 5⁴. For degree one this is exact. Inductively in R^25, the nonlinear terms through degree five have at least two lower positive coefficients and vanish modulo 5⁴, leaving 25R_i=0. Now in degree five of Y^25 the outer index five contributes binom(25,5)Y₁^5 of valuation 1+10/25<2. All smaller positive indices have binomial coefficients divisible by 25. The target −BR₅ is also divisible by 25. This is impossible even after reduction to precision 25.

**M=5, v=1, j=2, k≥25.** Modulo 25 all R_i are divisible by 5. This follows by induction from R₁=5, since all nonlinear products of earlier coefficients are zero modulo 25. Thus Y^5=1 modulo 5. In the characteristic-five ring S/5 this forces Y₅^5=0 by reading degree 25. But degree five of Y^5 modulo 5r gives

    5Y₅ + Y₁^5 = 0  modulo 5r.

Indeed −BR₅ is in 5r, and the outer indices two through four have coefficients divisible by 5 and products in that degree containing either Y₁ or potentially Y₂Y₃. To justify the latter term, degrees two through four give Y_i in r inductively: the right side lies in 5r and every nonlinear product uses earlier coefficients in r. Here Y₁=−B is r times a unit. Since r^5=5, the degree-five identity forces Y₅ to be a unit modulo r. This contradicts Y₅^5=0 modulo 5. Freeness justifies removing the scalar 5 before reducing modulo r.

## M=25, v=1 admits a noncanonical algebra section at all orders

At j=4 the positive coefficients beyond degree one have precision 25, exactly M. Take

    Y=1−Bt,       R=1+[1−(1−Bt)^25]/B.

The quotient denotes its polynomial expansion, so it requires no inversion of B. It gives R₁=25 and the second equation exactly. In r-order the coefficient R_i for 1≤i≤25 has order 25v₅(binom(25,i))+i−1, at least 24. In R^25 every positive term of outer index l has order at least 25v₅(binom(25,l))+24l≥50. The coefficient of t is exactly 625. Hence the first equation holds in the square tower, even for the compatible infinite sequence of truncations. This disproves using the torsion-free binomial criterion as a necessary condition in this row.

## The horizontal obstruction at the same level

Keep M=25,v=1,j=4 and write μ=5^h c/M², λ=Mμ, ν=bμ. The actual g=0 tangent scale h=4 makes μ a unit. Horizontality of the inverse isomorphism requires

    ∂R=0,     ∂Y = μ(1+B)(Y−Y^(−24)).

Indeed ∂W/W=−μB and the moving logarithmic derivative is −μBR/Y^25 by the second algebra equation. Their difference, multiplied by Y, gives the displayed formula. This elimination does not cancel B in a torsion module.

In degree five the left side has zero W-degree-zero component modulo 25. On this component ∂ acts on rectangular coefficients by 5^h∂_z and on V^i by iλ. Both vanish modulo 25. No other W degree enters, regardless of whether the section respects the symmetry. The same argument works for moving coefficients at a first jet.

In the expression Y−Y^(−24), the linear coefficient in Y−1 is 25, and the coefficients at powers two through four are divisible by 25. The fifth coefficient is binom(28,5) of valuation one. Consequently the entire degree-five right side reduces to

    μ(1+B) binom(28,5) (−B)^5  modulo 25.

This has W-degree zero and r-order 30<50, a contradiction. Only the forced value Y₁=−B was used. The proof applies whenever μ is a unit and h≥2.

If μ is divisible by 5, the explicit algebra solution above is horizontal. In degrees at least two its ∂R vanishes modulo 25 since ∂B=λB(1+B), and R₁ is constant. For Y=1−Bt the degree-one derivative identity holds exactly. In degrees 2≤i<25 the factor binom(23+i,i) is divisible by 5, since (1−X)^(−24)=(1−X)/(1−X^25) modulo 5. For i≥25, B^i is divisible by 5. Thus μ times every such coefficient vanishes modulo 25. At h=4 the canonical torsion-free construction at j=5 supplies the matching horizontal upper bound.

## Reduction and scope

All constructed isomorphisms and their inverses project to the first tower by imposing 5^v t=0. The imposed derivative ∂t=0 is the ambient one. When j≥v the first family is already constant but a section induced from the square need not reduce to its identity section. In the exceptional (25,1,4) case the forced inverse coefficient Y₁=−B survives modulo 5. In particular lifting the identity section is stronger than asking whether some section lifts. The paper argument above does not select a derivative on a differently scaled ideal or construct a supported comparison.

A integer check computed the torsion-free sufficient levels at k=1,5,25,125 for the six rows, the minimum r-order 24 among positive coefficients of the exceptional R, and the order 30 of the forced degree-five differential term. The exclusions and all-orders construction use the displayed exact arguments.
