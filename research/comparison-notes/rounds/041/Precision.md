# Comparing synchronized and unrestricted finite images

**Local conditional deduction.** On [IR18](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/9aa2d71736ddc84353f0d055f62663e39c1365e1/research/independent/20-precision-boundary.md) and [Round 40](../040/Result.md), the normalized simultaneous image on U_n for n≥6 in the triangular coordinates η,X,R of IR18 is exactly

    4 A_n × 32 A_n × 2^(n−2) A_n,     A_n=ℤ/2ⁿ.

Here U_n consists of the classes of F_n with integral lifts locally at every place. In contrast IR18 uses all of F_n. Both take marks at two. The distinction persists arbitrarily far up the tower.

Indeed integral global classes already supply the first two factors independently with zero third coordinate by IR17. Round 40 gives the residual evaluation family R exact order four, with R(g)/4 odd on the extra class g at level four. Inclusion from level four to n produces a generator of the last factor. Its first two components can be eliminated by integral classes, since η(g) is divisible by four and X(g) by eight as H′ and η agree through eight on U₃.

For the upper bound, at each n≥5 the residual image of U_n consists of integral reductions by [Round 27](../027/Result.md). Subtract one and descend by coefficient inclusion. Repeating reduces every class to an integral reduction plus an inclusion from U₄. The same divisibilities on η,X apply on all of U₄, proving the claim. The order of the family R bounds its image at every level.

For n≥9 the unrestricted image modulo the synchronized image is cyclic of order 2^(1+ε) using IR18's bit ε. Projection to R identifies this quotient with the quotient of normalized two-zero images. In fact X=H′−(1+2a)η, and R=Z′ when both first marks vanish. Thus a representative of a generator must fail integral lifting somewhere locally. No particular place is identified. This comparison gives the order of IR18's boundary torsion as the index between finite images on the pinned hypotheses. It does not determine ε or identify that torsion canonically with the quotient.
