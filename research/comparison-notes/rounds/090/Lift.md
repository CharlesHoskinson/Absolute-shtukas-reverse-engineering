# Exact homogeneous comparison in the quadratic family

Local deduction on [IR65 §9](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/472f66f882c7c008995bcf94acb0e31ea934090a/research/independent/67-qwitt-planes.md), pending review. This concerns a different source from the [ordinary scalar-extension test](Quadratic.md). Denote the homogeneous weight by a, so the conductor m has tensor exponent k=aN/m. Keep the reduced mark Γ=2O_F and the sup metric of that test. For the pure comparison at conductor m=N, its infimum satisfies

    β(N) ≤ L_N − (a h − δ − R) ≤ Σ_{p|N} log max_{1≤i<p}|1−ζ_p^i|.

In particular at any dyadic level N=2^j with j≥1 this excess is exactly log 2, and at N=1 it is zero. The same exact formula holds with the sum of the two individual excesses at levels supported on {2,3}, since β(3)=½ log 3. Here β(N)=Σ_{p|N} log(p)/(p−1).

## An explicit balanced map

Write t=u+√(u²+1). It is a unit, x=t² and its other conjugate is −1/t. At the integral point [x:1] the second coordinate section e generates the unmodified O(1) lattice, with norms t^(−2) and 1. Hence t e is an integral generator with both norms exp(−h). This equality uses the specified metric and is why no unit approximation error occurs.

On the primitive top only send (t e)^a to

    (1/(2√D)) ∏_{p|N}(1−ζ_p)

and extend by multiplication over the cyclotomic algebra. The other conductors map to zero. The first factor generates Γ*, and the product generates N O_N^* for the cyclotomic codifferent. The pure-top integrality test of IR65 §9 therefore gives an integral map. The two Parseval factors cancel in its archimedean operator norm. The field factor has absolute value exp(−δ−R) at both embeddings and the root factors have the indicated maxima simultaneously by the Chinese remainder theorem. This proves the upper bound with the actual finite norms, which are at most one. The lower bound is IR65 (16).

## What varying the level can do

Even without a support condition, every nonzero rational-order-linear comparison at any (N,a) has signed cost at least h−δ−R by IR65 (15), since h>0. The displayed level-one map at a=1 attains this. If the signed cost is at most o(h) along the family then eventually a=1 and only m=N occurs, since h−δ−R≥−log 2. Thus along any prescribed sequence of dyadic levels the existence of such maps is again equivalent to log b_n=o(n) in [Orders](Orders.md). The same holds when the levels can be chosen freely.

There is no contradiction with the diagonal obstruction in Quadratic. Here one takes the rational operator norm between two restriction-of-scalars spaces. The ordinary test maps an F-line into the scalar extension of a rational lattice. Projecting the first source onto one geometric embedding requires a separate integral comparison. At N=1 the diagonal intersection on the target side loses the entire different, exactly as computed in Pairs. Neither construction proves that the square contribution is small.
