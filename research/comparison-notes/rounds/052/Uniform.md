# Moving curves on a compact shape interval

**Local analytic deduction, pending review.** Let I be a closed interval inside (0,1), n≥1, N=(n+1)² and

    m=N−1+nN+N(N−1)/2.

Allow any nonzero real polynomial P(t,z) of total degree at most n, changing even with the height bound. For 0<δ≤1, all shapes in I admitting any z with P(t,z)=0 and physical size |z−f(t)|/w(t)≤δ lie in O_{I,n}(1) intervals of length O_{I,n}(δ^(1/m)). The constants are independent of the coefficients. In particular there are at most

    O_{I,n}(1 + X² δ^(1/m))

distinct primitive shapes up to height X for that polynomial, by rational spacing. This weak exponent does not improve the general [grid count](../039/Result.md) at the square root threshold. It does give a uniform bounded count at δ=X^(−2m) even as the relation changes. No uniform last exception follows.

## A finite bound on analytic vanishing orders

Write Δ=2t(1−t)d/dt. By the [two Riccati identities](../051/Spacing.md) for y=g,h, Δy=t−2ty+y². Locally lift each to y=u/v with Δv=−u and Δu=tv−2tu, taking v initially 1. Use subscripts 1 and 2 for the two solutions. The N entries

    Y_{ij}=u₁^i v₁^(n−i) u₂^j v₂^(n−j),  0≤i,j≤n

satisfy ΔY=M(t)Y with matrix entries of degree at most one by the product rule. More explicitly a single index i contributes i·t times index i−1, −2i·t times index i and −(n−i) times index i+1. Now (v₁v₂)^n P(t,f(t))=p₀(t)Y for a polynomial row of degree at most n by expanding f=(g+h)/2. This germ is nonzero by the logarithmic cusp argument in Round 51, which works over real coefficients as well.

Form p_{i+1}=Δp_i+p_i M, of degree at most n+i+1. Let r be the first dependent index over the rational function field, so 1≤r≤N. Write R for the matrix of the first r rows starting at zero. At an arbitrary interior t₀ choose an invertible local analytic fundamental matrix Φ of ΔΦ=MΦ with first column Y, possible since Y(t₀) is nonzero. The matrix RΦ consists of the first r iterates under Δ of the scalar outputs p₀Φ.

All nonzero maximal minors of RΦ are constant multiples of each other. Indeed the first dependence gives Δ(RΦ)=A(RΦ) for a rational companion matrix A. Each minor solves ΔW=tr(A)W away from the poles, so proportionality extends across the poles by analyticity. The minimum vanishing order of the maximal minors is unchanged by the invertible analytic column transformation Φ, by expanding minors in both directions. Thus every nonzero maximal minor of RΦ has order at most rn+r(r−1)/2, the degree bound for a nonzero minor of R.

Choose a nonzero minor including the first column, possible since that column is a nonzero germ and the matrix has rank r over meromorphic germs. If P(t,f(t)) has order h, that column vanishes to order at least h−r+1. Hence h≤r−1+rn+r(r−1)/2≤m. This reasoning permits a pole of the companion system at the very point being tested.

## From vanishing order to a uniform cover

Normalize the coefficient vector to maximum norm one. On the compact product of this sphere with I the maximum of the absolute derivatives of P(t,f(t)) of orders zero through m has a positive minimum. Derivatives through order m+1 are uniformly bounded. Partition I into a fixed number of sufficiently short intervals. On each, some one derivative of order k≤m stays bounded away from zero throughout, by choosing it at the left endpoint.

A candidate shape satisfies |P(t,f(t))|≤C_n δ by the mean value theorem in z since w≤1 and |z|≤2. For small δ an interval with k=0 contributes nothing. For k>0 the two level equations at ±C_n δ have at most k roots each by Rolle. Each component between them where the bound holds has length O(δ^(1/k)), by taking the kth finite difference at k+1 equally spaced points across it and using the lower bound on the kth derivative. Isolated points cost only a bounded number of extra intervals. Enlarging constants covers larger δ. Finally distinct reduced L/H of height at most X differ by at least X^(−2). The counting conclusion concerns one common polynomial per height range, not a different relation chosen for each individual point.
