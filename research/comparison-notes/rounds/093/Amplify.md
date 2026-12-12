# Raising the full-support obstruction to one third

Local deduction pending review. For c=1/3 there is a real reciprocal quadratic family on which ordinary maps satisfy

    L ≥ c h + ½ log(ρ) − O(1),       L ≥ c h − ½ log B₋ − O(1).

Here ρ is the IR64 primitive weight fraction and B₋ the marked-or-ramified part of the level in [Sparse](Sparse.md). These are simultaneous bounds. A sublinear upper cost requires both exponentially small density and exponentially large B₋. On the other hand, with no support requirement the cost can be made arbitrarily negative on each fixed point by taking high powers of the marked prime 2. The construction there has ρ=1/N at those levels, so it cannot prove the height inequality by IR64 extraction.

## Integer construction

Take any odd r≥3 and positive odd s. In the ring with t²=3(1+3s²), expand

    (3s+t)^r = 3^((r−1)/2) (V + Wt).

These are integer polynomials. Each even term t^(2j) contributes 3^(r−j) before division and each odd term contributes 3^(r−1−j). V has positive leading coefficient and degree r. Its parity is odd since t² is even. Taking norms gives V²+3=3(1+3s²)W². At r=3 the formula gives V=36s³+9s as in [round 92](../092/Barrier.md).

Set G=(V+1)/2, n=G³ and x=(√n+√(n+1))². Then

    4(n+1)=3(G+1)(1+3s²)W².

Consequently A=sf(G), C=sf(n+1) obey C≪ᵣ s^(r+2). As in round 92,

    rad(G)² max(1,C/A) ≤ max(G²,GC) ≪ᵣ s^(2r+2).

The shortest trace-dual length is at least a constant depending on r times s^(−r−1). Both sign generators satisfy the same bound. As h=(3r/2)log s+Oᵣ(1), applying [IR64 extraction via Separation](../091/Separation.md) and [Sparse (1)](Sparse.md) separately gives both displayed inequalities with c=(r−2)/(3r).

## The endpoint

Fix s=1 instead and let r run through odd positive integers. V grows without bound, since the constant-in-t term alone contributes 3^((r+1)/2). Now C≤12(G+1)≤24G. Thus λ₁≥1/(√3072 G), with an absolute constant, whereas h=(3/2)log G+O(1). This gives the stated endpoint. Equivalently the sequence starts at (V,W)=(3,1) and iterates (7V+24W,2V+7W), multiplication by (3+t)²/3. Its norm is constant.

There is also a direct ceiling for this mechanism on the family n=G³ **when G is squarefree**. The rational vector 1/r₀ belongs to Γ* for r₀=rad(2G) by the following computation. Γ*=Q/(r₀√Δ) as in round 92, and √Δ belongs to Q by ramification. Thus at level one L≤h−log G+O(1)=h/3+O(1) for such G. No infinitude assertion for squarefree sequence values is used.
