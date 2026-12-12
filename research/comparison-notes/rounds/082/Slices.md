# First survival of any slice in the dyadic differential

Local extension of [Visibility](Visibility.md) to the [measured truncation](Comparison.md). For fixed k and lengths 0≤c<ℓ inside the same trace frame, set T=t_k(ℓ)−t_k(c). By nesting this is the normalized length of the quotient of the two trace images. Then

    T=0  iff  2^k ℓ≤e.

Even a nonzero proper slice is detected at precisely the first layer where the larger module is visible. This statement takes the quotient after mapping. For example it applies to the measured truncation when c=length(J∩p^h S) and c<ℓ. If c=ℓ, the measurement is always zero.

To prove it, use the recurrence for consecutive lengths a−1,a up to e. Their initial spaces are nested of codimension one. Write U⊂V for the spaces at a later step. The next spaces are nested and their dimension difference is bounded by

    dim F(V)−dim F(U) + dim(V∩ker F)−dim(U∩ker F) = dim V−dim U.

Indeed take the sum map from the two quotient contributions onto the next quotient, using the image of ρ on each kernel. Semilinearity over a perfect field preserves the dimension bound. Consequently the differences of the A_i are always zero or one.

Let i be minimal with 2^(i+1)a>e. For r<i both ordinary squares vanish. At i the larger space contains a vector of valuation e−2^i a and the smaller space has minimum valuation at least e−2^i(a−1), by the same divided-square induction. Their ordinary square images therefore differ by exactly one dimension. If k≤i the increment is zero. If k>i the normalized increment lies between 2^(−i−1) and 2^(−i) by the recurrence weights. In particular it lies in [a/(2e),2a/e]. Beyond e each increment is one by (A). Summing proves the assertion.

For 0≤c<ℓ≤e and b=floor(e/2^k), put r=min(ℓ,max(b,c)). The bounds read

    (ℓ(ℓ+1)−r(r+1))/(4e) ≤ T ≤ (ℓ(ℓ+1)−r(r+1))/e.

For larger ℓ apply the formula up to e and add the length lying above e. In particular if the original moving length satisfies ℓ≥δe and 2^k δ≥2, for 0<δ≤1, then every such quotient retains at least δ/8 of its length. For ℓ≤e at least half of the integers in (c,ℓ] are strictly above ℓ/2 and contribute at least δ/4 each. For ℓ>e apply this at e and use the unit increments above e.
