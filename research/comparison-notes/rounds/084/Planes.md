# Several simultaneous contacts in projective space

Extension of the [moment argument](Moment.md) pending review. Let r≥1. Take n≥r+1 fixed rational hyperplanes in P^r in linear general position and omit the primes dividing any maximal minor of primitive equations. For a point outside the union take primitive local coordinates. At each retained finite place v let b_v be the number of equations whose positive contact orders are nonzero modulo the residue characteristic p. It is at most r. For the full log cotangent lattice this detects precisely whether the [IR58 functional](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md) is nonzero, since the contacting equations are independent coordinates on the good chart.

Define

    λ_b = 1 − binom(n−b,r+1)/binom(n,r+1),
    J(P) = Σ_v λ_{b_v} c_p log Nv / d.

For d=[F:Q] and absolute projective height h,

    Σ_{P∈P^r(F) off the union, h≤H} exp(−d J(P)) ≤ exp(C d (1+H)^(r/(r+1))).

The constant depends only on the arrangement and omissions. In particular J≤λ_r R₁ for the whole point-field residue charge, and likewise J≤λ_r Z for the minimum trace degree wherever the full log evaluation in [Bridge](../083/Bridge.md) is defined. This counts a place only once when there are several contacts. The exact λ_b can substantially improve the bound for strata with few simultaneous active branches.

## Proof

A uniformly chosen basis of r+1 equations hits at least one of the b_v active equations with probability λ_{b_v}. Consequently some basis has total weighted union cost at most d J. Sum over the finitely many bases. Each gives a projective automorphism and coordinates of height at most T=H+O(1) with T≥1. Record the r ratios to the last coordinate. Their finite divisor vectors determine at each place all r+1 nonnegative coordinate orders a_i after subtracting the minimum. At retained places these are the selected contact orders by invertibility modulo v. Even at omitted places these normalized orders are well-defined for the new coordinates. Their total weighted sum Σ_v Σ_i a_i log Nv is at most (r+1)dT by the product formula on each coordinate. With all finite divisors fixed the r ratios give at most exp(O_r(d log(2T))) choices by the unit bound in Moment.

Insert the damping factor q^(−t Σ_i a_i) at each place, paying exp(t(r+1)dT) for 0<t≤1/4. Choose an index at which the minimum is zero. Count the zero vector once and overcount every nonzero vector by summing over possible such indices. The all-multiples-of-p vectors cost nothing, while those with any active entry pay c_p log q. The local factor at a retained prime is bounded by

    1 + (r+1) [ (1−q^(−tp))^(−r)−1 + q^(−c_p) ((1−q^(−t))^(−r)−1) ].

The subtraction of 1 is needed for convergence. Using (1−exp(−z))^(−1)≤1+1/z and q^(−c_p)≤2/p, this is at most 1+C_r t^(−r)/(p log p) by binomial expansion. At omitted places the full geometric series costs O_r(log(2/t)) in the logarithm per place. Summing log factors gives O_r(d t^(−r)) plus the omission cost, since Σ_p 1/(p log p) converges. Set t=min(1/4,T^(−1/(r+1))). This proves the assertion.

For the usual log determinant height (n−r−1)h+O(1), the number of failures of a comparison with R₁ and tolerance εh in a ball has logarithm bounded, when nonempty, by

    d λ_r max(0,n−r−1−ε) H + O(d (1+H)^(r/(r+1))).

This can exceed the elementary ambient counting exponent when many branches meet and n is large. On a family with b_v≤1 everywhere retained replace λ_r by (r+1)/n. No proper closed exceptional locus follows from this estimate.
