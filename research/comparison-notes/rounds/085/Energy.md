# Counting a repeated power block using differences

Local argument pending review. The objective is a uniform saving over [round 84](../084/Norm.md) in the exceptional regime. Keep the notation of [Packing](Packing.md). Let δ=log |disc F|/d, suppose h≤H and δ≤H+O(1), and put

    E = 1 + H/log(H+2).

In log counts divided by d we suppress O(E), uniformly in F. Use unit bins for each of the fixed number of size parameters. Let q be log of the number in one nonempty bin divided by d. For a coordinate i choose an exponent k∈{2,3,5}. Split its primitive ideal into X^k Y by assigning to X^k any specified collection of whole prime powers whose exponents are divisible by k. Put x=|rad X|. Hence |rad Y|=r_i−x. We claim

    2q ≤ 2δ + R + max_i r_i − x + O(E).                       (1)

## Uniform counting facts

There are at most exp(d(L+O(E))) integral ideals of normalized log norm ≤L=O(H+1). Use the Euler product at 1+1/(H+1), bounded by ζ(1+1/(H+1))^d≤(H+2)^d. The same estimate holds if the restriction is on the radical instead, provided total normalized log norm stays O(H+1). For a fixed radical the number of choices of exponents is exp(O(dE)). Indeed prime ideals of norm ≤√H number at most d√H. Weak compositions with total O(dH) on these positions cost exp(O(d√H log(H+2))). For larger norms the total exponent is O(dH/log H), hence the product of the factors (1+exponent) is exp(O(dE)). Use a fixed cutoff for bounded H. The same argument bounds the divisor count of any integral ideal of size O(H+1).

Elements generating a fixed fractional ideal with absolute height O(H+1) have multiplicity exp(O(d log(H+2))) by the [unit argument](../084/Moment.md). Applied to a quotient of two coordinates with known primitive ideals, this gives the independent bound

    q ≤ R − max_i r_i + O(E),                                (2)

since that quotient determines the projective triple.

## Representatives and the two ideal costs

For each point choose an integral representative with every conjugate of every entry of magnitude ≤2 exp(H+δ/2). To see this start with entries of common fractional ideal J and archimedean maxima M_v. Apply the Minkowski convex body theorem to J⁻¹ with local radii 2 exp(h+δ/2)/M_v. The product of radii with multiplicity is 2^d exp(dδ/2)/NJ, more than sufficient for the standard covolume 2^(−r₂)√|disc F|/NJ in real and complex coordinates. The resulting scalar gives a common integral ideal G with |G|≤δ/2+log 2 by the height formula, since the new bound uses h itself.

Likewise take a nonzero u∈X with every conjugate bounded by 2 exp(|X|+δ/2). Write (u)=X P with P integral of size ≤δ/2+log 2. Express the chosen entry as y u^k, hence (y)=G Y/P^k. All entries, u and y have height O(H+1) by the height inequalities with fixed k. There are at most exp(d(δ+O(E))) pairs (G,P). Choose just one representation per point. Fix a pair for the next count.

## Collision count

Change signs so the equation reads y u^k + b = c and write j,l for the other coordinates. There are at most exp(d(r_i−x+r_j+O(E))) rows (y,b) since their ideals are specified by Y and I_j. The number of distinct c is at most exp(d(r_l+O(E))). In each row the same c cannot occur twice, since the entries determine the point. Write T for the number of points at this pair.

For fixed distinct c,c′ in a common row put Δ=c−c′. Then Δ=y(u^k−u′^k). Since u,u′ are integral, Y divides the integral ideal (Δ)P^k/G of normalized size O(H+1). Thus there are exp(O(dE)) choices of Y and y. For each such y, u−u′ divides Δ/y in the integer ring by the difference of powers. Again the ideal and unit bounds give exp(O(dE)) choices of the nonzero difference w. For fixed w the polynomial u^k−(u−w)^k=Δ/y has degree k−1 in characteristic zero. Each root determines b. This controls all ordered off-diagonal coincidences without unique factorization of elements.

By Cauchy–Schwarz applied to row sizes,

    T² ≤ exp(d(r_i−x+r_j+O(E))) · (T + exp(d(2r_l+O(E)))).

Alternatively bound the diagonal T by exp(d(r_i+r_l+O(E))) by the two-coordinate argument. Either term after that substitution is bounded by exp(d(R+max r_i−x+O(E))) including the row factor. Taking square roots and summing over the (G,P) pairs proves (1). The method fails for k=1 since the difference polynomial is constant.
