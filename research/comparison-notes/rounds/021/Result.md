# A paired test after the actual alternating contraction

## Claim and hypotheses

Use a primitive positive triple a+b=c>32 with all three channels active, an odd matching prime p, and retained even weight k≥4. Fix the isolated label i across the small cusp family. Use [CB38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md) on the same indexed space B=η∧U at every endpoint. At a Tate point of depth r write W_r(η∧x)=res_r(x−ρ_r(x)η), with ρ_r the isolated coordinate. Use the [AP35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/18-all-cusp-exterior.md) top projection formulas at each point. This assumes the indicated indexed local classes. It needs neither a global identification of the endpoint curves nor an isomorphism between their representations.

For depths d<e form W=(W_d,W_e) in the direct sum H of the two zero-top-valuation cohomology spaces, each with the integral-image lattice of the ordinary monomial coefficient. Put L equal to the direct sum lattice. Quotient H by the single rational line W(K) for K=ker f of CB38, with the image lattice. The induced map on Q=B/K is injective. For z with f(z)=1 the divisibility b in this quotient lattice satisfies

    b ≤ d+e−1+ord_p(u_k)+ord_p(3),      u_k=2c_k of AP35.

Here divisibility is the largest integer j with the vector in p^j times the lattice, possibly negative. Equality holds for the projected two-row logarithm test in its standard output lattice. For the adjacent root and second Frobenius endpoint e=d+1 and weight four the upper bound is 2d+ord_p(3). It stays valid if the power endpoint is stacked as well. This is an upper bound on inverse cost for the joint map even if a single endpoint has zero quotient. The joint quotient keeps more information than the separate quotients by W_r(K).

## Proof

Let X=e_i and Y=e_j be cyclic exterior directions, j the next label. Then f(X)=n_i, f(Y)=n_j for n=(a,b,−c), with n_i of depth d and n_j a unit. Write Z=Y+X/2. In normalized labels with cyclic order (i,j,l), Z is η wedged with (g_j+g_l)/2−g_i. Thus f(Z) is a unit. A generator of K is H₀=X−(n_i/f(Z))Z. The class Z/f(Z) represents z.

On each summand project to the top Kummer logarithm divided by p, writing P for the resulting pair of maps. Integral classes map to integral values since the top projection is integral and log sends principal units into pℤ_p. By AP35 (35.2) the X row at depth r is ±u_k F_k(t_r)/p. In Z the moving terms cancel, leaving up to a sign

    3·2^(k−1) c_k (2H_k(t_r²)−H_k(t_r⁴))/p.

Indeed the two moving labels are averaged before subtracting the isolated label, and the isolated valuation is subtracted at each point. Changing their order affects only the odd sign. At k=4 this also follows by subtracting twice the η column from the κ column in [Round 20](../020/Result.md) and dividing by −2. Consequently, putting u=ord_p(u_k) and C=ord_p(3), the orders are

    X_r : r−1+u,        Z_r : 2r−1+u+C.

The H₀ column has the X orders by strict dominance. Its primitive annihilator in the two-row output is given by swapping the two entries, negating one, and removing their common order d−1+u. The determinant with z has the same order as the determinant of X,Z, since f(Z) is a unit. Its strictly least term is Z_d X_e. Subtracting d−1+u gives d+e−1+u+C. This proves injectivity and the projected formula. The annihilator composed with P is integral on L and kills W(K), proving the stated bound on b. Projection from a larger stack to this pair respects the common marked line and the image lattices.

## Exact limit of independently rescaling the rows

For a stack of distinct depths r₁=d<r₂<... scale the projected rows by arbitrary nonzero scalars. Let s_i be the new order of X in row i. Integrality on ℤ_p X+ℤ_p Y is equivalent to s_i≥0. Then the projected joint quotient order on z is exactly

    min_{i<j}(s_i+s_j+r_i+C) − min_i s_i.

Indeed these are the orders of the exterior minors minus the order of the marked generator. Extending the primitive marked column to a lattice basis proves the quotient formula. Each minor has a unique least term. Thus the best possible order under these row changes is d+C, attained when all s_i=0. These divisions need not be integral on L. Without rescaling, the first two depths attain the minimum. At p=5 and depths 1,2,5 the projected order is 2, or 1 after removing all indexed row content. The [raw test](Degree.md) gave 9 because it removed η only after evaluating the three raw classes and used commutators. Both computations concern scalar outputs.

## Scope of the obstruction

At weight four, even the optimized projected inverse loss is at least the sum of d log p over the tested odd matching places, before adjusting source and target. The common active factor p cancels if both sides use it. The [CB41 conversion](Degree.md) changes the summed error by at most log D₄+log G_*+log 3 in the standard comparison. For example set c=p, a=(p−1)/2, b=(p+1)/2 for primes p>32. The triple is primitive and a,b>16, so even if a channel requires an odd factor one may restrict to p≡5 mod 8 with p>32 (then a is twice an odd number and b is odd). The c channel alone costs at least log p=h. For an elementary sequence avoiding any progression theorem take p=5 fixed, c=5^m, a=(c−1)/2, b=(c+1)/2 with odd m≥3. Then a has valuation two-adically equal to one, b is odd, and the cost at 5 alone is at least m log 5=h. These are local small cusp tests using x=c/a. For this sequence the half-nome depth is m and the second endpoint has depth m+1.

This rules out a sublinear two-sided error for the specified scalar target with independent integral row scalings. It gives no lower bound on b in the full joint cohomology. At good shallow primes the single-root quotient of CB39 already has order zero, which gives b≤0 by projection. The next question is how much the higher coordinates improve the actual quotient at deep contacts. Neither a supported comparison with its cup homotopies nor an independently controlled real norm on the enlarged target follows here.
