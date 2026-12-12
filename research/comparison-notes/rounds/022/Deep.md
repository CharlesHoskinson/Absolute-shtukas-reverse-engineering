# Deep fifth powers force divisibility in the actual mixed lattice

Use the hypotheses of [Index](../021/Index.md) at weight four, replacing simple contact by

    t = u^n in ℚ₅,     n=5^s,     s≥1,     ord₅(u)≥1.

This condition on the half-nome is equivalent to q=t² being an nth power. For the unscaled CB98 coordinate z with f(z)=1, the local mixed image lies in **5^s times the integral-image lattice**. Thus t₅≥s whenever it is finite. This includes possible vanishing as infinite divisibility. It obstructs the unit test of Index even when the cyclotomic bottom term is primitive. There are global examples with a₅=0 and arbitrarily large s.

## Cancel the isolated Eisenstein class

Use cyclic labels (i,j,l) with i isolated. Set X=ξ_i and Z=ξ_j+X/2+η. In the rational mixed quotient η and v vanish, hence

    X = n_i Z/(n_j+n_i/2),        z = Z/(n_j+n_i/2),

where the n_i are the signed entries of (a,b,−c). The denominator is a unit. In the AP19 normalization Z=12(2E₀−E₊−E₋)+η and η=(252/5)(E₀+E₊+E₋). Consequently

    Z−(31/21)η = −36(E₊+E₋)
                = −(31/21)R + (3/64) Σ_{l positive odd} P_{2l}.

The second equality follows from AP42a and the signed doubling identity of [Dual](../021/Dual.md), with P the positive pushed moment. This cancels the entire isolated class before testing integrality.

Choose roots of q so the Kummer shear c(g) is divisible by n. In a Tate basis A,B with A top, AP34a's injection is multiplication by 5B. The half connecting cocycle R has coefficients binom(5,j)c(g)^j/10 for j=1,…,5 on the corresponding monomials after removing B. All are divisible by n, including the last of order at least 5s−1. Thus R has an n-divisible integral representative.

## Even moments modulo n

The splitting field needed at this level is just F=ℚ₅(ζ_n). The Tate module modulo n splits over ℚ₅ in the chosen basis. Its twisted fourth symmetric power has characters χ^h, 1≤h≤5. Restriction in degree one to F is injective. Indeed for Γ=(ℤ/n)× the tame part kills the group cohomology on all these summands except h=4. On that summand the cyclic wild generator 6 acts by 6⁴. For s≥2 the difference 6⁴−1 has order one and the norm sum over the wild group has order s−1 by the binomial valuation formula. Its kernel modulo n equals the image of 6⁴−1. For s=1 the wild group is trivial. This proves injectivity by inflation-restriction. It avoids applying the large-prime hypothesis of CB29 at five.

Over F, for m even positive, the moment P_m in bottom degree j is up to integral multipliers the Kummer class of

    ∏_{a=0}^{n−1} (1−u^m ζ_n^a)^(a^j),     0≤j≤4.

This uses the AP34a finite root definition with compatible nth roots of t and q. Put S_j(z)=Σ_{a=0}^{n−1} a^j z^a, with weight one at j=0. At z=1 its order is at least s−1 by grouping lifts of residues modulo 5^(s−1) and induction. For nontrivial nth roots, S₀=0 and applying (z∂_z)^j to (1−z^n)/(1−z) gives order at least s−j ord₅(1−z)≥s−1. Every surviving term differentiates the numerator at least once.

The bth logarithmic summand of the product therefore has order at least

    s−1 + 2b − ord₅(b) ≥ s+1.

The product itself starts in 1+25 O_F, where log and exp are inverse. Dividing its logarithm by n and exponentiating gives an nth root. Hence the entire moment is zero modulo n already over ℚ₅. AP34's tail estimate permits summation, and the coefficient sequence gives divisibility in integral cohomology. Mapping into AP70 proves the claim without an index estimate between the pure and mixed lattices.

As a torsion check, the local pure H¹ has torsion exactly ℤ/5. Its mod-five invariants are the single grade j=3 of character χ⁴. No nonzero invariant there lifts to an invariant modulo 25. For a Galois element with χ=6 modulo 25, lower-grade inputs divisible by five contribute zero to grade three modulo 25 since the shear is divisible by five. The diagonal factor 6⁴−1 has order one. The rational invariants vanish by the Tate filtration, so the coefficient sequence for V/T proves the assertion. The divisibility proof above uses full finite cohomology even in the presence of this torsion.

## Family with global primitive coordinate

For s≥2 put c=3·5^(5^s). Choose the least positive a satisfying

    a ≡ 3/16 mod 5^(s+1),    a ≡ 1 mod 3,
    a ≡ 7 mod 49,            a ≡ c−11 mod 121,

and put b=c−a. The product modulus 3·49·121·5^(s+1) is below c, and gcd(a,c)=1. Each channel has a simple odd contact at 7,11,3 respectively. AP19's valuation tests there force every global integral indexed class at coefficient five to have integral coordinates, since the splitting degrees divide two. The functional f(η∧x)=(η×v)·x/3 is integral on these coordinates. AP70.3 gives a₅≥0, while the global cyclic difference of Index gives a₅≤0.

At five the small parameter x=c/a satisfies t=x/16+O(x²) with integral coefficients. Thus t/5^(5^s) belongs to 1+5^(s+1)ℤ₅ and is a 5^s-th power by the principal logarithm. The mixed evaluation ideal of the local boundary is contained in 5^sℤ₅ while the full evaluation ideal is ℤ₅ by CB98. If the boundary is nonzero its index exponent is at least s. This gives no finite upper bound, no proof of nonvanishing, and no linear-in-height loss.
