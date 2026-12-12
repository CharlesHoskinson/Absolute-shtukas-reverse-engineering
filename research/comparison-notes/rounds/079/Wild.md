# Exact degree-only price of wild ramification

Local theorem pending independent review. This sharpens the general lcm bound in the ramification study, whose cubic counterexample suggested the optimization. It leaves the [Galois estimate in DSR1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/14-controlled-descent.md#L48-L59) intact.

Let L/K be any degree n extension of number fields. At w over v put e=e(w/v), f=f(w/v) and let d_w denote the relative different exponent. Define

    W(L/K) = Σ_w (d_w−e+1) log Nw / [L:ℚ].

For a boundary containing all ramification this is exactly the excess in [L3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/02-logarithmic.md#L60-L84). For arbitrary boundaries separate the extra tame term away from the boundary. Define

    B(n) = (1/n) Σ_{p^a≤n, a≥1} p^a floor(n/p^a) log p,    p prime.

Then W(L/K)≤B(n) and equality is attained for some L/ℚ of every degree n. The boundary here may vary with L. For n≥3 the bound is strictly below log lcm(1,…,n), since at least one prime power ≤n fails to divide n (take n−1 if a prime power, or a prime factor thereof). For n=3 the value is (2/3)log 2+log 3. No degree-only bound of order log n follows for arbitrary extensions. Indeed B(n)≥(1/2) log lcm(1,…,n) since x floor(n/x)≥n/2 for x≤n. The lcm is at least 2^n/(n+1) because every binomial(n,k) divides it by the factorial valuation formula, with each power contributing zero or one, and the largest coefficient is at least the average.

## Upper bound

Normalize each valuation to have value group ℤ. The classical different estimate in DSR1 gives d_w−e+1≤e v_v(p) v_p(e) for residue characteristic p. For fixed v the e's repeated f times partition n. For each a, the mass in parts divisible by p^a is a multiple of p^a at most n. Summing over a gives

    Σ_{w|v} f e v_p(e) ≤ Σ_{a≥1} p^a floor(n/p^a).

Multiply by v_v(p) f(v/p) log p and sum over v. Since Σ_{v|p} v_v(p) f(v/p)=[K:ℚ], normalization gives the result. The same argument applies prime by prime. For Galois extensions the stronger divisibility e|n gives log n as usual.

## Simultaneous attainment

For each p≤n write n in base p and take as many parts p^a as the digit at a, including units. Parts below p^a have total n mod p^a, so all the preceding mass inequalities are equalities at once. Realize each part m by the totally ramified polynomial X^m−p over ℚ_p. Its uniformizer generates the ring of integers and the derivative has valuation m v_p(m)+m−1. A linear part contributes zero.

Here are details ensuring that these local optima occur together in a global field. For each p take a product of the indicated monic polynomials translated by distinct integer centers. Factors are pairwise coprime over ℚ_p by irreducibility and distinctness. The map from lists of monic factors of fixed degrees to their product has square differential (h_i) ↦ Σ_i h_i ∏_{j≠i} f_j on coefficient vectors with deg h_i<deg f_i. Reduction modulo each f_i gives injectivity over ℚ_p. Let p^b bound the maximum norm of its inverse. For an output perturbation of norm ≤p^(−2b−3), subtract the nonlinear remainder and apply the inverse differential iteratively starting at zero. The remainder has integral coefficients and order at least two, hence on the ball of radius p^(−b−3) it is Lipschitz with constant at most that radius. The iteration preserves the ball and contracts by at least a factor p³. To preserve derivative valuations as well, one can shrink both radii by the same factor p^M for any integer M≥max_m v_p(m)+1.

Consequently the nearby factors, translated back, remain Eisenstein with all lower nonconstant coefficients divisible by p^(M+1). At their uniformizers the leading derivative term still strictly dominates because m(M+1)>m v_p(m)+m−1. Thus each nearby factor has the required different. They remain distinct by taking sufficiently small neighborhoods. Apply integer CRT coefficientwise to meet these finitely many open conditions and impose Eisenstein at one further prime >n. The resulting monic polynomial is irreducible over ℚ and realizes the desired local factorizations. Primes above n cannot be wild in degree n. This proves attainment without prescribing a fixed support.

## A small witness

The polynomial X³−9X+6 is Eisenstein at 3. At 2 its reduction is X(X+1)². The repeated factor passes the index test since the value at 1 is −2, not divisible by 4. The polynomial discriminant is 1944=2³·3⁵. Thus the different contributions after subtracting e−1 are 2 and 3 respectively, giving B(3)>log 3. This tests the non-Galois extension of the bound only. It is not a counterexample to DSR1.

The exact arithmetic [check](wild.py) optimizes over all integer partitions by dynamic programming and independently reconstructs the base-p witnesses. It does not certify the local field arguments. This result concerns a descent cost, not the independent global degree comparison required by P0.
