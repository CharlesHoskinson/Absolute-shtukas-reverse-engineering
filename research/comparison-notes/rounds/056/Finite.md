# A finite rank-two instance

**Conditional on SC4.1 and the written determinant argument.** Take X=2^2048 and rank two, with all roots in a single field of degree at most two. Impose the [same coefficient rule](Result.md). If H<X²/16 then all fibers on a domain containing the following sample split into the same two affine functions as an unordered multiset.

* Include powers n^43 and n^47 for 0≤n≤2^39.
* Include 0 through 20, all multiples j floor(X/20) for 0≤j≤20, X/2, X−1 and X.
* At each of the 33 centers floor(jX/34), 1≤j≤33, include the center plus l 2^128 for 0≤l<64.

[The exact integer checks](checks.py) verify finite inequalities directly, independently of any eventual prime asymptotic. Here are the details connecting them to the proof.

1. Both coefficient lists have magnitude at most X^5. With M=2^39 the product of primes p²≤floor(M/20) excluding primes at most seven and the two exponents exceeds (4M²X^5)^8. The SC4 degree cap D=400 follows by testing 401 in (M/(3u))^u, increasing for u≤M/10. This lower bounds the left side of SC4 (4) for those u.
2. The comparison primes in [2^18,2^19] avoiding 1 modulo 43 and 47 have p−1 greater than 47D. No nonzero exponent difference wraps. Their product beats both coefficient and extra-point tests with W=D! X^5 2^(D+1) and B=20. The macro grid reduces the coefficient degrees to two and four as in [Result](Result.md).
3. On the complex disk |x|≤3X, interpolation at the first five macro nodes uses factors of absolute value at most 8B. Thus C=1+20(8B)^4 is a root bound after dividing root values by X². The degree bound for the squarefree discriminant is 32. Hence one of the 33 disks of radius X/136 about the centers is free of discriminant zeros.
4. A factor of Y-degree two gives N=6 columns in [the determinant estimate](Fields.md) with k=2. On this disk the estimate with window radius 63 times 2^128 is less than 2^(−3944). There are at most four embedding tuples. Each accounts for at most 4 times 3 arguments by Bézout, or at most five if no square minor can be formed. Thus 64 arguments exceed the maximum of 48.
5. The only remaining nonlinear possibility is a quadratic polynomial branch. The midpoint inequality excludes it at this strict height bound. The linear coefficients lie in the common field by evaluating at 0 and 1.

[The transcript source](checks.py) records the numerical inequalities. It does not claim a kernel proof of the reductions. The checks also remove the short-window hypothesis as a negative control and test the centered quadratic examples at 93 smaller ranges.
