# Exact test for competing lifts

**Local deduction conditional on the AHE14 and IR38 inputs, pending review.** Use [the Gaussian notation](Denominator.md), and suppose the specified lift is admissible. Define positive integers

    F=|XY|D/(AB),    E=F/rad(F),     B₀=∏_{p|B, p∤k} p.

Here AB divides X by expansion of the imaginary part. The conductor is exactly

    N_E=rad(F) B₀,     F/H=C(t,x)=√(t(1−t))(x+x^(−1))/2.

Indeed each odd p dividing AB has order v_p(AB)+v_p(k) in X by the argument of [the denominator test](Denominator.md), interchanging A and B for the other case. All primes of A divide k, and primes of B survive in F exactly when they divide k. No such prime occurs in Y or D. Two is unchanged since AB is odd. The identity for F/H follows from |XY|/H=√(t(1−t)).

Write w for the period scale of AHE14, S₀ for the physical size at u, S for its minimum over the grid. The [exact grid](../059/Hodge.md) now gives, when S₀>0,

    Z=E w S₀/(4 C(t,x) B₀),      S/S₀=dist(Z,ℤ)/Z.

The specified lift is uniquely minimizing exactly when Z<1/2. Any tie or improvement requires

    E ≥ 2 C(t,x) B₀/(w S₀).

More sharply, if S≤H^(−ε) and S₀>H^(−ε), then some positive integer q satisfies |Z−q|≤Z H^(−ε)/S₀. This test is exact in the conductor and allows arbitrarily large shifts. In particular a large E alone does not establish a better minimum. For S₀=0 the lift already minimizes uniquely.

## Certified examples

The [experiment](check.py) first checks 47,220 denominator prime cases across k=2,4,…,40. It also tests the r=3 specialization and then uses a related degree-six family k=6, A=3^n, B≡A mod 16, 3∤B without requiring B to be a cube. For the latter family the identity

    64 XYD = AB (3A²−B²)(A²−3B²)(A−B)(A+B)(A²+B²−4AB)(A²+B²+4AB)(A²+B²)

allows factorization in pieces below 2^64 on the sample. The program checks the products and primality of factors, the odd and dyadic congruences and the exact conductor formula. It brackets f and w with rational bounds from [the upstream series](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/computations/CP-IR38/check_gaussian.py), with 400 terms and a geometric tail. For a proposed shift q it checks that the full interval for Hf−u lies strictly between (4q−2)N_E and (4q+2)N_E. This certifies uniqueness. The size bound uses the shifted residual and a lower bound for w.

For n from 6 through 18 the [listed numerators source](check.py) all give q=0 with S<242/A. The control A=81,B=17 gives q=−2 and S<0.096. This verifies actual minima on a finite sample. These examples have a forced deep prime and give no dispersed infinite sequence.
