# A universal sparse test for transverse differences

**Local deduction pending independent review.** Use [SC4.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md) from Brox's reconstruction. For every sufficiently large integer X we specify a set S inside {0,…,X} of cardinality O((log X)²). On **every** domain containing S within that range, consider integer lists F satisfying

    p divides F(x)−F(y) whenever v_p(x−y)=2 or v_p(x−y)≥4, for p>7.       (1)

Only distinct arguments are tested. This condition follows from full SC4 pair divisibility. It even follows from the [weaker cubic normalization rule](../054/Normalization.md) with N any power of two, since k−g ceil(k/(gN)) is positive for k=2 and all k≥4, where g=gcd(3,k).

Write m=floor(X/2). Among nonaffine lists on each such domain, the exact minimum of the Lipschitz constant is m. The exact minimum of the oscillation (maximum minus minimum) is m(m+1)/2. Both minima persist under full SC4 divisibility. In particular a transverse rule on a coprime triple cannot extend to this sample with Lipschitz constant o(X). This is a restriction on extensions, not a bound on the three-point minimum itself.

[The converse size argument](Lower.md) shows that the order (log X)² is necessary for this universal test with arbitrary additional points. The construction samples two sparse families of powers and a fixed number of extra points. It requires no long interval in the original coordinates.

## A finite criterion

Choose distinct primes d,e≥5, positive integers Q, M≥2Q², and a nonnegative degree cap D. Require M^max(d,e)≤X. Put q=floor(X/8)≥1. Take the union

    S={n^d,n^e : 0≤n≤M} ∪ {0,…,8} ∪ {0,q,2q,…,8q} ∪ {floor(X/2),X−1,X}.

Use H=X². Suppose the numerical hypothesis of SC4.1 holds at length M and height H omitting primes ≤7 and d,e, and its degree inequality forces degree ≤D. Suppose also D<9 min(d,e) and q³>256H. Define

    W=D! H 2^(D+1),
    P={primes p in [Q/2,Q] : p>max(7,d,e,D+1), gcd(p−1,de)=1}.

Require the following products.

* The product of P exceeds both 2W and X(D! H+W X⁸).
* For (a,b)=(d,e) or (e,d) and each 0≤i≤D with a not dividing i, remove from P every p such that bi≡aj modulo p−1 for some 0≤j≤D. The remaining product exceeds W. Different i may use different remaining sets.

These finite requirements suffice. [The checker](checks.py) verifies them for X=2²⁰³, Q=2¹⁴, M=2²⁹, (d,e)=(5,7), D=21. The degree check uses (floor(M/r)/2)^r ≥ (M/(3r))^r, increasing on 1≤r<M/10 on the right, and tests r=D+1. It does not enumerate all lists. See [the transcript source](checks.py).

## Step 1. Pull back twice

It suffices to treat oscillation at most H. Otherwise both minima are exceeded since the diameter is X. Subtract F(0) and keep the notation F. The lists n↦F(n^a) for a=d,e have size at most H. For an allowed prime p the difference (n+p²)^a−n^a has order exactly two if p does not divide n, by the binomial expansion and p∤a. Otherwise it is divisible by p^a. Thus (1) supplies the SC4 congruences in the parameter. Obtain polynomials G_a of degree at most D. In Newton's formula every j-th difference at zero is integral of magnitude ≤2^j H. The sum of absolute coefficients of the falling factorial of length j is ≤j!. Hence D!G_a has integral coefficients of absolute sum at most W.

## Step 2. Compare characters over finite fields

For p in P and a nonzero residue s modulo p, represent s^b and s^a modulo p² by n and l between 0 and p²−1, using any common lift of s. Then n^a and l^b agree modulo p². If needed replace n by n+p², still within M. The two candidate values of n^a differ by a number of exact order two. At least one has difference of exact order two from l^b. Applying (1) and reducing D!G_a,D!G_b gives

    D!G_a(s^b) = D!G_b(s^a) in the field, for all s≠0.

Reduce exponents modulo p−1. The monomials of orders 0 through p−2 are independent on the units by the polynomial root bound. On either side the frequencies are distinct by the gcd and degree conditions. For an i not divisible by a, the second product test therefore forces the coefficient at i in D!G_a to vanish over the integers. The only remaining indices are a times integers between zero and eight. The corresponding frequencies on the two sides match exactly for equal multipliers. More explicitly, a nonmatching coefficient could only survive if p−1 divides the difference of two distinct multipliers, impossible for multipliers occurring here since they are ≤D<p−1. With missing coefficients padded by zero, the first product test makes the paired coefficients equal over the integers.

Thus G_a(n)=V(n^a) for one rational polynomial V of degree at most eight, and D!V has integral coefficients of absolute sum ≤W.

## Step 3. Recover every additional point

For any positive x in the domain, discard primes in P dividing x. Their product is at most X. For any remaining p, powering by d is a bijection on the units modulo p² since gcd(d,p(p−1))=1. Choose n with n^d≡x modulo p² and use the same two lifts as above. Hence p divides D!(F(x)−V(x)). Its magnitude is ≤D!H+W X⁸. The first product test forces equality. Zero already belongs to the sampled powers.

Write r=deg V for a nonconstant V. The r-th unit difference at zero is a nonzero integer by the short initial sample. The r-th difference at step q equals q^r times that integer and is bounded by 2^r H on the second sample. The condition on q excludes r≥3.

## Step 4. Sharp minima

After a possible sign change any nonaffine list of oscillation at most H is now

    F(x)=A binom(x,2)+B x,    A≥1 and A,B integers.

This uses the values at 0,1,2. The adjacent slopes at the two ends differ by A(X−1). Their maximum absolute value is at least ceil((X−1)/2)=m. For oscillation the chord from 0 to X exceeds F(m) by A m(X−m)/2. This suffices for odd X and for A≥2. For X=2m and A=1 the two endpoint values differ by at least m since X−1+2B is odd. The higher endpoint exceeds the chord midpoint by at least m/2, giving the claimed bound.

The witness binom(x,2)−m x has oscillation m(m+1)/2 and Lipschitz constant m on the whole range and attains both on S. Its differences are (x−y)(x+y−1−2m)/2, losing at most one power of two and no odd prime. Hence it satisfies the full rule. The unequal secant slopes also give transversality on every three distinct points.
