# Counting a power block in a progression

Local proof awaiting independent review. For fixed K>0, the number of coprime a,b with b>0, X≤max(|a|,b)<2X, c=a+4b, ac≠0 and

    rad(|ab|) √sf(c) ≤ K √X

is at most X^(25/58+o(1)). Here sf is the positive squarefree part of |c|. This improves the [earlier count](../091/Count.md) and the 10/23 bound in the Exceptions replay. It allows arbitrarily large individual exceptions to the [reciprocal quadratic comparison](../091/Reciprocal.md).

## Reduction

Use the binning and differencing in the earlier count. Suppose a retained bin has limiting exponent q>25/58. Write d z²=c=αw+βv with d signed squarefree, z>0, and w,v the two coordinates in order of increasing radical. Fix signs and the order, so {α,β}={1,4}. Denote the limiting base-X logarithms of rad|w|, rad|v|, |d| and |v| by A,B,C,H. Each subsequent fixed number of subdivisions uses bins of width 1/log X and loses at most X^o(1). Take convergent subsequences. Then

    q≤A+B≤(1−C)/2,    A≤B≤H≤1,    2q≤B+C+max(q,2A).

If B+C<q then 2q≤3/4+C/4 and C≤1−2q give q≤2/5. Hence B+C≥q. Put

    U=1−2q,   M=A+B+C−q,   P=q−A−C,
    T=A+C/2+H−1/2−q,       G=H−B.

We have C≤U, A≤M≤(U+C)/2≤U, B≥3q−1, P≥5q−2>U, q>3U, T≤2U and T+q≤G≤2−3q.

## Two ways to use a congruence

For any rule selecting whole prime powers D from |v| let x,y be the exponents of rad D and D/rad D. Then

    x≥P or y≤T.                                                (1)

Indeed fixing w,d,D costs at most X^(A+C+x+o(1)) choices by the radical bound. As in the earlier count, d z²≡αw modulo D has X^o(1) possible residues, including at two. The interval for z has length O(X^(H−1/2−C/2+o(1))). For H=1 use |c|≤10X. For H<1, |w|≥X and |c| is comparable to X, so subtract the two square roots using their sum as denominator. Counting terms of each progression proves (1). Taking D=1 gives T≥0.

Write s_e for the radical exponent of all primes of exact multiplicity e in |v|. For e=3 or 5, write v=V t^e with t the product of those primes. Fixing w,d,V costs X^(A+C+B−s_e+o(1)). The odd part L of |d| is squarefree. All primes dividing L are coprime to wv by the original equation and coprimality. Hence

    βV t^e ≡ −αw modulo L

allows at most e^ω(L)=X^o(1) classes. Write t=r+Lu with 0≤r<L. Now 0≤u≤X^(max(s_e−C,0)+o(1)). Apply the [determinant proof](../091/Determinant.md) in u with monomials u^i and z u^i. Its auxiliary prime avoids 2edαβVw, hence L. The affine change is invertible modulo that prime, preserving smoothness and the bound on residue classes. The polynomial βV(r+Lu)^e+αw still has simple roots in characteristic zero. The same determinant size and divisibility argument therefore gives

    s_e ≤ M + max(s_e−C,0)/2,   so s_e≤max(M,2M−C)≤U.           (2)

This excludes both former limiting profiles with q=10/23, where the cube or fifth-power exponent exceeded 3/23. Also s₂+s₄≤M by the quadratic norm argument of the earlier count, taking t to include the multiplicity-two primes once and the multiplicity-four primes twice in v=V t². The remainder V loses both sets of primes.

## Selecting the modulus

Let x,g be the total cost and gain (as in (1)) of powers of exponent at least five. Every individual cost is strictly below P with a uniform margin in the limit. For fifth powers use (2), and for higher powers use G/5≤(2−3q)/5<P.

If g>T, choose a fixed threshold R strictly between T and min(g,2P). Take a single item of gain at least R if available. Otherwise accumulate items until reaching R. In this second case total gain is below 2R and cost is at most one quarter of that gain. In both cases the selected cost stays below P and gain above T, contradicting (1) after subdivision. Thus 4x≤g≤T.

Adjoin all cubes to the high powers. The omitted gain s₂+3s₄≤3U<q implies selected gain greater than T. Adjoining all fourth powers instead omits s₂+2s₃≤3U<q, with the same conclusion. By (1), x+s₃ and x+s₄ are both at least P. Hence

    2−3q ≥ G ≥ 4x+2s₃+3s₄ ≥ 5P−x ≥ 5(5q−2)−(1−2q)/2.

This yields q≤25/58, a contradiction.

In units of 1/58 the profile (q,A,B,C,H)=(25,8,17,8,58) with one prime each of costs 3,5,5,4 at exponents 1,3,4,5 survives these inequalities. P=9 and T=16. A single high gain is at most 16 and two positive gains cost at least 9. This is a limit of the displayed tests only. No integer family is asserted.
