# A narrower range for the interval rigidity constant

**Local deduction pending review, BN-01/02.** Use [Brox SC4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md) for the interval question and its Lemma SC4.2. Let L tend to infinity, H≥1, and let F on the integers from 0 to L take integer values of absolute value at most H. Suppose

    F(n+p²) ≡ F(n) mod p

whenever both arguments are present. Primes with total omitted log weight o(√L) among p≤√L may be ignored. Then

    limsup log H / √L < √2/3   ⇒   interpolation degree O(√L/log L).

The zero sequence is included. For polynomial growth the sharper conclusions of SC4 still apply. In the other direction, for every fixed constant above 2/3 there exist examples with log H at most that constant times √L and degree greater than L/2, even satisfying the [full divisibility rule](Examples.md). This narrows the interval for the transition from [1/(8√20),1] to [√2/3,2/3]. There is no assertion at either endpoint. This is a rigidity obstruction to an interval construction. It supplies no height inequality on isolated triples.

## 1. A recurrence without discarding the endpoints

Assume F nonzero. Take the smallest r such that a nonzero vector of length r+1 gives a relation

    ∑ Pᵢ F(n+i) = 0,   0≤n≤L−r.

Dimension gives 1≤r≤floor(L/2)+1. Choose primitive integer coefficients, writing P for their polynomial, allowing initial or final zero coefficients. Form the Hankel matrix A with r rows, k=L−r+2 columns and entries F(i+j) indexed from zero. It has row rank r by minimality. Put m=k−r≥0. Its kernel over the rationals has basis the coefficient vectors of T^i P for 0≤i<m. Indeed these shifts fit the relation window, and their distinct degrees give independence. The same independence holds modulo every prime by primitivity. For m=0 the empty basis convention applies.

Let g be the positive gcd of the maximal minors of A, and let B be the matrix of those m shifted rows. The Euclidean volume identity and bound are

    (√k H)^r ≥ vol(A) = g vol(B) ≥ g M(P)^m,                     (1)

where M denotes Mahler measure and volume is the square root of the Gram determinant. For the equality, complementary maximal minors are proportional up to alternating signs by orthogonality and complementary dimensions (reduce A to [Id | D] and use [−Dᵗ | Id] for its kernel). The minors of B have gcd one by independence modulo every prime. Taking squared sums gives the equality by Cauchy–Binet. For the last inequality, each Gram–Schmidt distance for B is the coefficient norm of P times a monic polynomial, meaning the norm of the product. This is at least its Mahler measure by the circular mean inequality and Parseval. A monic polynomial has measure at least one. The first inequality is Hadamard.

Write h=log H+½log k. At any included prime with p²≤r the rows of A repeat with period p² modulo p. A rank defect j forces p^j into every maximal minor by elimination over the local integers. Thus

    log g ≥ ∑_{p²≤r} (r−p²) log p.                                 (2)

All prime sums below omit the allowed exclusions. For r/L→x>0 the right side divided by r√L tends to b(x)=2√x/3 by partial summation from the prime number theorem. In particular every limit x is strictly below 1/2 under our hypothesis.

## 2. Multiplicity at one is sublinear

Along any subsequence with r/L→x<1/2 we have m bounded below by a positive multiple of L. There is an integral nonzero kernel vector of sup norm at most exp(O(√L)). Indeed the (V+1)^k vectors with entries from 0 through V have at most (2kHV+1)^r images. Take V=ceil((3kH)^((r+1)/m)) and subtract a collision. Its polynomial J is a multiple of P by the kernel description, with log coefficient sum O(√L).

Here is an elementary bound on the order u of J at one. Write W for the sum of absolute coefficients. For |θ|≤u/(2ek) and u>0, Taylor expansion of J(exp(iθ)) through order u−1 is zero. The integral remainder gives

    |J(exp(iθ))| ≤ W (k|θ|)^u/u! ≤ W 2^(−u).

On the rest of the circle the bound W holds. The mean of the log modulus is nonnegative since J is nonzero integral. Thus u² log 2 ≤ 2πek log W. In particular d=ord₁ P≤u=o(L). This step uses e for the base of natural logarithms.

## 3. Accounting for the other factors

Write P=(T−1)^d Q and s=r−d, retaining any padding in s. Put w=log M(P)≥0. For p²≤L−r+1 the periodic extension of F modulo p satisfies P on a whole period, hence everywhere. Taking the gcd with (T−1)^(p²) gives a recurrence of order at most d+m_p(Q), with m_p the multiplicity at one modulo p. Thus A has rank at most this number modulo p. The estimate holds also for recurrences with zero end coefficients. Using [SC4.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md) with deg Q≤s gives

    log g ≥ s Θ − s log(2s) − 2s w,      Θ=∑_{p²≤L−r+1} log p.     (3)

Take the subtracted terms as zero when s=0. A primitive constant Q costs zero. This use of SC4.2 needs its squarefree-layer proof, since repeated factors are allowed.

Suppose now x>0. Along a further subsequence put c=lim h/√L, y=lim w/√L, which exist after extraction by (1). Then s/r→1. Combining (1) separately with (2) and (3), with a=√(1−x), b=2√x/3 and t=(1−2x)/x, gives

    c ≥ b+t y,        c ≥ a+(t−2)y.

For x≤1/4 the second gives c≥a. Otherwise the combination with weights 1−t/2 and t/2 gives c≥b+(t/2)(a−b). This is at least √2/3. Indeed writing v=1/√2, we have a≥v and

    (v+√x)(v−2√x/3) − 2x/3 = (v−√x)(3v+4√x)/3 ≥ 0.

Multiply by (v−√x)/x to obtain the required increment above b. This contradicts the strict hypothesis. Consequently r=o(L).

## 4. Recovering the whole interval

Now w≤rh/m=o(√L) by (1), and Θ=(1+o(1))√L. Equation (3) gives s/r≤c₁ eventually for some c₁<1/2, so d≥1 and r≤2d.

On the original interval Q(T)F is defined at least through L−s and has vanishing d-th differences there. Its (d−1)-st difference is a **nonzero** integer constant. Otherwise the padded relation (T−1)^(d−1)Q of length r would contradict minimality, since the last usable starting argument is L−s−(d−1)=L−r+1. For d≥2 take the same difference with step j=floor((L−s)/(d−1)). Its absolute value is at least j^(d−1), since the sequence is polynomial. By the coefficient bound in SC4,

    (d−1) log(j/2) ≤ log H + s log 2 + w.

Since d=o(L) and s≤d this first gives d=O(√L), then d=O(√L/log L). For every included prime counted by Θ except divisors of Q(1), the entire periodic sequence is killed by (T−1)^d. Exclusion costs at most log|Q(1)|≤s log 2+w=o(√L). The resulting product of primes exceeds 2^d H. All d-th differences of F therefore vanish over the integers, with no end values lost. This proves the assertion.
