# Counting large comparison costs on the reciprocal quadratic locus

Local proof pending review. For every fixed K>0 and X≥2, the number of coprime integers a,b with b>0, X≤max(|a|,b)<2X, ac≠0, c=a+4b and

    rad(|ab|) √sf(c) ≤ K √X

is at most X^(4/9+o(1)) as X tends to infinity. This includes every point in [Reciprocal](Reciprocal.md) for which the constructed level-one homogeneous signed cost exceeds a fixed constant, after choosing K accordingly. It is an unconditional sparsity estimate. It permits infinitely many exceptions.

## Parameters

Suppose there is a sequence with exponent strictly above 4/9. Use log base X and bins of width 1/log X on the sizes below. Pass to subsequences so all exponents converge. A bounded number of parameters loses only X^o(1) by subdivision. All inequalities below are for limits. Integers of size O(X) and radical at most X^r number ≤X^(r+o(1)), by [round 85](../085/Energy.md) over Q. Divisor counts and any fixed constant raised to the number of distinct prime factors cost X^o(1).

Write c=d z² with d signed squarefree and z positive. Order the variables a,b as w,v by increasing radical, so

    d z² = α w + β v,      {α,β}={1,4}.

Fix the order and signs. Write A,B for the radical exponents of w,v respectively, C for the size exponent of |d|, H for that of |v|, and q>4/9 for the log count exponent of the retained bin. We have

    q≤A+B≤(1−C)/2,    C≤1−2q,    B≤H≤1.

In particular C<1/9.

## Differencing the smaller coordinate

Group by v and d. In a row two distinct points have different w and

    d(z₁−z₂)(z₁+z₂)=α(w₁−w₂).

Each ordered pair of distinct w determines X^o(1) possibilities, since d divides the right side and the remaining factorization determines both z and then v. Including equal points, Cauchy–Schwarz gives

    2q ≤ B+C+max(q,2A).

If B+C<q, this gives 2q≤A+B+C+A≤3/4+C/4 since A≤(1−C)/4. This contradicts q>4/9. Therefore

    B+C≥q,     A≤(1+C)/2−q≤1−2q.

Put U=1−2q. Three convenient budgets are

    A+B+C−q ≤ U,    q−A−C ≥ 5q−2 > 2U,
    T=A+C/2+H/2−q ≤ 2U.

Here T is the amount of excess multiplicity to capture. We have H−B>T since H/2−B−A−C/2+q≥B/2−1/2+q>0, using B≥q−A≥3q−1.

## Congruences

For a product D of selected whole prime powers of |v| let x be its radical exponent and y its size exponent. For any such selection rule, after binning these two sizes,

    q ≤ max(A+C+x, A+C/2+H/2−(y−x)).                      (1)

Indeed fix w,d,D. The permitted positive z lie in an interval of length O(√(|v|_max/|d|)) by taking square roots of the interval for z². Modulo D solve d z²≡αw. At odd primes the right side is a unit, so there are at most two roots per prime power. At 2 the right side has valuation zero or two if 2 divides D. Above exponent two a solution in the latter case forces d odd and z exactly divisible by two, giving at most eight roots by division by four. The unit case has at most four. Counting progressions proves (1). The empty selection shows T≥0, because A+C<q.

## Two controls on large blocks

Let s be the radical exponent of the product of primes of exact multiplicity two in v. Then s≤U. Fix w,d and the signed remainder V after writing v=V t² with t this product. The equation

    (d z)² − d β V t² = d α w

has X^o(1) solutions uniformly in those data in our ranges. For a square coefficient factor the nonzero right side. Otherwise elements d z+t√(dβV) in the quadratic integer ring have fixed nonzero norm of polynomial size. Their principal ideals divide the principal ideal of that norm, with X^o(1) choices by degree two and the divisor bound. Each has O(log X) possible generators within the polynomial bounds on both conjugates: in imaginary fields use the bounded unit group, and in real fields the absolute log of a nontrivial unit modulo sign is bounded away from zero uniformly by the integral trace and norm. Thus q≤A+C+B−s.

For e=3,4 let x be the radical exponent at exact multiplicity e. Write v=V t^e using all those primes. After fixing w,d,V the number of solutions is ≤X^(x/2+o(1)) by the [determinant lemma](Determinant.md). Hence q≤A+C+B−x/2 and x≤2U. Each individual prime of multiplicity at least five has exponent at most 1/5 in the limit. In particular no such prime exceeds the affordable threshold q−A−C>2/9.

## Selection

Take a fixed real threshold t₀ slightly above T with t₀<H−B and max(t₀,U+t₀/2)<q−A−C. This is possible by the strict budgets. The items are the whole blocks of multiplicities three and four, each higher prime power separately, and the whole square block last. The cost of an item is its radical exponent. Its gain is its size exponent minus that cost. Every item alone costs strictly less than q−A−C with uniform margin in the limit. If some item gains at least t₀, take it alone. Otherwise accumulate the nonsquare-block items until the gain reaches t₀. Before crossing, the cost is at most t₀/2 since these items have multiplicity at least three. The crossing item costs at most t₀/2 unless it is the final square block, which costs at most U in the limit. The total gain available tends to H−B>t₀, so the selection always succeeds for large X. Apply this rule to actual exponents, subdivide by x,y, and take a further subsequence. Both terms of (1) are strictly below q, a contradiction.
