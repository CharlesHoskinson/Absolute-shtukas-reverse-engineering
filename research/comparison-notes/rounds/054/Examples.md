# Large degree even under full divisibility

**Local deduction pending review.** Fix c>2/3 and H=floor(exp(c√L)). For all sufficiently large L an integer function of absolute value at most H on {0,…,L} has interpolation degree greater than L/2 and satisfies

    (|i−j|/rad(|i−j|)) divides F(i)−F(j)   for i≠j.

This strengthens the upper example for the growth threshold in [SC4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md). It is an existence result. The functions need not give small normalized differences on any particular triple.

## Counting the residue classes

For each p and k≥2 with p^k≤L, demand equality modulo p^(k−1) across steps of p^k. Telescoping gives the displayed condition and the converse is immediate. The index I of this lattice in the integer vectors satisfies exactly

    log I = ∑_{p,k≥2; p^k≤L} (L+1−p^k) log p.

Indeed the j-th base-p digit, starting at j=0, must be constant on each residue class modulo p^(j+2). These independent digit restrictions count the vectors in the kernel modulo the highest required power. Distinct primes combine by the Chinese remainder theorem. By the prime number theorem and partial summation the k=2 contribution is (2/3+o(1))L^(3/2). Higher powers cost O(L^(4/3) log² L) by direct counting.

One coset contains at least (H+1)^(L+1)/I vectors from the nonnegative box [0,H]^(L+1). Subtract one fixed member. The resulting distinct functions satisfy the divisibility and size bounds, and their log count is at least (c−2/3+o(1))L^(3/2).

## Excluding all degrees up to half the interval

Suppose an integer-valued list has interpolation degree D≤L/2. Write D=4q+r, 0≤r<4. The difference operator

    B(T)=(T−1)(T²−1)²(T³−1),        B(T)^q (T−1)^r

uses at most 8q+r≤L steps. Applied at zero, it gives 12^q times the D-th unit difference by comparing leading coefficients of polynomials. For a nonzero polynomial of exact degree D that difference is a nonzero integer.

On the unit circle put a=sin²(θ/2). Then |B(exp(iθ))|=64a²(1−a)|3−4a|≤9. For a≤3/4 use a(1−a)≤1/4 and a(3−4a)≤9/16. Above 3/4 use a²(1−a)≤9/64 and 4a−3≤1. By Parseval and Cauchy–Schwarz the sum of absolute coefficients of the full operator is at most √(L+1) 9^q 2^r. Hence

    (4/3)^q ≤ H √(L+1) 2^r.

This forces D=O(√L), so all such lists are determined by O(√L) initial values and have log count O(L), including the zero function. Comparing with the coset lower bound proves the result.

For a finite explicit control, the [checker](checks.py) tests the coefficient operator and lattice indices. The asymptotic comparison is written mathematics.
