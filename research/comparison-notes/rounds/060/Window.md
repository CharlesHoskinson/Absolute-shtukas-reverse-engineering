# Many dispersed candidates with an explicit competition threshold

**Local deduction on [IR38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/research/independent/40-gaussian-lifts.md) and [Pandey, Theorem 1.1](https://arxiv.org/abs/2401.13981v3), pending review.** Use IR38's chosen angular zero x_k and the original fixed row J,r,k=2r,P. Set a=P^n and y_k=x_k^(1/r). Instead of a single progression step above a y_k, take

    a y_k + a^(1/5) ≤ b ≤ a y_k + 2 a^(1/5).

Require the original progression and additionally b≡1 modulo every prime of r other than P. This is a single unit class modulo a fixed modulus M on each row, since r is squarefree with primes greater than J, the original class is a unit and b≡1 mod P already. The class can vary with n.

## Counting and sizes

For fixed row as n grows, the number of squarefree b in this interval and class is

    (a^(1/5)/M) ∏_{p∤M}(1−1/p²) + o_row(a^(1/5)).

For fixed cutoff R first exclude p² for primes p≤R outside M by CRT, at cost O_{M,R}(1) endpoint error. To bound the missed tail ignore the progression. On the full interval the count passing the small-prime tests for every p≤R but failing squarefreeness is

    a^(1/5) (∏_{p≤R}(1−1/p²) − 6/π²) + o_row,R(a^(1/5)).

This follows by subtracting the ordinary short-interval asymptotic from the finite sieve as in [Round 50](../050/Short.md). Each admissible class automatically passes the tests at primes of M. Let R grow after n. No uniformity in the row or theorem on short progressions is assumed.

Each of these b gives A=a^r, B=b^r, B₀=b in the [conductor identity](Translation.md). With constants depending on the fixed row, IR38 (12) and the mean value theorem give uniformly

    S₀ ≍ a^(−4/5),      H ≍ a^(2kr),       h_F=kr log a+O_row(1).

Indeed x−x_k is between positive row constants times a^(−4/5). Thus the specified lift is the unique minimizing one unless

    E ≥ c_row a^(9/5)

for some positive row constant. If it fails uniqueness infinitely often on one fixed row then N_E/H≤w S₀/2≪_row a^(−4/5), giving a fixed-exponent abc counterfamily by [Round 59](../059/Hodge.md). This implication makes no assumption about abc.

## Diagonal choice

For any interior target and prescribed Ψ(h) tending to infinity, choose the rows as in IR38. On each row increase n until the bounds above have arbitrarily small relative errors on the log scale and Ψ(h)≥2kr for the whole window. The progression still enforces the original fixed-prime conditions. IR38 §3 applies uniformly since b/a stays bounded above and below, and its algebraic avoidance proof depends only on coprimality and the denominator A. Thus the entire retained packet on each row satisfies the original dispersion, escape and small-lift conclusions on the diagonal. Here h means h_F. The log of the number of distinct triples per packet is (1/5+o(1)) log a. Indeed H strictly increases with b and one can impose log M=o(log a) along the diagonal.

These packets give many examples at nearly the same height with a quantitative threshold for any competing lift. The specified loss divided by h tends to zero. A fixed positive rate for the actual minimum in these packets would require repeated factors at least a^(9/5−o(1)) and the much tighter integer approximation in [the translation test](Translation.md). The constants are absorbed by the choice of n. This leaves sparse exceptional translations unresolved.
