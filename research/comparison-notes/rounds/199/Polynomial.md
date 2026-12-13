# A polynomial test for all lifts in a short interval

Use the [AHE14 grid and physical metric](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) on the primitive high-dyadic family. This is a local deduction for H-004, pending review. It addresses the competing lifts of [round 198](../198/Selection.md) without choosing a denominator.

Write F=H f(L/H), A=4KKc/π and S=A|F−u|/H. Take an integer z within one of F. A proposed small lift is an integer x=u−z with |x|≤X, where X≥1 is a chosen radius. For example, S<σ implies |x|<1+Hσ/A.

## The test

Choose a gap G among L,R,H. Put a=L for G=R and a=0 otherwise. Every prime of G divides u−a, by the actual grid. One can also take any product of the gaps, combining the choices of a modulo the individual gaps by CRT. Write w=z−a and for positive k put

    T_k(G) = ∏_{p^e ∥ G} p^min(k,e).

Choose a nonzero integer polynomial P of degree below d, with d>k, such that the coefficients of degrees 0 through k−1 in P(y−w) vanish modulo G. Write W=Σ |P_i| X^i in the original coordinates. For every admissible lift in the interval,

    P(x)=0    or    T_k(G) ≤ W.

Indeed P(x) is a sum of a multiple of G and a multiple of (u−a)^k. Thus even gcd(G,(u−a)^k) divides P(x). Its lower bound T_k(G) accounts for each multiplicity once up to depth k. The size bound follows from the triangle inequality. In particular if P has no root modulo some integer ≥2, any lift in the interval forces

    D^(k+1) | G,     D ≥ (G/W)^(1/(k+1)),

by taking D=∏ p^floor(e/(k+1)). The inequality follows from (k+1)floor(e/(k+1))≥max(e−k,0).

The test needs no factorization of G. One may check integer roots directly when modular exclusion fails. To check the full grid on a candidate without factoring, the condition rad(G) | v is equivalent to G | v^bitlength(G), and one imposes the additional effective dyadic modulus separately. A true small lift could itself be an integer root. The polynomial argument cannot discard that alternative.

## A uniform bound for the list of candidates

There exists a polynomial as above with

    W ≤ d G^(k/d) X^((d−1)/2).

Set B=G^(k/d) X^((d−1)/2). Vary the ith coefficient over the integers from 0 through floor(B/X^i). The product of their counts strictly exceeds G^k. Two polynomials agree on the k translated residues, and their nonzero difference works. Thus, whenever T_k(G)>dB, all admissible lifts in the interval occur among at most d−1 explicit integer roots. This proof concerns existence and list size. Lattice reduction is a way to search for a suitable polynomial. Its output is checked directly.

For example, consider a hypothetical sequence with S≤H^(−1+o(1)). Then one can take X=H^o(1) since A≥1. Fix k and any ε>0. For each of the three individual gaps take d>max(k,2k/ε). For large H either a lift appears on one of the three lists or all three gaps have T_k(G)≤H^ε. The latter forces most of the logarithmic mass of each gap comparable to H into exponents above k when ε is small. Small radical and genuine integer roots remain open alternatives. This reduction gives no uniform degree inequality.

## The selected example

Take L=3^42076, H=157·2^142527 and R=H−L from [the selection check](../198/check.py). The [replay](check.py) uses python-flint 0.9.0 with Arb intervals. Run it from the project root with

    python3 -B rounds/199/check.py

For t=L/H, ℓ=log(16/t) and r=t²/(1−t), the [cusp series](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md) give

    2K/π = 1+t/4 ± r,    2E/π = 1−t/4 ± r,
    2Kc = ℓ+(ℓ−2)t/4 ± ℓr.

Here ± means an interval bound. The normalized ordinary coefficients have absolute value at most one, and the complementary coefficients at most ℓ by the harmonic-number formula. The replay encloses F with radius below 1/4 and rounds the midpoint to z. It proves A>42000. The primes 5, 7817, 72937, 706847 and 875267 divide R. With M equal to their product times 8·157·3, every lift lies in the class of L+9R/5^8 modulo M. The distance of z to that class gives the unconditional bound **S>2^95/H for every lift**.

For a stronger test suppose S<H^(−99/100). Since H<2^142535 we have |x|≤2^1425. Use G=R, X=2^1425, k=5 and d=12. The basis consists of G x^i for i<k and x^(i−k)(x+w)^k for k≤i<d, allowing reduction of coefficients modulo G. Scale column i by X^i. The replay checks the translated residues of the recovered polynomial, W<2^67230 and absence of roots modulo 29. Since R>2^142534, the test forces **D^6 | R with D>2^12550**. This is a necessary condition. The computation did not determine whether such a divisor exists.

The controls include an actual integer root, an altered constant, a valuation where full divisibility fails, and exhaustive evaluation on a small translated grid. The example is a finite certificate. The general list bound and the arithmetic of the remaining roots need independent review.
