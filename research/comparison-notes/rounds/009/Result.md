# Round 9. A second denominator at the cusp and an infinite family of small lifts

Use [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), the [AHE19 expansion](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md) and the inhomogeneous Baker–Stewart estimate as stated in [AHE24](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/13-growing-shadow-and-compact-cm-separation.md). The last input is inherited. The new arguments are a change of rational coordinate and a lattice construction. All logarithms are natural.

## Two denominators

On the high-dyadic primitive grid L+R=H, t=L/H, write y=u/H, S=|f(t)−y|/w₀. Suppose L<u<H. Reduce both fractions

    I/J = u/H,      p/q = (u−L)/R,      y = t+(1−t)p/q.

Then q divides R/d_R because d_R divides both R and H−u. Since d_L divides u−L and d_H divides H−u, cancellation by a divisor of R preserves d_L|p and d_H|(q−p). Conversely these three conditions suffice by putting u=L+(R/q)p. There are exact identities

    gcd(H,u) = gcd(H,q−p),      gcd(R,H−u) = gcd(R,J−I).

Indeed qu=pH+(q−p)L and J(H−u)=(J−I)H, with q|R and J|H. Thus H divides J(q−p) and Jq>H. In particular the two small denominator regimes are disjoint for exponents below 1/2.

## A second estimate for the physical norm

Fix κ>0, t≤H^(−κ), and a fixed finite set of primes containing the support of LH. Let ℓ=log(16H/L). AHE19 gives 1/w₀=ℓ(1+O(t)) and f=1/ℓ+O(t). If u≤L then S≥1−O(tℓ), and if u≥H then S>1. Otherwise the identity

    (p/q)ℓ−1 = (y−f)ℓ + (fℓ−1) − t(1−p/q)ℓ

gives |pℓ−q| ≤ C q (S+tℓ). The form cannot vanish by Hermite–Lindemann. Its integer coefficients on 1 and the prime logarithms of 2LH are O(q log H). By the same inhomogeneous bound as AHE24 with this fixed support, for effective B>0,

    S ≥ c q^(−1−B) (log H)^(−B) − C' tℓ.

Thus if q≤H^θ and (1+B)θ<η<min(κ,1), then S≫H^(−η). In particular q≤(log H)^a for fixed a≥0 gives S≫(log H)^(−B−a(1+B)). This controls the full minimum if R/d_R satisfies the same cutoff, or if each uncovered lift is separately controlled. Using h_F = (log H)/2 + O(log log H) as in AHE24 gives log S ≥ −δ h_F − O(1) for 2η<δ<2. This does not cover growing support without further input.

## Small actual lifts with the opposite denominator large

For every sufficiently large even j let q=5^j and p=9. We construct L=3^n, H=2^m, R=H−L with q comparable to log H and

    (log H)^(−1−2B) ≪ S ≪ 1/log log H,      J>H/q.

Here S is the specified lift. Consequently the full minimum tends to zero, though the lower bound for this lift need not pass to that minimum.

Take the lattice of pairs (n,m) in Z² satisfying 3^n=2^m modulo 5q, using inverses for negative powers. Its index is 4q since 2 generates the units modulo 5^(j+1). Indeed 2 has order 4 modulo 5 and 2⁴−1 has valuation one at 5, with each fifth power raising the valuation by one by binomial expansion.

Every nonzero lattice vector has Euclidean length at least c log q. Clearing negative exponents gives a nonzero integer difference of two products of powers of 2 and 3 divisible by 5q, of absolute value at most 6 raised to the length of the vector. The shortest length λ is also O(√q) by pigeonholing integer pairs in a square with more than 4q points. A shortest vector is primitive in the lattice, so it extends to a basis by Bezout in lattice coordinates. Subtract an integer multiple of the first vector from the second to bound its parallel component by λ/2. Its perpendicular component has length 4q/λ by the determinant. Rounding in this basis approximates any real pair within O(q/log q).

Apply this to n₀=q/7, m₀=(n₀ log 3+q/9−log 16)/log 2. Thus n,m are positive and comparable to q, ℓ=q/9+O(q/log q), and t≤H^(−1/4) eventually since (1/9)/(log(3)/7+1/9)>1/4. The lattice ensures 5q|R, hence q|R/d_R. Also d_L=3 divides 9 and d_H=8 divides q−9 since j is even. So u=L+9R/q is admissible. We have S=(1+O(t))|1−9ℓ/q+O(tℓ)|. This proves the upper bound, and the second estimate gives the lower bound with a constant multiple of log H as cutoff. Since J>H/q, the original AHE24 denominator condition fails for every fixed exponent below one eventually. This comparison concerns that sufficient test only.

## Checks and limits

[check.py](check.py) covers all 638,152 eligible ordered triples through H=4096 and checks a simpler family L=1, H=2^(2·3^a), q=3^a, p=1 for six positive even a. In that family the valuation at 3 of H−1 is a+1 by binomial expansion. [tune.py](tune.py) constructs samples by a lifted discrete logarithm. It checks congruences exactly. The floating scores in [tune.txt](tune.txt) measure the normalized logarithm error only. The existence proof uses no numerical scores.

[SecondShadow.lean](../../formal/SecondShadow.lean) checks algebraic steps with explicit hypotheses, including the product bound and error identity. It does not formalize the lattice construction, period estimates or transcendence input. No assertion of novelty or independent global degree inequality follows.

## Independent rational enclosures for the selected lifts

For the four rows j≥4, [certify.py](certify.py) reads only the integers, checks t<ε=2^(−80) and the grid, and bounds ℓ using 40 terms of the atanh series for each log with the geometric tail included. AHE19's complementary series has nonnegative terms with each coefficient of t^i at most ℓ/2 including the logarithm. Thus ℓ/2≤K_c≤ℓ/(2(1−t)). The ordinary integral gives π/2≤K≤π/(2(1−t)). Therefore ℓ≤1/w₀≤ℓ/(1−ε)². With v=9/q and 0<g<t the signed quantity whose absolute value is S satisfies

    1−(v+ε)ℓ/(1−ε)² ≤ 1−(y−g)/w₀ ≤ 1−(v−ε)ℓ.

The [integer endpoints source](certify.py) certify 0.000012692360 ≤ S ≤ 0.000012692361 for n=47001 and m=137107. This gives only the upper endpoint for the full minimum. Run python3 -B rounds/009/certify.py from the project root.
