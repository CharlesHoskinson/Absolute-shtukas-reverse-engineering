# Internal review of round 009

**Verdict.** The two-sided estimate holds for the constructed lift under the cited inhomogeneous bound. The family forces the full minimum to tend to zero. Its lower estimate does not transfer automatically to that minimum. I found no counterexample to the stated claims.

## Grid and denominators

I checked Brox snapshot 3185b14c, AHE14 in file 07, AHE19 in file 09 and AHE24 in file 13. For the converse take a reduced fraction with 0 < p < q. Since q divides R/d_R, the multiplier R/q is divisible by d_R. The conditions d_L | p and d_H | q−p give d_L | u and d_H | H−u by the construction. Also d_H divides H, so it divides u. Coprimality recovers both product congruences of AHE14, including the power of two. In the forward direction gcd(R,u−L) = gcd(R,H−u) contains d_R, so reduction preserves the claimed divisibilities.

Modulo H, q and L are units. Modulo R, J and H are units. Thus both gcd identities follow by cancellation, giving H/J | q−p and Jq > H. This even excludes simultaneous denominators at most √H.

## Cusp argument

AHE19 uses log(16R/L), whereas the new ℓ is log(16H/L). Their difference is −log(1−t) = O(t), and AHE19's complementary integral expansion already uses log(16/t). Hence both the scale ℓ(1+O(t)) and f = 1/ℓ + O(t) hold. For u ≤ L the lower estimate follows by replacing y with t, since f > t in this cusp. On L < u < H one has ℓ|y−f| = (1+O(t))S. The adjustment y−p/q = t(1−p/q) is uniformly bounded by t.

The nonzero form uses the constant −q and coefficients p times the signed exponents of 16H/L. The bases are supported on 2LH, so the fixed-support inhomogeneous estimate quoted by AHE24 applies with coefficient height O(q log H). I took this transcendence theorem as input. After division by q, the error O(H^(−κ) log H) is negligible under the stated strict inequalities. For q comparable to log H the main term is of order (log H)^(−1−2B). The strict height slack δ > 2η absorbs the O(log log H) correction.

## Lattice and family

The kernel of (n,m) ↦ 3^n 2^(−m) modulo 5q has index 4q by the lifting argument for 2. Clearing denominators gives a difference of nonnegative integer products, nonzero by unique factorization unless both coordinates vanish. Each product is at most 6 raised to the vector length. Thus λ ≥ log(5q)/log 6. The opposite bound λ = O(√q) follows by a square pigeonhole. A shortest vector is primitive in lattice coordinates even if its ambient integer coordinates have a common factor. For a reduced basis with this vector first, rounding costs at most 3λ/4 + 2q/λ in Euclidean distance. Both terms are O(q/log q), uniformly in the target.

Consequently log H/q tends to log(3)/7 + 1/9 and −log(t)/q tends to 1/9. The limiting ratio exceeds 1/4. The exponents are eventually positive with m ≥ 5. Since R is odd and 5q divides R, removing its radical leaves q as a divisor. The remaining conditions are 3 | 9, 8 | 5^j−9 and gcd(9,5^j)=1. The upper estimate follows from |1−9ℓ/q| = O(1/log q) and tℓ exponentially small in q. In particular J > H/q excludes the AHE24 denominator cutoff for this lift for each fixed exponent below one. It does not exclude another lift satisfying that cutoff. Only the upper bound passes to the minimum without more work.

## Reproduction and scope

I reran check.py and tune.py in capped scopes. The first counted 638,152 eligible ordered triples, 48 interior lifts and 24 with L < u < H. I also independently reduced a basis (1,c),(0,4q) for 2^c ≡ 3 modulo 5q and rounded the target for even j from 2 through 20. All ten rounded pairs satisfied the congruence and 7n ≤ 3m, which implies 3^(4n) < 2^(3m). For j = 6 this gave (2201,6007) and for j = 10 it gave (1401992,3774144). The target coordinates used floating arithmetic and the modular and exponent checks used integers. These examples test the construction independently of the sample search. Neither numerical test certifies the asymptotic estimate. SecondShadow.lean supplies conditional algebraic lemmas only. I did not run a build.
