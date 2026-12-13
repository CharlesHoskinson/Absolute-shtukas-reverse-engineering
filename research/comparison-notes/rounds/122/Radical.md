# What the coefficient-one repair requires on the cubic family

Local deduction pending review. Assume the truncated ordinary extension and metric formulas of [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md) with the lattice spacing of [IR31 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6da15034177f61b86dcd07f8b8845a8471bee03e/research/independent/33-exact-hodge-minima.md). We consider the positive conductor slack of [S03 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8967e6f0b6a98127edb47d05a755b91979e27466/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md). The [two-prime examples](../121/Slack.md) show that a logarithmic remainder with coefficient one can fail.

For a positive integer x write Q(x)=x/rad(x). Take **all** positive multiples n of four, including multiples of eight. Set

    D=3ⁿ,   A=(D−1)/2,   B=(D+1)/2,   C=(D²+3)/4,
    L=B³,   R=A³,   H=L+R=DC.

Use the semistable curve of IR30 with gaps L,R. Write h for its Faltings height, s for the log size of its ordinary extension, N for its conductor and b=max(0,log N−2h).

**Proposed equivalence.** The following statements are equivalent.

1. On these curves, for every ε>0 and all sufficiently large n, one has s+b≥−εh.
2. As m runs over all positive integers, log Q(3ᵐ−1)=o(m).
3. The repeated prime factors from base-three Wieferich primes obey the divisor-sum condition below.

This reduces a necessary test for the full-family repair to a specific arithmetic assertion. It does not establish that assertion. Restricting to n≡4 modulo 8 would lose the direct reduction from arbitrary m.

## Why the enlarged family works

For 4 dividing n, D≡1 modulo 16, A is divisible by eight and B≡1 modulo eight. The valuation of A at two need not equal three. All that the minimal model in IR30 needs here is that (L−R−1)/4 and LR/16 are integral, the reduced node at two is (0,0), and AB/4 is even. In fact both model coefficients are even, the reduced tangent cone is Y(Y+X), and the fourth invariant L²+LR+R² is odd. At odd primes A,B,C remain pairwise coprime by the consecutive pair A,B and C=A²−AB+B². Also v₃(C)=1. The same minimality check gives N=rad(ABC). The raw coefficient AB=L−BC is admissible since H−BC=AC, and every prime of D divides C. Thus the IR30 period calculation, unchanged as a function of D, gives

    2h=3 log D+O(1),     exp(s)≤κ/D+O(D⁻³),    κ>0.

In the minimal frame differences of admissible coefficients are divisible by N, by the reduced node congruences. Therefore the corresponding fractions u/H differ by at least 4N/H. The specified lift is at distance O(1/D) from the period target since the metric weight tends to a strictly positive constant. Whenever N/D² tends to infinity, that spacing exceeds twice this distance eventually. The given lift then uniquely minimizes among lifts of the fixed primitive generator and s=−log D+O(1).

## The exact loss

Put T=log Q(ABC). Since ABC is comparable to D⁴,

    log N−2h=log D−T+O(1),
    s+b ≤ −min(T,log D)+O(1).

In particular statement 1 forces T=o(n). Conversely T=o(n) gives N=D^(4−o(1)), so the spacing argument applies, the positive part is eventually active and s+b=−T+O(1). This proves the equivalence of statement 1 with sublinear T.

The key identity is

    8 Q(ABC) = Q(3^(2n)−1) Q(3^(2n−1)+1).

Indeed the arguments on the right are 4AB and 4C/3. The factor four adds two repeated factors of two to AB, but just one to the odd integer C/3. Removing the single three from C leaves Q unchanged. Coprime products multiply Q. The [Lean proof](../../formal/CubicRadical.lean) verifies the radical identity under these arithmetic hypotheses and the implication a∣b ⇒ Q(a)∣Q(b).

For n=4m the integer 3ᵐ−1 divides 3^(2n)−1, so log Q(3ᵐ−1)≤T+log 8. Conversely 3^(2n−1)+1 divides 3^(4n−2)−1. Thus statement 2 bounds T by the sum of two sublinear terms. This proves both directions without invoking abc.

## The remaining primes

For each odd prime ℓ≠3 let dℓ be the order of 3 modulo ℓ. Define

    W(d) = Σ_{dℓ=d} (vℓ(3^(ℓ−1)−1)−1) log ℓ.

The sum is finite because every contributing prime divides 3ᵈ−1. Statement 3 is

    Σ_{d|m} W(d) = o(m).

Indeed, for dℓ dividing m, lifting the exponent gives vℓ(3ᵐ−1)=vℓ(3^(ℓ−1)−1)+vℓ(m), since dℓ divides ℓ−1. The contribution from two to Q is one for odd m and 2^(1+v₂(m)) for even m. Hence the quotient of Q(3ᵐ−1) by exp(Σ W(d)) is a positive integer dividing 2m. This proves the last equivalence. Compare the [base-two calculation](../090/Orders.md) for a different family. A sufficient condition is W(d)=o(φ(d)) by the totient divisor sum. Mere infinitude of ordinary primes does not give this estimate.

## Consequence for simple primitive primes

If the repair holds, then for a set of exponents m of natural density one, there is a prime ℓ of order exactly m for which ℓ² does not divide 3ᵐ−1. Such a prime is non-Wieferich to base three.

To see this, let Φₘ denote the cyclotomic polynomial. Möbius inversion gives log Φₘ(3)=φ(m) log 3+O(1), because Σ |log(1−3^(−j))| converges. Any prime of Φₘ(3) occurring only once in 3ᵐ−1 has order m. Otherwise it would also divide an earlier cyclotomic factor in the product for 3ᵐ−1. All prime powers of multiplicity at least two in that product together divide Q(3ᵐ−1)². Thus if no such simple prime exists, φ(m) log 3≤2 log Q(3ᵐ−1)+O(1). Under statement 2 this forces φ(m)/m to tend to zero on the exceptional set. That set has density zero since the mean of m/φ(m) is bounded by ∏_ℓ(1+1/(ℓ(ℓ−1))), by expanding over squarefree divisors.

[Finite controls](check.py) check the model, the exact factor eight and the exceptional contribution at order five. The period argument, asymptotics and prime-order reduction are written mathematics.
