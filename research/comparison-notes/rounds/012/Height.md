# Exact common flat values require superpolynomial height

This is a statement about the [Round 4](../004/Result.md) regular horizontal complement in the three fixed Legendre charts. A rational number u is compared at every prime p≥5 dividing LRH. We also allow any further **fixed finite** exceptional set. Write u=a/v in lowest terms, v>0, and T=max(|a|,Hv). No Archimedean interval restriction is needed.

**Theorem.** For each fixed A>0 there are only finitely many primitive triples L+R=H with a common rational flat value of T≤H^A. The same conclusion holds if exact matching is weakened to a sufficiently large fixed multiple of the local gap depth, depending on A. The cutoff in H is ineffective. For 0<u<H this forces v to exceed every fixed power of H as H tends to infinity through exact matches.

## An auxiliary polynomial

Use weights 1,2,3 on Z,C,D as in [the main note](Result.md). After fixing A, choose a positive integer N with (N+1)²−1>6NA. Put w=6N. The monomials

    Z^(w−2i−3j) C^i D^j,     0≤i,j≤N

are distinct of weight w. Set m=(N+1)²−1. Imposing the vanishing of the first m coefficients on substitution of E₂,E₄,E₆ gives m homogeneous rational equations in m+1 unknowns. Clear denominators of any nonzero solution to obtain an integral polynomial F. The series is nonzero by the argument below. Write r≥m for its actual initial order and b for its nonzero leading integer coefficient. These integers depend only on the chosen polynomial. They can be found by exact coefficient enumeration.

At a tested prime let d be the gap depth. The flat values have the form (λE₂,λ²E₄,λ³E₆) for a unit λ and v_p(q)=2d. Thus matching Z through congruence modulus p^((2r+1)d) gives valuation at least 2rd for F(Z,C,D), with equality at every p not dividing b. This also holds for exact matching. All tested primes are prime to v since the matched coordinate is integral there.

Let B be LRH stripped of the fixed exceptional primes, including 2 and 3. By [Round 1](../001/Result.md), ultimately B>H^(1/2). Applying it again with the prime divisors of b also excluded ensures at least one tested prime outside b. Thus the integer v^w F(Z,C,D) is nonzero. Its absolute value satisfies

    H^r < B^(2r) ≤ |v^w F(Z,C,D)| ≤ C_F T^w.

Indeed |vZ|≤5T, |v²C|≤T², |v³D|≤2T³. Choose N so that m>Aw. This proves the assertion. More sharply B>H^(1−ε) eventually for each ε>0, and one may take any fixed precision multiple greater than 2r. No uniformity in a growing exceptional set is claimed.

## Why the series cannot vanish identically

Here is a direct argument for weighted homogeneous polynomials. No transcendence assertion about values of periods at a specified algebraic point is involved. Let q=exp(−t), t→0⁺, and call an error flat if it is O(t^M) for every fixed M. Put W=2π/t. The divisor sums give

    E₂=−W²+12/t+flat,    E₄=W⁴+flat,    E₆=−W⁶+flat.

For details, write g_k(x)=x^k/(exp(x)−1) for k=1,3,5. The Lambert sum is t^(−k) times the sum of g_k(nt) for n≥1. Euler–Maclaurin gives the integral k! ζ(k+1) divided by t, then −g_k(0)/2 and derivative terms −B_(2j) g_k^(2j−1)(0) t^(2j−1)/(2j)! before the t^(−k) scaling. The integral follows by integrating the exponential series. The remainder after order 2J is O_J(t^(2J−1)) before scaling since every derivative is integrable and the singularity at zero is removable. The odd part of g_k is exactly −x^k/2. Hence the derivative correction after scaling is just B_(k+1)/(2(k+1)), canceling the constant 1 in the normalized Eisenstein series. The value at zero contributes only for k=1. Using ζ(2)=π²/6, ζ(4)=π⁴/90, ζ(6)=π⁶/945 gives the displayed formulas.

A formal identity is analytic on 0<q<1 by absolute convergence. Dividing by W^(2w) in a homogeneous identity shows F(−1+3t/π²,1,−1) is flat. As a polynomial in t it vanishes identically. Reduce F modulo D²−C³, leaving D-degree at most one. For each power of Z the weight determines uniquely the remaining exponents of C and D, since the parity fixes the exponent of D. Evaluation at C=1,D=−1 therefore forces the remainder to be zero. But E₆²−E₄³ starts with −1728q, so cancellation in the power series domain gives a lower weight relation. Iterating is impossible for a nonzero polynomial.

## Boundary

This obstructs a simultaneous rational complement of controlled height under a specified horizontal transport law. An adelic family of unrelated local lines avoids the hypothesis. It does not prove an independent real degree bound, disprove an absolute shtuka or assert anything about unpublished constructions.

## Finite precision examples

[auxiliary.py](auxiliary.py) checks the coefficient matrix through degree m modulo 1000000007. [Full ranks source](auxiliary.py) for N=1 through 8 imply that r=m is attainable over the rationals in these eight cases. In particular N=8 has w=48 and r=80. Taking B>H^(1−ε) with ε small gives finiteness for T≤H^A for each A<10/3 at precision 161d, including each interior denominator bound v≤H^α with α<7/3. The general proof requires no assumption that these matrices always have full rank.
