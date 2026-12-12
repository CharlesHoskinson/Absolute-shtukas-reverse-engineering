# Sharpness for every extension degree, with actual reduced contacts

Local deduction pending review. For every integer n≥1 there are infinitely many imaginary quadratic points on the three-marked line for which the optimum b_j of [Budget](Budget.md) satisfies

    b_j − g = ½ log p                 (1≤j≤n),
    b_j − g = (2n−j) log p/(2j)     (n≤j≤2n),
    b_j − g = 0                      (j≥2n).

Here p is a growing odd prime, h=n log p+O(1) and δ=n log p+O(1) with an absolute error. Thus **no extension of degree at most n improves the original minimum**. The upper loss δ/(2n) cannot be uniformly reduced in leading coefficient even on quadratic points. This concerns the excess above the degree estimate. The signed cost in the example is negative.

## Construction

Put T=p^n. Choose odd b with 0<b≤T, p∤b, and both 2T−b and 2T+b squarefree. Such b exist for all large p, uniformly in n. Among the M=(T+1)/2 odd candidates each odd prime ℓ excludes at most 2(M/ℓ²+1) by its square. Only ℓ≤√(3T) matter, and Σ_{odd i≥3} i⁻² ≤ 1/9+1/6 by integral comparison. Excluding also at most M/p+1 multiples of p leaves a positive number for large p. The two odd factors are coprime since their gcd divides 4T and 2b.

Let A=4T²−b², z=√(−A), x=z/b, F=ℚ(z). Then A is squarefree and 3 modulo 8. The integer ring is ℤ[(1+z)/2], the different is (z), 2 is inert, and δ=log √A. The integral coordinates [z:b] generate the unit ideal and the maximum of their moduli is √A. Consequently h=log √A. The section f=X−Y has norm 2T/√A.

Above p, z reduces to ±b at distinct split primes. Write P=(p,z−b), α=(z−b)/2. Then (α)=P^(2n) since α is integral of norm T² and the other prime does not divide z−b. The zeros of X are the ramified primes dividing A, each once. The zeros of Y are over b and unramified. Thus

    Γ=(z) rad(b) (2) P,       (f)=(2)P^(2n).

In particular R=½ log(4A rad(b)² p), so g=−R. The possible images of f under integral comparisons are exactly

    (f) I = P^(2n−1)/(A rad(b)) = (α/(A rad(b) p)) · conjugate(P).

Up to a common metric scaling, the Hom lattice is therefore conjugate(P). On an imaginary quadratic field both embedding norms coincide. For a fractional ideal L the excess of log minimum over negative degree is log(shortest modulus)−½ log NL. This is unchanged by scaling and conjugation.

## Exact minima and degree jumps

For 1≤k≤n the shortest modulus in P^k is p^k. The rational integers in the ideal are precisely the multiples of p^k. A nonrational element (a+c z)/2 with |c|≥2 has length ≥√A>T. For |c|=1 its length is at least √A/2>p^(n−1). At k=n use z≡b mod P^n and contraction to the integers. Then a+cb is divisible by T and even, hence divisible by 2T. Thus |a|≥b, giving squared length at least (b²+A)/4=T².

The excess for P^k is therefore k log p/2 up to n. Since P^(2n) is principal, P^k for n≤k≤2n is a scalar multiple of conjugate(P)^(2n−k). The excess decreases symmetrically to zero. Dividing by k and taking the running minimum proves the formulas by the norm and root argument in Budget. The same calculation proves that P has exact class order 2n.

At degree 2n a minimizing extension can be taken by adjoining a 2n-th root of α, since this principalizes P. Its degree is exactly 2n by the strict positivity for all smaller budgets. The index ideal in Budget is trivial, so δ_E−δ≤log(2n), uniformly in p. This last estimate concerns normalized log discriminants, without a claim of complete unramifiedness.

## Direct binary form verification

For 1≤k≤2n, P^k has basis (p^k,α) over ℤ. Both lie in the ideal and their index is p^k since (1,α) is an integral basis. For P₀=p^k the norm form on integers a,c is

    Q(a,c)=P₀²a²−bP₀ac+T²c².

Completing the square gives 2Q≥P₀²a²+T²c² since b²≤T². With both coordinates nonzero this is enough to show Q≥min(P₀²,T²). On either axis the bound follows immediately, with equality for a suitable unit vector. This independently verifies all minima in the period without an estimate of the nearest integer. The [Lean check](../../formal/ExtensionBudget.lean) verifies the norm identity and the mixed-coordinate inequality over the reals under the squared-size hypotheses. It also checks the scalar small-discriminant implication in Budget.
