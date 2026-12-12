# A necessary ramification cost, sharp in relative degree two

Local proof pending review. Use [round 96](../096/Sharp.md) with parameter n≥2, large odd prime p, T=p^n and A=4T²−b². Let E/F have degree k<p and allow **all** ramification. Write D' for the relative different divided by the product of w^(e−1) at marked places, as in IR68b (14). Set J=N_{E/F}D', χ=log NJ/(2k). For a nonzero integral comparison into the recomputed target write

    s = log ‖u‖_max + χ − g ≥ 0.

Then at least one of the following holds:

    s ≥ log p/(2k),            χ+s ≥ log(A/(4p^k))/(2k).             (1)

Consequently for fixed k and growing n the second alternative costs approximately δ/k for small s. For k=2, n≥2 fixed and p growing, its leading term is (n−1) log p/2. We attain this up to an absolute constant with s=0 on a subfamily.

## Lower bound

The original Hom ideal B has class P⁻¹ for P=(p,z−b). Absorb a scalar in the frame and take B=P⁻¹. The recomputed Hom lattice is B O_E (D')⁻¹ in that frame. For the coefficient t of u its zero ideal upstairs is (t)B⁻¹ D'. Write Z for its ideal norm down to F. Then log NZ≤2ks by the degree formula and [Z]=[P]^k[J]. Hence J conjugate(Z) P^k is principal, say (a), with a integral.

Only P is marked above p. At the conjugate prime the extension is tame since k<p, so its exponent in J is Σ f_w(e_w−1)≤k−1. If a is rational then (a) contains the conjugate prime as a factor at least k times, and Z must be divisible by P. This gives the first bound. Otherwise |a|²≥A/4 in the imaginary quadratic integer ring. Since |a|²=NJ·NZ·p^k the second follows. The argument uses the norm of the section and does not presume trace zero.

## Attainment

Take b≡1 mod 4 in [1,T] and write

    L=p^(2n−2)+16p²,     U=L−4b,    α=(z−b)/2,    a=α+4p².

Choose b so that U is coprime to pL(L²−64T²) with 2T±b and U all squarefree. Existence for every fixed n≥2 and all sufficiently large primes p is proved below. Now a has norm p²U and lies in P². Thus J=(a)P⁻² is an integral squarefree ideal of norm U. It avoids p, b, 2 and A by the coprimality assumptions. It avoids both primes over p because U≡−4b mod p. The congruence

    (α+1)²=(2−b)α+1−T² ≡ a mod 4

shows that E=F(√a) is unramified at two, since a is a unit there. Its odd ramification is exactly J, by the valuations of (a). In particular it is unramified at all marked places. It has degree two since U>1. Its relative different squares to J O_E. Therefore the coefficient 1/√a generates P⁻¹ O_E (D')⁻¹. The two complex norms of the frame coincide and the four absolute values of √a agree. Hence s=0 exactly. Now χ=¼ log U=(n−1) log p/2+O(1) uniformly since U is between constant multiples of p^(2n−2).

## The three squarefree values

Let H be the odd radical of pL(L²−64T²). This is nonzero for large p since L±8T=(p^(n−1)±4p)². With n fixed it is polynomially bounded in p. Put W=∏_{ℓ|H}(1−1/ℓ). Both W⁻¹ and 2^ω(H) are p^o(1), by the factorial lower bound for a product of distinct primes. At each prime ℓ of H exclude the single class 4b≡L mod ℓ. This ensures p∤b, and excludes any prime common to U and either b or 2T±b. Counting by inclusion-exclusion on H gives TW/4+O(2^ω(H)) eligible b before the squarefree restrictions. For primes of H other than p, if the prime divides L then U is a unit, but a factor 2T±b may still vanish. In general a vanishing form modulo ℓ² specifies one residue class. If this class avoids the excluded residue modulo ℓ, its count is at most

    TW/(4ℓ²) · (1−1/ℓ)⁻¹ + O(2^ω(H))

by omitting ℓ from H in the inclusion-exclusion. A class reducing to the excluded residue contributes zero. At primes outside H the same upper bound works without the inverse factor. No form is even. The loss fraction in the main term is at most

    3 Σ_{odd j≥3} 1/(j(j−1)) < 1.

Indeed the first two terms are 1/6 and 1/20, and the remaining sum is at most ½∫₅^∞ dx/(x(x−1)) = ½ log(5/4). The latter is less than 7/60 by the alternating expansion through the cubic term. The errors sum to O_n(p^(n−1) 2^ω(H)) since the largest possible square divisor has base O(p^(n−1)). This is o(TW). Positive choices therefore remain.
