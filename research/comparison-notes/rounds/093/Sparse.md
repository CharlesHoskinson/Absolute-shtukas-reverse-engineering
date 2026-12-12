# The best sparse ordinary cost for a quadratic field

> **Proof correction.** The [ramified calculation](../103/SparseRepair.md) supplies the extra digit needed in the upper bound.

Local deduction pending review. Use the marked q-Witt dual and Parseval metric of [IR62 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md). Let F be quadratic, σ its involution and Γ a Galois-invariant reduced ideal. Put I=Γ*, and let l₊ and l₋ be lengths of generators of the rank-one lattices I in the rational and trace-zero directions respectively. Define

* B₊ as the full part of N at primes below Γ.
* B₋ as the full part of N at primes below Γ or ramified in F.

For maps from a Hermitian line of degree h, allowing ordinary finite scalar extension and any nonempty primitive support, the infimum of signed costs satisfies

    | inf L − h − min_± (log l_± − ½ log B_±) | ≤ log 2.       (1)

A single supported conductor in the bad part suffices for the upper bound. In particular arbitrarily large levels prime to the marks and discriminant give no unbounded savings, even with arbitrarily sparse support.

## Remove the unramified twists

Work on the rational group ring, which splits by conductor. For every unmarked unramified p^j exactly dividing N, on the conductor m component act by the field Frobenius to the power j−v_p(m). It is either identity or σ. The product of these involutions is a rational isometry and preserves the trace pairing. At p the factor for p straightens the local unramified order to the coefficient lattice by [QL1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/54-qwitt-refinement-and-limit.md), as in IR62 §5. Other factors preserve it since their conductor decompositions split integrally there. At all remaining primes the same integral splitting and σ-invariance preserve the local lattices. This applies to duals by the pairing. Denote the straightened dual by D.

## Lower bound

Given a nonzero map, apply 1+σ or 1−σ so it survives. This preserves finite integrality and costs at most log 2 at infinity. Fix this sign, B=B_±, M=N/B. In R_N=R_B⊗R_M, every coefficient in R_M of the resulting pure vector, evaluated at any primitive m-th root in the B factor (m divides B), lies in

    (I ∩ F^±) ⊗ ℤ[ζ_m].

Here the assertion concerns lattice elements before extending scalars. At primes away from M it follows from the integral primitive projections of [IR64 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2369d9ad0643d674fef32db5aa43149876b96317/research/independent/66-qwitt-rank.md), since the M decomposition is integrally invertible. At primes of M the coefficient assertion follows from straightening, with one exception for the plus sign. At an unmarked ramified prime the rational coefficient group ring lies in the primal lattice, by the generators with y=1. Testing against its translates forces twice each rational coefficient into ℤ_p. This is precisely the plus part of I locally, since the trace of the ramified quadratic integer ring is ℤ_p for odd p and 2ℤ₂ at two. At odd p the factor two is a unit. This proves the assertion, also after tensoring by a finite integer ring by flatness.

Select one nonzero coefficient and evaluation after splitting the roots in a further finite field. Parseval and coefficient orthogonality bound its norm at each embedding by √B times the norm before selection. The resulting line has degree −log l_± with the ordinary field metric on the coefficient. The product formula gives the lower bound in (1).

## Upper bound

For a generator v of either sign use v times the idempotent e_B=(Σ q_B^i)/B, constant 1 in R_M. Its length is l_±/√B. We show 2v e_B belongs to D. Away from B this follows from straightening or the ordinary ideal at primes away from N, except possibly at unmarked ramified primes of M in the plus case. There v is rational. For any y integral, the trace of v times the coefficient at zero of a q-Witt generator needs to be integral. To see this, at odd ramified p write y=a+bπ with π²=p times a unit. The rational part of y^(p^k) is congruent to a^(p^k) modulo p^k for k≥1 by the binomial expansion (each even i≥2 contributes valuation ≥k−v_p(i)+i/2). Therefore its sequence of rational parts satisfies the successive congruences modulo p^k of a scalar Witt sequence. At ramified two use π=√D₀ for squarefree radicand D₀, so the integer ring is ℤ₂[π]. If D₀ is odd, a alone need not give the congruence. Instead write y^(2^k)=a_k+b_kπ. Then 2^k divides b_k by squaring, and a_{k+1}=a_k²+D₀b_k². For k≥1, a_{k+1}−a_k² is divisible by 2^(2k), giving a_{k+1}≡a_k mod 2^k by induction from k=1 and the difference of squares. Thus twice the rational parts satisfy the required congruences modulo 2^k, including k=1. Explicitly a sequence c_k on layers of order p^(j−k) is the polynomial c_0+Σ_{k=1}^j(c_k−c_{k−1})e_{p^k}, with e the subgroup average of order p^k. The congruences make this integral. V shifts are integral on such polynomials. Pairing with 2v therefore suffices.

At p^j exactly dividing B, evaluation at one of a local generator is p^(j−k)y^(p^k) for 0≤k≤j. The pairing with e_{p^j} divides this by p^j. If marked, y has valuation at least one, so p^k−ek≥1 except possibly at p=e=2, when it is ≥0. Multiplication by 2 covers this loss. If unmarked ramified we are in the minus case. In the same quadratic bases the trace-zero coefficient of y^(p^k) is divisible by p^k. This follows inductively since raising to p multiplies that coefficient by a multiple of p (the final odd-power term contains π^(p−1) for odd p, and squaring at two gives 2ab). Pairing with the minus generator kills the rational part. Other prime factors of B have unit denominator here. This proves integrality. Untwist and map into the rational line obtained, using the product formula and saturation to bound its cost above. This finishes (1).
