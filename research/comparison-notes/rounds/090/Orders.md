# The remaining cost comes from anomalous orders

Local elementary deduction for the [quadratic test](Quadratic.md). Write b_n² for the maximal square divisor of 4^n+1. For an odd prime ℓ with ord_ℓ(4) even write r_ℓ=ord_ℓ(4)/2. For r≥1 put

    W_r = ∏_{r_ℓ=r} ℓ^floor(v_ℓ(2^(ℓ−1)−1)/2),
    P_n = ∏_{r|n, n/r odd} W_r.

The products are finite since r_ℓ=r forces ℓ|4^r+1. The only primes entering W_r are base-two Wieferich primes, meaning ℓ² divides 2^(ℓ−1)−1. One has the exact divisibilities

    P_n | b_n | P_n · oddpart(n).

Indeed ℓ divides 4^n+1 precisely for n/r_ℓ an odd integer. The order of 2 is then 4r_ℓ, so the lifting-the-exponent identity gives

    v_ℓ(4^n+1) = v_ℓ(4^r+1) + v_ℓ(n)
                = v_ℓ(2^(ℓ−1)−1) + v_ℓ(n).

Here r=r_ℓ divides (ℓ−1)/4. To see the identity directly, for y≡1 modulo ℓ the valuation of y^m−1 is unchanged from y−1 when ℓ∤m by the geometric sum, and grows by exactly one under raising to ℓ by the binomial expansion. Apply to y=2^(4r), using ℓ∤4^r−1 and ℓ∤4^n−1. Taking half floors proves the divisibilities.

Hence the exact condition in Quadratic is Σ_{r|n, n/r odd} log W_r=o(n). In particular log W_r=o(r) is necessary. A sufficient local condition is log W_r=o(φ(2r)), since Σ_{r|n, n/r odd} φ(2r)=n by subtracting the divisors of n from those of 2n. A fixed finite set of anomalous primes contributes O(1) to log P_n uniformly. At n a power of two one has b_n=W_n exactly. These statements do not bound the aggregate contribution from new anomalous primes.

The exact best signed cost at level one differs from log P_n by at most log n + O(1). The order decomposition identifies a necessary arithmetic input for this family. It proves neither the smallness of that input nor sufficiency for general P0.
