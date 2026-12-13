# Every order can carry a large repeated prime in strict deficit

Local deduction for H-004, pending independent review. This refutes a universal sparsity assumption suggested by [round 207](../207/Orders.md). Its conditional theorem stands. No failure of the Hodge lower bound is shown.

## Statement

Let g run through products of the odd primes up to an increasing bound, omitting 11. Fix σ=1 or −1. There are primitive triples with

    A>B>1,   C=A^g−σ B^g,   H=max(A^g,C),   X=log H,

where neither base is a perfect power. The even term C has valuation one for the difference and two for the sum. For **each** d|g in the difference case, or **each** d=2e with e|g in the sum case, there is a distinct prime p_d with

    p_d > Y(g²),   ord_{p_d}(A/B)=d,   v_{p_d}(C)=r,
    r=(log X)^(1−o(1)) → ∞.

Here Y is the cutoff in round 207. In the bounded reference fields of [AHE34–35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md),

    exp(n̄) rd(K) / exp(2h_F) ≤ X^(−1+o(1)),     exp(s_K) ≤ X^(−1+o(1)).

The number of orders is 2^ω(g), greater than every fixed power of log g eventually by the prime number theorem. Omitting 11 does not affect the reciprocal mass condition in round 207. Thus even on strict deficits that condition does not force sparsity. The named large primes together account for only o(log X) of log C. A proof based on their **total logarithmic contribution** could still succeed.

## Congruences for a fixed g

Choose distinct primes p_d exceeding max(17,2g,Y(g²)) with p_d≡1 mod 2g. For an elementary supply take an integer divisible by all excluded primes and by 2g, and sufficiently large that its 2g-th cyclotomic value exceeds one. A prime divisor is outside the excluded list by the constant term one. Its order is 2g by the primitive factor calculation in round 207.

Take a large depth j at 11 and a positive r. Put

    D=8 ∏_d (p_d−1)p_d^r,    J=v₁₁(5^D−1).

J is fixed as r varies since every p_d differs from 11 and 10 divides D. For each p=p_d choose ζ of order d modulo p^(r+1) reducing to order d modulo p. For example raise a primitive root modulo p to (p−1)p^r/d. Its d-th power is one by Euler's theorem and its reduction has order d. Thus ζ^g=σ modulo p^(r+1), using uniqueness of the involution for odd prime powers.

Take the least positive CRT solution t to

    t≡3 mod 8,     t≡7 mod 49,     t≡1 mod 255,
    t≡17σ mod 11^J,     t≡17ζ(1+p^r) mod p^(r+1) for each p.

Write A=t 3^n, B=17·5^m, with n,m positive multiples of D. Coprimality holds by construction, and 7 and 17 occur to exponent one in A and B respectively. The two-adic claim follows from A≡3, B≡1 modulo eight. For each p the ratio is ζ(1+p^r) modulo p^(r+1), so its g-th power is σ(1+g p^r) there. This proves the exact depth since p does not divide g. Equivalently one can use the [Lean lifting calculation](../../formal/ForcedOrders.lean) at d for a difference and at d/2 for a sum.

For j>J+1 choose m₀ divisible by D such that

    t/(17·5^m₀) ≡ σ(1+11^(j−1)) mod 11^j.

Indeed the requested power of 5 is one modulo 11^J and 5^D generates that subgroup by lifting the exponent. We now move (0,m₀) without changing this ratio modulo 11^j. As 11 does not divide g, the resulting valuation v₁₁(C) is exactly j−1.

## Choosing the scale

Use the lattice method of [round 11](../011/Result.md) and [round 202](../202/Pair.md). Let Λ_j consist of integer pairs (x,y) with 3^(10x)≡5^(10y) modulo 11^j. A shortest nonzero vector u_j has length ≤√(2·11^j) by pigeonholing a square of integer points. Infinitely often u_j and u_{j+1} are independent. Otherwise the late vectors all lie along one primitive integer direction (x,y). Its rational ratio 3^(10x)/5^(10y) differs from one and is one modulo 11. Lifting the exponent forces any nonzero multiplier entering Λ_j to have magnitude at least 11^(j−O(1)), contradicting the length estimate.

At these changes put R=floor(11^(j/2)). Round the displacement from (0,m₀) to (400DR,100DR) in the real basis 10D u_j, 10D u_{j+1}. The coordinate error is at most 5D times the sum of the two lengths, below 40DR for large j. Thus n,m are positive multiples of D with n>2m, both comparable to DR. The ratio at 11 is unchanged. In particular A>B and X is comparable to gDR once log t is negligible relative to DR.

For each successive g fix all its primes first, then take j arbitrarily large at a change, with

    r=floor(j/(log j)²),   log g + log D + log t + r Σ_d log p_d ≤ j/log j.

This is possible since the left side is O_g(1+r). Consequently log X=(j/2)log 11+o(j), which gives the claimed r and the negligible contribution of the designated primes.

## Field cost

We have rad(ABC) ≤ 255t C/11^(j−2) by retaining only the saving at 11. AHE5 and the [period bound](../011/Result.md) give exp(2h_F) ≫ H/(1+X), while AHE35 gives exp(n̄)≤rad_odd(ABC). The root discriminant is below 2^80. Hence the charged ratio is at most

    2^100 (1+X) 255t / 11^(j−2) = X^(−1+o(1)).

The loose constant follows from exp(2h_F)=H/(4π A_period 2^((k+2)/3)) and A_period≤16(1+X). The upper size inequality in AHE35 gives the same bound for the full minimum. A single reference field may be retained on an infinite subsequence since the list is finite.

[The modular replay](check.py) verifies both signs, all orders, exact depths, and the displayed conservative charge estimate on finite instances. It uses 1+g(log t+n log 3) as an upper bound for X. It does not test a lower bound on s_K. The construction leaves the radical of the unprescribed cofactor open.
