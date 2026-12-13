# Which Wieferich primes can still affect the fixed-base test?

Fix an integer a≥2. Put L=log n, ℓ=log L and take n sufficiently large. For odd primes p not dividing a write

    d = ordₚ(a),     j = (p−1)/d,     hₚ = vₚ(aᵈ−1).

Thus hₚ is also vₚ(a^(p−1)−1) by lifting the exponent. Call p Wieferich to base a when hₚ≥2. Write Q(m)=m/rad(m).

**Conditional deduction.** Assuming the [single-prime bound](../124/Orders.md) from IR44.2, we obtain

    log Q(aⁿ−1) = ∑ (hₚ−1) log p + Oₐ(n/ℓ),                 (1)

where the sum needs only Wieferich primes satisfying all three restrictions

    d divides n,     n/d ≤ exp(ℓ²),     j > L/ℓ³.

The proof gives the stronger statement that the entire logarithmic mass at primes excluded by the order or index cutoff is Oₐ(n/ℓ), including the first copy of each prime. The order restriction is unconditional. The index restriction uses IR44.2. Independent review is open.

For a=3, the [cubic comparison](../122/Radical.md) therefore reduces, under these inputs, to the sum in (1) being o(n). This criterion is for that family alone. For any fixed odd base it gives a necessary test of the [proposed size bound](../123/Odd.md). In particular, controlling Wieferich primes with a primitive root or with bounded index cannot settle that test.

## Two divisor averages

Give each divisor d of n weight φ(d)/n. These weights sum to one. If q is prime and qʳ divides n, the event qʳ divides n/d has probability exactly 1/qʳ by summing φ over divisors of n/qʳ. Consequently

    E log(n/d) ≤ ∑_{q|n} log q/(q−1) = O(ℓ).                (2)

For q>L the sum is at most L/(L−1) since the product of the distinct prime divisors is at most n. For q≤L sum on dyadic intervals (m,2m] with m a power of two. The product of the primes in each interval divides the central binomial coefficient, at most 4ᵐ, and q−1≥m. Each interval therefore costs at most log 4.

The same upper bound holds when divisors are weighted by d/σ(n), where σ(n)=∑_{d|n}d. In fact, in the variable t=n/d this distribution is proportional to 1/t. The sum of 1/t over t divisible by qʳ is at most q⁻ʳ times the total by removing qʳ. By Markov's inequality at least half the weight lies at log t≤Cℓ for a suitable absolute C. Thus

    σ(n)/(2n) ≤ ∑_{t≤exp(Cℓ)} 1/t ≤ 1+Cℓ.                 (3)

These bounds account for exponents n with many divisors.

## Removing orders and indices

All odd primes of order d contribute their full initial powers p^hₚ to Φ_d(a). Indeed they divide aᵈ−1 and none of its factors indexed by proper divisors. Since all the cyclotomic roots have modulus one, log Φ_d(a)≤φ(d) log(a+1). By (2) the contribution from n/d>exp(ℓ²) is Oₐ(n/ℓ).

For the remaining d, log d≥L−ℓ². The [multiplicity estimate](../124/Orders.md) at exponent d gives hₚ≪ₐdℓ/L² uniformly. At most L/ℓ³ candidate primes have j≤L/ℓ³ for each d, because p=1+jd. Each has log p≤2L. Hence these indices contribute at most

    Oₐ(∑_{d|n} (L/ℓ³) (dℓ/L²) L) = Oₐ(n/ℓ)

by (3). More generally any index cutoff o(L/ℓ²) costs o(n).

For p odd with d dividing n, lifting the exponent gives vₚ(aⁿ−1)=hₚ+vₚ(n), since p does not divide d. The extra terms sum to at most log n. At two, even a gives no contribution and odd a gives at most v₂(a²−1)+v₂(n) copies. This proves (1).

## A consequence for a possible counterexample

If the fixed-base radical estimate fails by δn along a subsequence, then for all sufficiently large exponents on that subsequence some retained order d has

    ∑_{ordₚ(a)=d, j>L/ℓ³} (hₚ−1) log p ≥ (δ/2) φ(d).

Otherwise summing over d gives a contradiction by (1) and ∑φ(d)=n. This is a necessary concentration at an individual order. A single such order need not contribute a positive fraction of n.

[Lean](../../formal/OrderWindow.lean) checks the finite slot count and a natural-weight cutoff inequality. The [exact examples](check.py) test both divisor distributions, the lifting terms and the partition of anomalous primes. They do not establish the asymptotic estimate.
