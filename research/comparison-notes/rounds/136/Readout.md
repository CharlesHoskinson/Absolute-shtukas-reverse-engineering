# Recovering a central shift from a transport matrix

[IR77-U, Lemma U](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md) gives congruences between the target transport and helper transports to a precision growing with T. The shifts are fixed before T. This asymmetry puts a lower bound on the complexity of any common rational formula for the shift in terms of the matrix entries. The coefficients of the formula may depend on T and may have arbitrary height.

This is a restriction on an additional readout one might try to construct. Lemma U does not require this readout. In particular its packet decoder uses other data.

## The determinant bound

Fix one channel and write R₀,y₀ for the target and Rᵢ,yᵢ for helpers over a number field F. Take one helper per distinct rational prime ℓᵢ with yᵢ≠y₀. Assume all shifts integral and all matrices integral at every place over these primes, with

    Rᵢ ≡ R₀ mod ℓᵢ^b

at every place over ℓᵢ. Let H₀ and H₁ be the target and joint helper row heights of (U5), and let Y bound the absolute logarithmic heights of the shifts. Put N equal to the number of chosen primes.

Suppose a quotient of polynomials of degree at most m≥1 in the entries of R gives y on this sample, including the target, with nonzero denominator there. Let h be the rank over F of the evaluation matrix of the monomials used by either polynomial, one row per sample. Even allowing the monomials to depend on the sample, we have

    b ∑ᵢ log ℓᵢ − N(2Y+log 2)
      ≤ 2m H₀ + (2h−2)m H₁ + 2hY + log((2h)!).                 (1)

Choose h independent columns of this evaluation matrix. All evaluations of numerator and denominator remain linear combinations of those columns. Denote their rows by vᵢ. In F^(2h) put

    uᵢ = (vᵢ, −yᵢ vᵢ),       w = (0, v₀).

The coefficient vector of the quotient annihilates all uᵢ, including u₀, and pairs nontrivially with w. Take a basis of the uᵢ starting with u₀ and append w. Write Δ for any nonzero square minor using these rows, of size k≤2h. The target row is nonzero because its denominator is nonzero.

For **each** i, replacing w by uᵢ−u₀ makes this same minor zero. This works even if uᵢ was omitted from the basis. Modulo ℓᵢ^b the replacement row is (y₀−yᵢ)w. Thus

    (y₀−yᵢ) Δ ≡ 0 mod ℓᵢ^b.

The dependence is used over F before reduction. No denominator of a basis change enters the congruence. With normalized local weights, the loss at all places above ℓᵢ is at most the height of y₀−yᵢ, bounded by 2Y+log 2. The product formula gives the left side of (1) as a lower bound on the height of Δ. At infinity use the k! terms of the determinant, elsewhere the maximum. Two rows use target monomials, the remaining k−2 use helper monomials, and each monomial has local size bounded by the corresponding positive row bound raised to m. Summing the local estimates proves (1).

## The scales in CP-S05

Suppose the channel has N≥exp(900X) such primes. By (U3) and the choice of b, each b log ℓᵢ≥exp(−410X)TH/2 for sufficiently large T. Equations (U4)–(U5) give Y=O(H), H₀≤ζTH/4 and H₁≤exp(−200X)TH. Consequently for sufficiently large X and then sufficiently large T for the fixed instance,

    m ≤ exp(489X)    implies    m h ≥ exp(690X)/16.               (2)

Indeed otherwise h≤exp(690X), so the factorial and height terms independent of T are uniformly o(TH) in this order of limits. The main lower bound is exp(490X)TH/2. The target contribution is at most (ζ/2)exp(489X)TH, and the helper contribution is less than exp(490X)TH/8. This is incompatible with (1). In particular an affine-over-affine formula using d entries would require d+1≥exp(690X)/16.

The channel hypothesis is essential. [IR77-U §8](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md) supplies many candidate primes. Suppose M≥exp(901X) distinct primes actually have a helper input vector different from the target. Then **at least n/5 channels** each have N≥M/6 such primes with different shifts, so (2) applies to all those channels for large X.

Indeed choose one such helper per prime. For a nonzero difference take a nonzero real or imaginary part in a complex embedding. For that real vector v the [second and fourth moment conditions](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L1904-L1908) give

    n²‖v‖⁴ ≤ |supp(𝒜v)| ∑ⱼ (𝒜v)ⱼ⁴ ≤ |supp(𝒜v)| 3n‖v‖⁴.

Thus at least n/3 channels distinguish the pair. If only d channels see at least M/6 differences, then nM/3≤dM+(n−d)M/6, giving d≥n/5.

A channel with target log house above the helper bound in (U4) automatically distinguishes all its helpers. No distinctness between different helpers is needed. The count concerns distinct primes, never repeated tags.

## What packet separation adds

Under [the cross-label bound](../135/Pivots.md), for fixed instance and sufficiently large certificate primes, different shifts in a channel give different transport matrices whenever exp(−λB)+2 exp(−κB)<1. Thus the shift really is a function of the matrix on the sample. For each T, select one integer linear combination t of the entries that distinguishes the distinct matrices on this sample. One can use coefficients between 0 and (N+1)². The product of the linear forms obtained by pairing the coefficients with all nonzero pairwise differences is a nonzero polynomial of degree less than (N+1)². It cannot vanish on the whole grid, by univariate interpolation in successive variables.

Ordinary interpolation in t now recovers all the shifts. **Every rational recovery formula in this coordinate has degree at least exp(345X)/6** in the same regime. Indeed take powers of t through degree m as features. Then h≤m+1, and (1) holds with both matrix heights enlarged by log(D²(N+1)²), by the triangle inequality and integrality of the coefficients. This enlargement is O_instance(1+log T) by (U6), hence negligible in the proof of (2) for m≤exp(489X). Thus 2m²≥exp(690X)/16 in that range. Higher degrees already satisfy the claim. This applies to every separating combination with this coefficient bound. It does not constrain arbitrary instance-dependent coordinates of unbounded height.

## The linear span alternative

If R₀ is outside the span of all the chosen helpers of dimension d, select d independent helpers and append the target, flattening each matrix to a row. Every nonzero maximal minor is divisible by every ℓᵢ^b, by subtracting Rᵢ from the target row. Hence

    b ∑ᵢ log ℓᵢ ≤ H₀ + d H₁ + log((d+1)!).                     (3)

For the same prime count and scales, either d≥exp(690X)/16 or R₀ belongs to the helper span. In the latter case any expression for R₀ needs at least 4s helpers when the common error plus 4s individual errors is less than one. Indeed on the common good input the target output at each row is separate from the sum of up to 4s−1 other translated packets, by the separator in the pivot argument. Repetitions among the helpers can be grouped. An expression with fewer helpers would annihilate the invertible target on that nonzero input. Equation (1) remains available inside the span, where (3) need not hold.

[Lean](../../formal/HelperSpan.lean) checks local determinant divisibility and the product-of-tests separation implication. The latter says that if each helper is killed by one of several linear tests nonzero on the target, multiplying them separates the target even when no single test does. [Exact checks](check.py) include a dependent helper with a nonintegral basis coefficient and an inside-span example. This local deduction awaits independent review.
