# How much can high multiplicities contribute together?

**Conditional on [IR44.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md), pending independent review.** We use the residue argument of [IR43 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md) with a single modulus for the whole tail. No product-of-valuations estimate is used.

Let u>v≥1 be coprime integers, H=log u, and eₚ the multiplicity of p in u−v. Consider either regime as L tends to infinity.

* **Small support.** L=log H and W=log rad(uv)≤C L for fixed C.
* **Exact powers.** u=aⁿ, v=bⁿ and L=log n, with arbitrary coprime positive a>b.

Put ℓ=log L and k=ceil((1+ℓ⁻¹ᐟ²) H ℓ/L²). Then

    Q = ∏ p^floor(eₚ/k) satisfies log Q ≤ (1+o(1)) L,
    ∑_{eₚ≥k} eₚ log p ≤ (2+o(1)) H ℓ/L.                       (1)

Thus even the combined logarithmic mass of these factors is o(H). For any set of primes T, writing W_T for the sum of log p over p in T dividing u−v,

    ∑_{p in T} eₚ log p ≤ k log Q + (k−1) W_T.                 (2)

Taking all primes gives log rad(u−v) ≥ (1−o(1)) L²/ℓ. Indeed log(u−v) = (1−o(1))H in both regimes. In the first, v close to u requires justification, given below. In the second use u−v≥aⁿ⁻¹.

## The common modulus

Take z=u/v, d=ceil L, α=1/k and β=α sqrt(log d/(αH)). Use rational approximations from below for β and pass to the limit in the bound. For large L we have β≤α. As in [the single-prime calculation](../124/Orders.md), A≤H. Write B for ½ log d plus the right side K₀ of IR44 (3) with H replacing A. Then

    B ≤ sqrt(αH log d) + αH/d + O(log d + α²/β + β)
      ≤ L − (½+o(1)) L/√ℓ.

Here αH≤L²/(ℓ+√ℓ), H≥exp(L) log 2 and log d=ℓ+O(1/L). The second term is O(L/ℓ).

Choose N labels θᵢ with circular spacing at least 2α/d, each with a positive rational wᵢ supported on primes of uv. Write Eᵢₚ=vₚ(wᵢ)−θᵢvₚ(z). Suppose the labels are partitioned into J classes within each of which the sum over p of the ranges of Eᵢₚ weighted by log p is at most D.

**Counting alternative.** Either log Q≤B+D or log(N/(2dJ))≤B+D. Otherwise take B+D<G<log Q sufficiently close to B+D and set R=floor(Q exp(−G)). Sort pairs (i,r), 1≤r≤R, by class and by r wᵢ modulo Q. Each wᵢ is a unit there. Since R≥Q exp(−G)/2 and NR>dJQ, some group contains d distinct labels.

Use λᵢ=rᵢ wᵢ for these labels. At p dividing u−v the common residue gives mₚ≥vₚ(Q), since α eₚ≥floor(eₚ/k). At p dividing uv the minimum is at least minᵢ Eᵢₚ. The real coordinates have absolute values at most R exp(∑ₚ maxᵢ Eᵢₚ log p). The modified norm only decreases the Euclidean norm. Thus the height is at most ½ log d−G+D, contradicting IR44.2.

* For exact powers use θᵢ=is/n, s=ceil(2n/(kd)), 0≤i<N=floor(n/s) and wᵢ=(a/b)^(is). Then J=1, D=0 and s=O(L/ℓ) by H≥n log 2. Hence log(N/(2d))≥L−O(ℓ).
* For small support take θᵢ=2i/(kd), 0≤i<N=floor(kd/2), and round each θᵢvₚ(z) down to form the exponents of wᵢ. Split [−1,0] into M=ceil ℓ intervals of length 1/M with a fixed endpoint convention. Group labels by the interval of each error. Thus D≤W/M and J≤M^r with r the number of primes dividing uv. Since log(r!)≤W, r=O_C(L/ℓ) by using the largest half of the factors. Consequently D+log J=O_C(L log ℓ/ℓ)=o(L/√ℓ) and log(N/(2d))≥L−O(ℓ).

In either case the last circular gap is at least the step. The second alternative fails, proving the first bound of (1). Euclidean division gives e≤k floor(e/k)+k−1, and for e≥k this is at most (2k−1) floor(e/k). Multiply by log p and sum to obtain (1) and (2). [Lean](../../formal/MultiplicityTail.lean) covers the integer inequalities and their natural-weight sum. The real-weight sum follows term by term.

## The real place and the remaining gap

For small support we also have α log(u/(u−v))≤(1+o(1))L. Outside the close case the logarithm is bounded. In the close case let J∞=log(v/(u−v)). Suppose αJ∞≥L. In a largest class, the logs of the positive normalized coordinates wᵢ z^(−θᵢ) lie in an interval of length at most D. Partition this interval into at most 1+D exp(G) pieces of length at most exp(−G), with G=L−L/(4√ℓ). Since N/J>d(1+D exp(G)) for large L, one piece supplies d labels.

Use λᵢ=wᵢ. If V is the largest normalized coordinate, their range is at most V exp(−G). The mean is at most V and the real metric discounts it by exp(−αJ∞)≤exp(−G). Hence the modified norm is at most √(2d) V exp(−G). At primes of u−v the minimum is nonnegative. The errors at primes of uv cost at most D after combining with log V. This forces G≤B+D+½ log 2, a contradiction. Thus log(u/(u−v))≤kL+log 2=o(H), as claimed.

For the [odd support test](../123/Odd.md), take u=x² and v=1. The missing estimate is now precisely

    ∑_{2≤eₚ<k} (eₚ−1) log p = o(H).

Indeed H−log rad(u−v) differs from this sum by the high tail of the repeated part and the real gap, both o(H). The argument leaves even the contribution from multiplicity two uncontrolled. The threshold grows with H.
