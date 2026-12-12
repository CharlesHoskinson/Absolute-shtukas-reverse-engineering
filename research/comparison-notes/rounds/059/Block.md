# Exact character lattice and determinant at every prime

**Local deduction pending independent review.** Use the permutation metric and saturated trace dual of [Brox SC3 §§1–5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md). Work first over one F, with B of rank m=N², A=B[w]/(w^N−f), f=f_N(Q), and U_j=w^j B for 1≤j<N. All orders below are normalized separately in each field factor. For λ in B over v in F write e,d for the local ramification index and different exponent of B/F. For each factor i of A over λ write E_i,D_i for the corresponding data of A/B. Use integer-valued orders on each field. Set

    s=j ord_λ(f)/N,   q=floor(s + min_i D_i/E_i),   T=q−s.

Then the coefficient lattice of U_j under multiplication by w^j and its dual under the B/F trace pairing are exactly

    π_λ^{−d−q} O_{B,λ}       and       π_λ^q O_{B,λ}.

Indeed a coefficient x must satisfy E_i(ord_λ x+s+d)+D_i≥0 simultaneously for every i by the different tower. The minimum gives the first integral cutoff. Dualizing contributes the inverse different of B/F, cancelling d. This also handles a reducible binomial, without selecting one preferred root.

We have b(s)=ceil(s)−s ≤ T ≤ b(s)+ord_λ N. For the first inequality, E_i s is integral and D_i≥E_i−1, so floor(s+D_i/E_i)≥ceil(s). For the second, a coefficient of order −q gives an element of the trace dual for A/B. Pair it with the integral element π_λ^ceil(s) w^(−j). The trace of their product has order ord_λ N+ceil(s)−q. At λ away from N the two bounds agree.

## Exact mean and an integral section

Use Δ(B/F) for log relative discriminant divided by m[F:Q]. With sums over all factors and finite primes,

    μ(U_j) = Δ(B/F)/2 + ∑_λ T log Norm(λ)/(m[F:Q]) − (log N)/2.

The determinant of the integers of B has slope −Δ/2 by the trace discriminant. Enlarging by d+q adds Δ and the weighted q sum. The metric multiplies each coordinate by √N times the absolute value of f to the power j/N. The product formula subtracts the weighted s sum. In particular the sign of the remaining half different is positive.

Here is a basis-free witness. In det(U_j) to the power 2N take

    σ = (∧_i w^j b_i)^{⊗2N} / (det(Tr_{B/F}(b_i b_k))^N Norm_{B/F}(f)^{2j})

for any F-basis of B. The change-of-basis determinants cancel. The norm at each archimedean embedding is N^(mN) by the determinant of the embedding matrix. At v take an integral basis of the maximal order locally. The divisor coefficient of σ is

    ∑_{λ|v} f_{λ/v} [2N(d+q) − Nd − 2Ns] = N ∑_{λ|v} f_{λ/v} (d+2T) ≥ 0,

where f_{λ/v} is residue degree. Thus σ is integral. This calculation uses the saturated block, including when the binomial algebra is split.

## Descent and the maximal loss of discriminant

Let ℒ be (11) with U_j in place of U_1, and use all three cubic sheets F/K. Write Δ(F/K) and averages over F with weights [F_α:K]/3. Define

    M_K = deg ℒ − D_K + (log N)/2
        = Δ(F/K) + average_F [Δ(B/F)/2 + ∑_λ T log Norm(λ)/(m[F_α:Q])].

This is the normalized effective divisor of the norm of σ after the twists. More explicitly take power 6mN of ℒ tensored before powering with the different of K/Q, use σ on each factor and the rational section 1 for the ideal twists. The absolute inverse different of F divided by that of K contributes precisely the relative different term. At infinity the resulting norm is N^(3mN).

For j=1 let G(L/K) be [Round 58's change](../058/Result.md) on rebuilding. Then

    M_K − M_L = D_L − D_K − G(L/K) ≥ 0,
    M_K = max_{finite L/K} (D_L − D_K − G(L/K)).

For equality take a finite splitting field of the full étale algebra A over K. Then all relative differents vanish and s is integral since w belongs to the field. The same proof works for each j since the lattice inclusions restrict to any U_j. The identity holds place by place, with coefficients upstairs measured against pulled-back coefficients. This gives an exact formula for the loss at primes over 6N as well. It does not give a height lower bound, since the norm of σ is already fixed and the missing information is the size of its finite divisor.
