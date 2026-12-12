# The full signed odd-row moment at the marked cusp

## Claim and scope

Use the finite raw g-moments in [AP34b, proof of (34.1)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md), at the marked depth-one root channel of AP171 with k=4. In the common split generic frame and Tate basis of [Moment.md](Moment.md), all four positive-bottom coordinates of

    G_(M,4)^+ − G_(M,4)^−

have order M and together they are linearly independent in L×/(L×)^M. The top-only coordinate vanishes there. This is a test on the actual finite raw g-moment, including the factor two, all positive odd indices and both signs. It is unchanged by scaling by a 5-adic unit. The proof works at M=5,25 and on the corresponding generic radical fields at M=5^n for every n≥1. At larger n this statement concerns generic moments only. It does not identify a finite integral realization of the rational Kings class, nor does it assert an equality after adding other channels or reference terms.

## The shift on all rows at once

Use c=rU with c^M=t=5u, σc=ζc and L/F abelian as in Moment.md. For positive odd ℓ let

    x_(ℓ,ε,i)=1−ε c^ℓ ζ^i,    d_(ℓ,ε)=1−ε t^ℓ,
    H_(ℓ,ε,j)=∏_(i=0)^(M−1) x_(ℓ,ε,i)^(i^j).

At j=0 take all exponents one. In the split frame the point V=εU^ℓ ζ^i has η=ζ^(4i) with no dependence on the sign. Its top is 2ℓ even when a wrap is necessary. Therefore the jth Kummer coordinate of the signed sum is

    B_j = C_j Σ_(ℓ odd, ε=±1) ε ℓ^(4−j) [H_(ℓ,ε,j)],
    C_j = 2 binom(4,j) 2^(4−j) 4^j.

We use additive notation in the quotient. All C_j are units modulo 5. The sum can be truncated at any odd bound containing every ℓ with ℓ/M≤n+1/4, by the convergent root test of AP34b. Take one such finite initial set throughout. Every d_(ℓ,ε) is an Mth power in L by the principal-unit argument in [Rank.md](Rank.md), so B₀=0.

On the coordinates, Δ=σ−1 replaces the polynomial i^j by (i−ℓ)^j−i^j modulo M. This uses σζ=ζ and is valid even when 5 divides ℓ. Thus Δ^j B_j=0 for j>0 and

    Δ^(j−1) B_j = C_j (−1)^(j−1) j! [H],
    H=∏_(ℓ odd, ε=±1) H_(ℓ,ε,1)^(ε ℓ³).

The same H occurs for all four indices. In fact the last formula has no omitted constant contribution since all d terms vanish.

## No cancellation in the first moment

Write K=F(c). For each first moment the exact shift, accounting for wraps of the indices, has the form

    σ H_(ℓ,ε,1) / H_(ℓ,ε,1) = Q_(ℓ,ε)^M / d_(ℓ,ε)^ℓ,   Q_(ℓ,ε)∈K×.

Indeed the new exponent minus the old one is −ℓ plus M times an integer for every factor. Multiplying yields

    σH/H = Q^M / d,    d=∏_(ℓ odd) ((1−t^ℓ)/(1+t^ℓ))^(ℓ⁴),     Q∈K×.

All ℓ≥3 factors are 1 modulo 125. The first gives d≡1−2t modulo 25, hence ord₅(d−1)=1. As in Moment.md, the valuation of t and this principal-unit test make d and t independent modulo fifth powers in F. No fifth root of d is in K. If H=y⁵ in L, the abelian argument forces σy/y∈K, giving a fifth root Q^(M/5)/(σy/y) of d in K. This contradiction proves order M for [H]. Applying the highest required power of Δ to a putative relation among B₁ through B₄ proves independence.

In particular the full raw signed finite trace detects an obstruction to setting every positive moment to zero. The same conclusion holds for its ordinary finite supported sum whenever the AP177 transfer and the specified finite truncation are used, by functoriality of total integration. Vanishing of omitted generic terms does not prove their vanishing as supported classes. This argument does not determine the order of AP176's overlap cup.
