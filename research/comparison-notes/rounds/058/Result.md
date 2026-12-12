# The change of the SC3 line under field extension

**Local deduction pending independent review.** Fix the construction and permutation metrics of [Brox SC3, §§1–6](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/210d3f6b29e9a9ea9c405e9a4d971d7fd49bd43b/research/independent/second-construction/central.md), especially (6), (7) and (11). Let L/K be a finite extension of number fields, z in K away from 0 and 1, N≥2. Use normalized Arakelov degrees and D_K=log|disc K|/[K:Q]. Put

    G = deg ℒ_{N,L}(z) − deg ℒ_{N,K}(z).

The first line is constructed anew over L. The ordinary pullback of the second has unchanged normalized degree. There is a generically isometric identification at infinity and an inclusion from the pullback to the rebuilt line after clearing rational powers. Its local lengths g_u in units of a uniformizer at u of L satisfy

    G = ∑_u g_u log Norm(u)/[L:Q],     0 ≤ g_u ≤ δ_u,
    0 ≤ G ≤ D_L − D_K,

where δ_u is the exponent of the different of L/K. These bounds include primes over 6N.

## Proof at all finite places

Write F for the full cubic étale K-algebra of (11), B for its division algebra of rank m=N² and A for B[w]/(w^N−f_N). Use integral closures throughout, with a prime on each algebra after extension to L. All arguments can be localized on the factors. Let M be the absolute trace dual of the integers of A. By the different tower, the determinant in (11) including its absolute twist is exactly det over F of the lattice M ∩ U for U=wB. Indeed multiplication by an invertible fractional ideal of F commutes with intersection with an F-subspace.

Write M' for the new absolute trace dual and M₀ for M extended to the integers of F'. Then

    M₀ ⊆ M' ⊆ 𝔇_{F'/F}^{−1} M₀.

For the first inclusion the relative trace from A' to A carries integral elements to integral elements. Apply trace transitivity and stability under the integers of F'. For the second, the order obtained from the integers of A by extending scalars to the integers of F' is inside the normalization. Its relative trace dual is the extended relative trace dual by finite projectivity and base change of the trace matrix. Multiply by the absolute inverse different of F' and use the tower formula. The same order argument for the integers of L extended from K to F shows

    𝔇_{F'/F}^{−1} ⊆ 𝔇_{L/K}^{−1} O_{F'}.

Here the extended order need not be normal. These arguments apply also to split algebras. Flatness over the integers of F preserves the intersection with U. Taking determinants raises the outer ideal bound to m. Norm to L raises the extended L-ideal to the third power. The old norm commutes with this extension even at a nonnormal order, since locally one can choose a generator of the old ideal over the semilocal ring and take the determinant of its multiplication on the generic algebra before or after extension. SC3 divides out the trivial restriction determinant. The embeddings and their product metrics agree under extension. Dividing by 3m proves the assertion, with the global upper bound by the discriminant tower.

## Exact good-prime formula

At u over v away from 6N let e be the ramification index of L/K, δ=δ_u and ω=δ−e+1. Let k=max(0,v(z),v(1−z),−v(z)) with v normalized on K. If k=0 then g_u=δ. For k>0 define

    c=gcd(3,k), C=gcd(3,ek), a=3/c, A₁=3/C,
    b=e A₁/a, h=k/c, r=1+((h−1) mod N).

Then

    g_u = ω + floor((b r−1)/N)/A₁.

In particular zero gain is equivalent to tameness and b r≤N on the boundary. Positive multiples of N have residue N in this convention.

Indeed a and A₁ are the tame cubic indices below and above by SC3 §5, and b is the relative index from F to F'. The different exponent there is

    A₁ δ + A₁−1 − b(a−1) = A₁ ω + b−1.

Contact with D has order h because 3D is the pullback of the boundary. The new order is bh. Split the unramified division algebra étale locally. In the adjusted generator of SC3 §6 the old lattice exponent is ceil(h/N), becoming b ceil(h/N) on pullback. The same adjustment works upstairs since a uniformizer becomes a unit times a b-th power of a uniformizer. Rebuilding gives ceil(bh/N). Thus the absolute lattice gain per coordinate is

    A₁ ω + b−1 + ceil(bh/N) − b ceil(h/N)
      = A₁ ω + floor((b r−1)/N).

For the equality write h=qN+r with 1≤r≤N. The relative residue degrees over u sum to 3/A₁ across the cubic factors. Norm and division by 3m give the formula. Off the boundary both cubic indices are one and the two adjusted exponents vanish, giving δ directly.

## Consequence for descent

A lower bound H for the rebuilt degree gives H−G downstairs. Multiplying the comparison by a scalar preserves the total degree difference by the product formula. More generally an integral nonzero reverse map after taking a common power t must have average log archimedean operator norm at least tG, since the finite divisor of its section of Hom is effective. This does not exclude a different construction supplying independent positivity. See [quadratic applications](Quadratic.md).
