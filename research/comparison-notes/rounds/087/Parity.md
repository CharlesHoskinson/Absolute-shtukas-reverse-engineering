# A second barrier via odd relative degree

Local deduction pending review. Let F be any totally real field and α a nonzero algebraic integer with m=[F(α):F]. If the logarithm h of its house is below 1/(16m²), then either α=±1 or its minimal polynomial over F is reciprocal of even degree. This needs no involution on the extension.

Write P(X)=∏(X−z_i) over each embedding of F. Its constant coefficient c is integral and totally real with |c|≤exp(mh)≤exp(1/16) at every embedding. Thus 0<c²<2 everywhere and the norm of c²−1 vanishes. Hence c=±1. At each embedding, every root has modulus between exp(−(m−1)h) and exp(h), by the product.
Put t_i=log |z_i|. The sum is zero and the positive part sums to at most mh. Hence Σ |t_i|≤2mh. Compare P and c^(−1)X^m P(1/X). Their roots can be enumerated as conjugates of z_i and inverses of z_i respectively, since the coefficient field is real. For 1≤j≤m their j-th power sums differ in absolute value by at most

    Σ |conj(z_i)^j−z_i^(−j)| = Σ |exp(j t_i)−exp(−j t_i)|
        ≤ 4j Σ |t_i| ≤ 8m²h < 1.

Indeed |j t_i|≤m²h<1/16, and the derivative of exp is below two there. Both power sums are integral elements of F since c is a unit. Their difference therefore vanishes by the norm at all embeddings. Newton identities in characteristic zero determine the two monic polynomials from these m power sums. Inversion permutes their distinct roots, so odd degree forces a fixed point ±1. Irreducibility then forces m=1. In even degree with m>1 every root pairs with a distinct inverse and c=1.

For the [fields F_p](Barrier.md), let L contain F_p with odd relative degree b. For every tower generator m divides b. The base-change argument of Barrier produces a generator of relative tower degree ≥p that is not a root of unity. Applying the preceding lemma gives

    max_i r_i h_□(θ_i) ≥ p/(16 b²).

In particular a polylogarithmic bound as p grows is impossible even for odd b≤p^(1/2−η) with any fixed η>0. This is independent of the CM restriction. For bounded even b, any such attempt at a sublinear cost forces the large noncyclotomic generator to have an even reciprocal polynomial over F_p. The fixed-point argument fails already for X²+1 over Q, where both roots have house one and neither is fixed. This necessary condition provides no construction in even degree.
