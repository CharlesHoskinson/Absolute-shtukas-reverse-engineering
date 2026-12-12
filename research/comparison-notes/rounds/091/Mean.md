# A mixed quadratic extension resolves the round 87 presentation test

Local deduction from [IR67 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1466e8e37618bf9b817e03c47460681a7c5e824e/research/independent/69-mean-height.md) and the [round 87 family](../087/Barrier.md). The following statement bounds the displayed field cost. Diophantine applications retain all IR67 hypotheses.

Let x be a root of C_p−3S_p for a prime p≥5. As proved locally in round 87, F=Q(x) has degree p, one conjugate x₀ in (2,4) and all others in (−2,2). Put z+z⁻¹=x and L=Q(z). The discriminant x²−4 is negative at some real embedding, so L/F has degree two. It has precisely two real embeddings. Here z is a unit and the only conjugate of modulus above one is z₀=(x₀+√(x₀²−4))/2<4. Thus

    [L:Q] h(z)=log z₀<log 4,    δ_L≤log(2p)+2 log 4.

For the second estimate evaluate the power basis at all conjugates. Each row has norm at most √(2p) max(1,|σz|)^(2p−1). Apply Hadamard, square, and use that the field discriminant divides the polynomial discriminant. Therefore the single step adjoining z gives **O(log³ p)** in the first cost of IR67. More generally the same construction for any totally real integral generator x of degree d with some conjugate in (−2,2) gives a degree 2d field, with 2d h(z)=Σ_{|σx|>2} arcosh(|σx|/2) and δ_L≤log(2d)+2·(2d h(z)). It suffices to bound this sum.

There is no conflict with the earlier cost barriers. L is neither CM nor totally real, its relative degree is even, and the real embedding fraction is 1/p. In the new presentation the old house cost is still linear: at x=3 one has C_p/S_p=√5·(1+z_*^(−2p))/(1−z_*^(−2p))<3 for z_*=(3+√5)/2, hence x₀>3. The full projective height of the tuple is log z₀ since z is a unit. The average ratio height is at most 2h(z).

## Why a totally real tower cannot do the same job

For p≡11 modulo 336, the [group argument](../087/Projective.md) forces a noncyclic step of degree r≥p even in an arbitrary auxiliary tower. If its field is totally real, each conjugate has at most two relative conjugates in its own pair of signs. The other ordered ratios have height at least c=log(3√3/2)/4 by the product formula of IR61 §7. Hence rψ≥(r−2)c and rh(θ)≥(r−2)c/2. The cyclic discount does not apply. Thus the new example separates the optimized costs in totally real towers from the cost attainable already by a quadratic mixed extension. No general-field bound is inferred.
