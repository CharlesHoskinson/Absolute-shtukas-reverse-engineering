# Lifting through the square of the total ideal

There is an exact way to eliminate the ambiguity in [the scaling tower](Tower.md). It requires one extra compatibility, expressible before taking the ordinary residue. Distinguish the normal order k from the power of the total ideal.

On the ambient chart of [AKS38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) the total ideal is (p^v f). In coordinate t₀=f/a its square is (p^(2v)t₀²). Form a second tower with the same equations and transitions, replacing p^v tⱼ=0 at every level by

    p^(2v) tⱼ² = 0.

At level zero this is exactly the square of the total ideal together with the same normal truncation. At positive levels this is the square of the chosen equation p^v tⱼ, with the factor p^j of the transition removed before squaring. It is a specified extension of the scaling construction. Pulling back the original square without removing that factor would give a different equation.

**Claim.** A compatible tower of derivatives with prescribed base and root action lifts to this second tower if and only if every Dtⱼ is zero. This includes all normal orders k≥1 and arbitrary root-dependent actions.

Indeed the rectangular basis now has torsion-free coefficients in degrees zero and one, and modules modulo p^(2v) in degrees two through k. Differentiating the moving V equation still gives p^j Dtⱼ=0. Therefore Dt₀=0 and all lifted values are in (tⱼ²). The transition forces p Dt₁=0. Every value killed by p belongs to p^(2v−1)(tⱼ²), so its image at the next level vanishes under tⱼ↦p tⱼ₊₁. Induction gives the same bound at every level. All these values vanish on reduction to the first tower since 2v−1≥v. Conversely the zero choices on the second tower preserve every equation and transition and reduce to the specified first tower. At k=1 the second tower has no coefficient torsion and this proof still applies.

Even without the intervening levels, lifting at one j≤v forces the same vanishing by the bound p^(2v−j)(tⱼ²). This covers every possible first splitting level. For a higher power s≥2 the same argument uses p^(sv)tⱼ^s. If one instead keeps the literal pullback p^((v+j)s)tⱼ^s, the single-level bound p^((v+j)s−j)(tⱼ^s) still suffices. For that statement one only needs the projection onto the first tower and the moving root relation.

Thus a nonzero action detected in [the endpoint tests](Boundary.md) cannot arise by reduction from these derivations on the thickened equation. The canonical one extends even before quotient by any total equation. The [AHE29](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/16-horizontal-cartier-residue-correction.md) ambient derivation provides the starting action at level zero. It does not assert the existence of the scaled comparison on this extra thickening. Requiring the section itself to extend would be a different question. For example, at j=v the first tower is constant, while a section on the thickening must still solve the first-order equations over a torsion-free module. At v=1 and n=2 even the first equation 25 R₁=5 at p=5 is impossible.
