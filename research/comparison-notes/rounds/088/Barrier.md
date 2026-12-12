# Bounded ramification blocks the CM escape

Local argument pending independent review. Take the **original** F=F_p of [round 87](../087/Barrier.md) with p≡11 modulo 336. For any auxiliary L containing F put b=[L:F]. Every presentation of L has a noncyclic step E/K, r=[E:K]≥p, whose relative normal closure is nonsolvable. For every generator of that step, with η the IR61 projective height,

    L totally real or CM    ⇒    rη ≥ p log(2)/(18 b³).

In particular a bounded CM enlargement cannot reproduce the [new family's saving](Escape.md). The statement covers arbitrary tower lengths and allows nonintegral generators. More generally it suffices that E be contained in a CM field.

## Ramification

Every ramification index of F over Q is ≤3. It suffices to bound root multiplicities in the reduction of the defining monic f=C_p−3S_p. Indeed each local factor over Q_ℓ has integral coefficients and reduces to a power of a single irreducible by Hensel factorization. The residue degree of this irreducible divides the field residue degree, so its multiplicity is at least the ramification index. This argument allows index divisors.

For odd ℓ a root of f cannot annihilate S_p by C_p²+(4−X²)S_p²=4. The exact polynomial identity

    (4−X²) f' = (p(13−X²)−3X) S_p + 3p f

follows by differentiating the Chebyshev expressions. If a root has multiplicity m, the right side after subtracting 3p f must vanish to order at least m−1. The quadratic is not identically zero even at ℓ=p or 3 since p≠3. Thus m≤3. In characteristic two C_p=X S_p by the recurrence. Substituting X=z+1/z gives S_p=(z^p−z^(−p))/(z−1/z). Each inverse pair of nonidentity p-th roots gives a double zero since the numerator is z^(−p)(z^p−1)² and the change of variable has nonzero derivative there. These account for degree p−1. Multiplication by X+1 gives multiplicity at most three.

## The large step

In the [prime-degree argument](../087/Projective.md) use the first subgroup whose image loses N. In the preceding subgroup the preimage of N acts on the step cosets. The kernel of the full coset action maps into the smaller image and its image is normal in the preceding image. Its intersection with N is trivial by simplicity. Hence the coset group has N as a quotient of a subgroup. This group is the relative normal closure group, so the step is nonsolvable. Write k=[K:Q]≤b.

Let θ_i be the r relative conjugates of the generator. Some ratio t=θ_i/θ_j is not a root of unity. Otherwise some common positive power of the generator lies in K, and the normal closure is inside a radical extension after adjoining roots of unity, hence solvable. Each ratio has absolute height ≤η.

## CM comparison

In a CM normal closure, complex conjugation commutes with every embedding. If η<log(3√3/2)/8, then each ratio t satisfies t times its complex conjugate equal to one. Indeed this product is totally positive of height ≤2η, and the real estimate of IR61 §7 on the product excludes every value other than one. The same reasoning works in a totally real closure. As a result each archimedean list has constant modulus. Also the tuple of inverses has projective height η, being proportional to the complex conjugate tuple.

For the nontorsion ratio some finite place must have nonzero valuation by Kronecker. With v(ℓ)=1 each v(θ_i) has denominator at most 3b since E⊂L and L/F has degree b. Therefore the spread of valuations is at least 1/(9b²). It is constant on extensions of the relevant K-place since the list consists of all relative conjugates. The sum of projective heights of the tuple and its inverse is the weighted sum of local log spreads (log maximum minus log minimum). Thus

    2η ≥ log(2)/(9b² k) ≥ log(2)/(9b³).

The initial alternative η≥log(3√3/2)/8 is stronger. No bound here rules out an enlargement of unbounded relative degree.
