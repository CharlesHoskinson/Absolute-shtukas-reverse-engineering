# A projective barrier after totally real enlargement

Local proof pending independent review. [IR61 §7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f9579a495db340679c2b220e9ff7869ce4b3e4c5/research/independent/63-small-generators.md) gives a lower bound in a direct totally real presentation. Its Theorem 1 permits cyclic steps at zero charge. The following restriction survives both that discount and arbitrary totally real enlargement.

Take the [fields F_p](Barrier.md) for primes p≡11 modulo 336, an infinite set by Dirichlet's theorem. Let L be any totally real number field containing F_p. In every tower from Q to L some **noncyclic** step has degree r≥p, and its relative conjugate tuple has projective height η≥log(3√3/2)/4. Thus max r_iη_i in IR61 (2), even with all cyclic steps discounted, is at least p log(3√3/2)/4. The statement concerns that expression only.

## A Frobenius with two fixed points

Modulo 7 the values of f_p at 0 through 6 are respectively 3,4,4,1,0,0,2. Indeed for x≠±2 write x=z+1/z in the quadratic finite field and use p≡11 modulo 48 in the powers, and at ±2 use p≡11 modulo 7 and odd parity. The polynomial is squarefree. At a root other than ±2, S_p is nonzero by the recurrence identity, and differentiation gives

    (4−x²)f'_p(x) = (p(13−x²)−3x) S_p(x)

using C'_p=pS_p and (4−x²)S'_p=xS_p−pC_p. The only possible repeated roots from this quadratic are 3 and 5, already in the prime field. The first is not a root, and at 5=−2 the derivative is p²+3p(p²−1)/6≡4 modulo 7, by the recurrence at the endpoint. Therefore Frobenius at 7 acts on the roots with exactly two fixed points. Since p>7 this is a nonidentity element.

## A large noncyclic step is unavoidable

Let G be the splitting group of f_p in its faithful transitive action of prime degree p. Each nontrivial normal subgroup is transitive since its orbits form equal-sized blocks. A minimal nontrivial normal subgroup N cannot be abelian. Otherwise its abelian transitive action is regular (a point stabilizer would fix all points), so N has order p. Its normalizer acts by affine transformations on the p labels, since conjugation of translations sends translation by one to translation by a fixed nonzero residue. No nonidentity affine map has two fixed points. Thus N is nonabelian, and p divides its order.

Take a finite Galois closure of L over Q. In its Galois group the subgroups fixing the tower fields descend from the whole group. Restrict them to the splitting field of f_p, giving subgroups of G. The initial image contains N and the final one fixes a root, so there is a first step losing N. To see its index is ≥p, note that N acts nontrivially on the cosets of the smaller image in the preceding image. The kernel in N is normal in the preceding image, which need not be all of G. However N is simple here. Indeed choose a minimal nontrivial normal subgroup M of N. Since N itself acts transitively in prime degree, M is transitive. Distinct G-conjugates of M are distinct minimal normal subgroups of N and commute by the commutator inclusion. Each such conjugate, centralizing a transitive group, would act freely and therefore have order p by transitivity. In that case M also has order p and its centralizer in the symmetric group is itself, a contradiction. Thus M is G-normal and equals N. The faithful coset action therefore has degree at least p by divisibility of the factorial. The original step has at least this index. A cyclic step would give a normal image with cyclic quotient, unable to lose the nonabelian simple N.

Finally all r conjugates of a relative generator are distinct and totally real. Two have ratio different from ±1. The product formula applied to that ratio as in IR61 §7 gives the asserted height bound. The group argument works over arbitrary L. The last real-place estimate does not. In particular these fields escape the solvable and bounded-simple-factor cases of IR61, while other auxiliary constructions remain possible.
