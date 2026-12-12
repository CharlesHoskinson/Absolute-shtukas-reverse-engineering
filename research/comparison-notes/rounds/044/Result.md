# The AT-1 precision bit as a quartic calculation over a quadratic field

**Local conditional deduction.** Use the arithmetic hypotheses of [Round 43](../043/Result.md), the full marked image and root normalizations of [Round 34](../034/frame-review.md), and the quadratic transfer [IR2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). The bit δ=Z′(Y)/32 modulo two on the prescribed integral lift and ε=1+δ of IR18 reduce to one value of a scalar cochain over K=ℚ(√1290). This round constructs its differential, proves solvability and determines the trace offset. Its required value is still unknown.

Use H for the Galois group over K unramified outside S and the two places over 89. Write ρ=det·Sym⁴ in the original marked basis, and z for **half** the second witness of [Round 43](../043/Cocycles.md), meaning the specified β+4c(Cz) modulo 32 before doubling. This notation is local to this round. It differs from the dual z in Round 43 and the initial suggestion in the preliminary reduction.

Let L be the least residue modulo 64 of the odd lift at index three in [zlift.py](../043/zlift.py) plus 32χ₇, reduced again modulo 64. Form b by taking least representatives of z and replacing its third-index slot by L. Define

    Ω(g,h) = [L(g) + (ρ(g)b(h))₃ − L(gh)]/64 mod 4.

For any solution f on H of

    f(gh) = f(g) + f(h) + Ω(g,h) mod 4,

take γ to be the product of the six **actual local words** in [Trace](Trace.md), in table order. Then

    4δ = 2 + 2 f(γ) mod 8.
    f(γ)=1 gives ε=0.     f(γ)=3 gives ε=1.

The calculation uses the archimedean normalization described in Trace. The matrix and Kummer logs of γ alone do not specify its lift. In fact [the commutator below](#necessary-extension) forces a full extra factor of four.

## The scalar equation

On H the lower left entry c of an elliptic matrix is divisible by four. Thus the row e₃(ρ−1) is divisible by eight by IR2.2. The odd lift gives the numerator divisible by 64. The other coordinates of db are divisible by 32. Applying d again and projecting to the third index kills those other errors modulo 256, and the action on multiples of 64 in that slot is trivial modulo 256. Thus Ω is a normalized two-cocycle. A solution is exactly the correction L+64f making the third-index equation hold modulo 256 with the other slots known through 32.

Locally use the integral targets T_v of Trace. On the original rational local groups the differences (L−T_{v,3})/32 modulo two are characters, since L gives the third-index equation through 64. Their restriction to K lifts to constant characters modulo eight at every place:

* At infinity and at 7 the correction by χ₇ gives zero on complex conjugation and on inertia respectively. The unramified part lifts freely. At the second split place the same binary difference applies. Transport the coboundary as in Trace. The difference is multiplied by the residual action, which is trivial, and a change by 32 in the transported primitive has zero coboundary modulo 64.
* At 17 the residue group has order 16. At 3, 5 and 43 the quadratic extension is ramified, so the binary restriction kills inertia. At these odd places principal units are pro-odd.
* At two the local extension is ℚ₂(√10), whose only 2-power roots of unity are ±1. The norm of −1 is one. Local reciprocity therefore makes the restricted character vanish on the entire torsion subgroup of the pro-2 completion. Its free part lifts.
* At 89 the original cochains are unramified. The scalar class vanishes on the procyclic unramified quotient by cohomological dimension one.

Subtracting the target and using such a local lift gives a local solution of the scalar equation. The [strict kernel calculation](Kernel.md) now proves global existence. To return to the original pairing one can inflate the original compact tuple to the enlarged set with local primitive zero at 89. Any added local character from f has order dividing four there on inertia after multiplying by the coefficient inclusion. Its evaluation is zero by Kernel. No global integral class with additional allowed ramification is used to define δ.

## Necessary extension

Take t in the kernel of the elliptic tower with radical coordinates (0,8,0,0,0,0) and g above the upper elementary unipotent of step two. Both are in H. Such translations exist by the independence in [Round 30](../030/Residual.md): the image of the elliptic kernel is a closed additive subgroup of the six 2-adic radical coordinates, and it spans the step lattice modulo twice that lattice. The three remaining rational characters are independent by the elliptic characters and the valuations at 43,17,2. Thus the whole step lattice occurs. Enlarging the allowed ramification preserves surjectivity to the old group.

On the elliptic tower with rational S-unit radicals the two elements commute since det g=1. But the third-index shift in the lifted cocycle on their commutator is (ρ(g)−1)b(t) in slot three modulo 256. The translation column of z is (0,0,16,0,8) modulo 32. The shift is 8·8=64, independent of the added multiples of 32 in the other slots. The possible third slot on the kernel is contained in 64ℤ/256 by construction, so the commutator realizes the whole subgroup. This also works if one adds all rational 89 radicals, since the unipotent still commutes with translations there. A scalar solution factoring through just those data is impossible. The computed product γ lies over a matrix scalar modulo sixteen, suggesting restriction to a smaller subgroup for the next calculation.
