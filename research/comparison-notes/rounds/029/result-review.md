# Audit of the globalization and affine image

I confirm the two image orders and the degree-four obstruction on the pinned inputs. One qualification matters for the wording about scalar primitives.

## Which primitive cannot descend

Fix a cochain lift of z or β′ **factoring through K**, for instance by taking the least nonnegative coordinate representatives modulo 32. For that choice, and every other K-defined choice, the projected scalar differential divided by 32 has no primitive factoring through K. Equivalently no lifted Q-valued cocycle above the fixed Q′ cocycle descends to K. Without the restriction on the initial lift the statement about a scalar primitive alone would be false. If dh=E₃ then replacing the initial lift by that lift minus 32m₃ times a lift of h makes the new E₃ zero modulo four, since the m₃ row is fixed modulo four. This merely hides the extra field in the initial lift. The degree of the lifted affine field is unaffected.

## Replay and correction

I replayed both scripts in one capped Python process with bytecode disabled using the installed pixelrag Python environment. Both standard outputs matched the saved text exactly. The installed default Python lacked NumPy. The choice i=2,h=1 gives the displayed matrix. The local sign and orientation inputs still rely on [Phase](Phase.md), its [audit](phase-review.md) and A238. The correction script proves the column congruences modulo saturated coboundaries. It does not export the higher cochain primitives for the trace. Saturation is sound with the denominator bounds in [Quotient](Quotient.md). The odd diagonal blocks have largest denominator 64 at 17, the dyadic mod-four test bounds its denominator by two, and the real even columns suffice. At 7 the top coordinate is negative one and the next is negative four as required. The resulting z uses the original β.

## Exact image

In CB77's elliptic image modulo eight there are 128 matrices. The two unipotent squares and commutator generate the eight trace-zero directions as a subgroup of the level-four kernel. The deeper congruence kernels are in the closed subgroup of squares by successive lifting. Thus the elementary abelian quotient has order at most 16. The four independent characters attain the bound. Restricting χ₃,χ₅,χ₇ to the full elliptic kernel leaves them independent since valuations at 43 and 17 first force the λ,μ coefficients to vanish, then signs and valuations separate the others.

The corrected absolute Q′ step vectors on replay were

    0  0  0  0  8
    0 16  8 16  4
    0  0  8  0  0
    0  0  8  0  0
    0  0  0 16  8
    0  0  8  0  0

The first A238 character is χ_−1+χ₂+χ_μ and the second χ₂+χ₃+χ₇. Restoring the last three steps changes the second character by exactly the expected amount. Hence every actual lift of each action-kernel matrix lies in its computed H coset. Existence of a lift follows from CB77, without assuming the artificial section itself is realized. For a section with c=4, adjust the third coordinate divided by eight to be even using the elliptic kernel. Doubling now gives the pure final 8. Doubling an odd third step supplies the pure third 16. The remaining independent third and fourth bits therefore generate the quotient of H by these two elements. All four section cosets occur. Thus the translation kernel has order 64 and the unlifted affine image has order 65536.

## Commutator and field

The upper row for z is printed by image.py in its final generator loop, whereas its second report call tests the **lower** row. I separately multiplied z's steps by the twisted upper row minus identity modulo 128 and obtained (0,96,0,96,0,96), giving precisely (0,3,0,3,0,3) after division. The lower β′ row agrees as well. Take the actual determinant-one unipotents in the full elliptic group. On rational radicals the commutator with t is trivial by the Kummer formula. Eighth roots in the elliptic tower force both quartic step counts even, and roots of −1 are cyclotomic. For the convention [g,t]=gtg⁻¹t⁻¹ the cocycle law gives (ρ(g)−1) on the lifted translation at t. Both rows therefore give odd central coordinates. The restriction to the absolute kernel over K is a homomorphism into the constant central group of order four, and the commutator proves surjectivity. This gives degree four separately for each lift and order 262144 for the lifted AP189 image. It does not establish independence of the two extensions or the value of A244.
