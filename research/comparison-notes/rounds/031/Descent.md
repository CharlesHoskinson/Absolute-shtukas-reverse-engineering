# Finding a globally compatible restriction

Use [Restriction](../030/Restriction.md) with its [basis proof](../030/descent-review.md). Assume the existence of a global binary primitive of O as in [Result](../030/Result.md). This is the liftability input for the corrected precision-64 cochain. It assumes no value of the compact trace.

In the four-division field F put i=ζ₈², R₀=√1290=215r/4 and S₀=√25585=215s. Fix a,b,c,d as f₀(A₈), f₁(A₈), f₀(B₈), f₁(B₈). In this note d denotes the root, distinct from the scalar in A244. Put √u=a/c, √t=√2 d/c, √(t/2)=d/c and √(e/2)=1/c. Use i for the quartic character in J. The correction D is a product of [basis columns](../030/basis.txt) indexed from zero, written as a binary mask. We seek the restriction

    h|H = bit(L−v) + J + χ_D,

where bit extracts the coefficient of 64m₃ and H fixes F.

## Evaluating the conjugation equation

For a sign flip A of i,r,s take respectively diag(3,1), the lower step-two unipotent, and the upper step-two unipotent. For g in H put B=AgA⁻¹. The necessary equation obtained by equating the two lifts of Ag=BA is

    χ_D(B)+χ_D(g) = J(B)+J(g)
        + bit((1−ρ(B))L(A) + ρ(A)v(g) − v(B)).

This eliminates both the unknown value above A and the two L values on H. [defect.py](defect.py) evaluates the last term. If k denotes the six radical coordinates of g, those of B are det(A)k+(1−det(g))k_A. Replacing k_A by the artificial section of Round 30 is legitimate. H fixes the translation columns of L and its determinant is one modulo four. Even a change of the last bit of L(A) vanishes in the formula. The extra step in each of the first three coordinates of k past precision 4,16,16 respectively changes v by a central term which cancels on both sides. Only the parity at 3 is needed from the remaining coordinates. Reducing g modulo 32 is sufficient since conjugation acts trivially on matrices 1+32X modulo 64 and the two high-bit contributions cancel. See [orientation and truncation audit](good-review.md).

For a prime splitting F, the chosen signs of i,R₀,S₀ give a reduction of the marked fourth points

    (r,−ir(r−1)),   (1+s,s(1+s)).

The signs come from the A210 frame reduced at 2857. Three successive halvings give a basis P,Q of the 32-torsion over the extension of degree eight of the residue field. Arithmetic Frobenius has eighth power trivial there by successive squaring from level four. The actual image contains the full kernel above level four by CB77. Thus selecting these lifts is permitted. [curve.py](curve.py) determines Frobenius by point arithmetic, computes the Weil pairing by tangent doubling, and uses the [RA198](../029/E27.md) radicals wλ,wμ. At p the first three truncated Kummer values are the discrete logs of

    (√2)^((p−1)/2), wλ^((p−1)/2), wμ^((p−1)/2)

to bases i,ζ₁₆,ζ₁₆, with ζ₁₆ the square of the ordered 32-pairing. For a norm element α the sign on √α is α^((p−1)/2) on the fixed branch and α^((p+1)/2) divided by the chosen square root of the norm on the switched branch. This gives both ordered norm terms of J with the swap correction and quartic carry of Restriction. To evaluate the conjugate, change the frame on the right by A⁻¹ and compute again. The algorithm checks the resulting matrix and all required changes of embedding and radicals.

## Solving the equations

[good.py](good.py) uses 21 split embeddings and three flips, and repeats them after another basis change. The [63 conditions source](good.py) have rank 14. A particular solution is 0x7310. The [inertia-square equations](Squares.md) at 3,7,5 add the following masks and right sides.

| Place | Mask | Bit |
|---|---|---|
| 3 | 0x10d108 | 0 |
| 7 | 0x103200 | 1 |
| 5 | 0x00c480 | 1 |

The [combined solver](solve.py) gives precisely 0x731f XOR (j shifted left 16 bits) for 0≤j<16. This statement about the full restriction problem follows by dimension. One genuine compatible restriction exists. By the 21-dimensional basis theorem it occurs among these solutions. The homogeneous space has dimension four and already contains the independent restrictions of 2,5,17,43. Adding these always preserves global compatibility. Thus every solution gives an actual restriction. This argument requires no surjectivity assertion on an enlarged radical overgroup.

The [square audit](squares-review.md) checks the three additional tests. A separate [check](holdout.py) uses all eight embeddings at each of sixteen further primes and a different marked basis. Both 0x7310 and 0x731f satisfy all 384 conjugation checks, as expected. Only the latter satisfies the square equations.
