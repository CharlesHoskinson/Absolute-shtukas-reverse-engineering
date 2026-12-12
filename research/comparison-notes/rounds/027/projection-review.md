# Audit of the odd restriction and dyadic projection

**Verdict.** [Projection](Projection.md) follows from the named CB93, A242–244 and local frame hypotheses. The calculation fixes a relation on the possible digits. It leaves the actual value of d/2 unresolved.

## Reproduction

From the project root I ran

    env OPENBLAS_NUM_THREADS=1 python3 -B rounds/027/odd.py

[odd.py](odd.py) checks SHA-256 pins on all three imported project files. The local interpreter was Python 3.12.15 with NumPy 2.5.5. Any compatible Python environment with NumPy can run the wrapper without additional inputs beyond this mirror. The pinned A45 routine returned 32768 vertices, no reference contradictions, generator masks 0,0,8,8,8 and a rank-26 affine system with exactly 512 necessary assignments. The wrapper separately computes the odd Frobenius bits by Euler's criterion after cancelling valuations and checks agreement on every squareclass generator. Both marked frames have zero reference value on the relevant top projection. In prime order 3,5,7,17,43 the first column divided by four gives 10000. For the second column divided by sixteen the observed counts were

    00000   128
    00110   128
    10000   128
    10110   128

For all sixteen norm masks and all 32 torsion shifts the comparison is pointwise, not just a count. The 7 and 17 coordinates equal the Hilbert bit (α₄,2) at two, and equal C₁+C₂. The 3 coordinate equals C₂+C₄. The 5 and 43 coordinates vanish. This uses the full affine coset based at (2,15). The wrapper also checks that the e₃ character of the divided dyadic class is nonzero modulo the two torsion characters on every assignment.

## Pairing and rank

At odd places the chosen Frobenius fixes the fourth power of the Tate top, even with the splitting sign. The invariant top-coefficient functional times an unramified generator pairs to one on that evaluation, proving integral primitivity. In the A243 frames the marked vector x goes to a top at 3,5,43 and y to a scaled top at 7,17. Multiplication by an odd fourth power preserves the digit after division. At two the residual odd-coordinate functional annihilates −1 and 10 and is nonzero on −510. The first dyadic column has zero e₃ bit whereas the second divided by four has e₃ bit one. CB74 identifies precisely the removable torsion directions. Hence the dyadic lattice has divisors 1,4, which are also the full divisors since Y has odd components divisible by sixteen.

The primitive first odd column after division by four is supported at 3 modulo two. Thus a minor of order six exists precisely when the 7 and 17 bit is one. This gives e=4 exactly in that case. Otherwise e≥5, possibly infinite. Dividing the Y column by four to saturate the full dual image subtracts two from the finite determinant order without lowering the first odd order two. The dyadic evaluations on the saturated dual generators are onto by primitivity. Solving the odd equations therefore gives the two stated coordinate conditions, with total index sixteen when e=4. The pure primal global rank is nine by CB63 since the dual rational fine kernel vanishes, giving matching nullity three or four.

## Residual finite defect

In CB64.4 with the roles swapped, the degree-two kernel for L has order 512 by CB93 and strict compact/discrete duality. AP130's K(L)[8] has order 128. The kernel of its coefficient boundary inside the full discrete fine group for L is the discrete rational-image intersection. This has order four by injectivity and the full localization divisors 1,4, so even the eight-torsion contributes image of order at least 32. The quotient order is at most sixteen. Passing to the projection can only lower that index. Thus the asserted bound holds without assuming an integral equality from rational orthogonality or deciding the remaining bit.
