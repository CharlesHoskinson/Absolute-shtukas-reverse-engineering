# Audit and a three-equation description

I confirm [Residual](Residual.md) and the [checker](residual.py). The following calculation uses actual inverse-transpose matrices and gives a short independent description of the global kernel.

## Odd torsion

Use the toric-first coordinates of CB86. In the stack of the two dual coboundary operators discard the invariant top-functional column 4. Multiply Frobenius row i by the odd unit p^(4−i). The resulting ten-by-four matrix has entries, for j=0,…,3,

    F_i,j = [i=j](1−p^(4−i)),
    I_i,j = binom(i,j)(−2)^(i−j) if i>j, and zero otherwise.

The omitted sign twist disappears under the fourth power. Rational coboundaries integral on the generators give all torsion cocycles. Modulo two the integral coboundaries are zero. I computed the minimum valuations of the minors of every size in this matrix. The four Smith exponents are (1,1,1,1) at 3,7,43, (1,1,2,2) at 5, and (1,1,2,3) at 17. With rows numbered 0 through 9 a minimum-order full minor uses (1,3,6,8) except at 17, where it uses (6,7,8,9). Right multiplication by the inverse of the selected four-row matrix gives a saturated basis over ℤ₂ by Cramer's rule. The reduced columns are exactly the five displayed torsion bases in Residual. This separately checks the transpose shortcut and halving procedure in the script.

## Global kernel without a 35-column elimination

At 3,7,43 the torsion reductions are exactly the two odd dual monomials on both generators. This plane annihilates the squares of quadratic forms in characteristic two and is invariant under a change of frame. Each of the three global even-coordinate squareclasses is therefore locally trivial at all three primes. Among the 128 squareclasses supported on the given generators only 1 and −5 pass those three tests. At 17 the Frobenius must vanish entirely. The class −5 is an unramified nonsquare there, so only 1 survives. This also proves that strict vanishing away from two forces all five classes to vanish, and that the real condition on the even coordinates is redundant.

Write the remaining pair as (a,b). At 17 both Frobenius bits vanish. At 5 the local toric and top vectors reduce to x+y and x, respectively. The inertia bit I₂ is zero since (x+y)²x² has no odd monomial. Hence F₁=I₂ forces the Frobenius bit on (x+y)³x to vanish, which is the bit of ab. All remaining conditions are automatic. In the generator order (−1,2,3,5,7,17,43) the exact three independent equations are

    l₅(ab)=0,     l₁₇(a)=0,     l₁₇(b)=0,
    l₅=(0,1,1,1,1,1,1),     l₁₇=(0,0,1,1,1,0,0).

These rows follow by dividing each generator by the corresponding power of the half-nome before taking the residue symbol. They give dimension eleven and agree with the printed basis. The six dyadic odd coordinates are attained, and CB74 identifies the four-dimensional local torsion reduction. CB76's three marked primal values pair trivially with the entire odd dual plane. This is a residual assertion and gives no higher lifting or integral saturation conclusion.

I reran residual.py in a separate process and independently computed the minor valuations, saturated reductions, even-coordinate test and Frobenius rows above using exact integer and rational arithmetic.
