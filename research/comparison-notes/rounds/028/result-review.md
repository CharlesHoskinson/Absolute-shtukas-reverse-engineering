# Audit of the four evaluations

I find no circularity or missing integral condition in [Result](Result.md) under its pinned hypotheses. The only part of [Scalar](../027/Scalar.md) needed for the main equivalence is the Poitou–Tate criterion with all five odd rows, before scalar interpolation. The discrepancy in [Socle](Socle.md) follows independently from A210, CB93 and the global lattice, as checked in [cup-review](cup-review.md). It does not presuppose any value of m.

## Removal of g at finite and infinite precision

Let N≥4. Test the proposed identity modulo 2^N on U_N, allowing all the compensators. Necessity on K follows by reduction. Coefficient inclusion from level three multiplies each free evaluation by 2^(N−3), so both mod-eight bits must agree even if inclusion on cohomology has a kernel. The second bit requires β₇+β₁₇ odd. For sufficiency the y₁ equation already guarantees the first bit. Indeed y₁ can be chosen with residual c₄ and scaled by the odd unit 4/η(y₁), without changing that residual. The mod-eight table gives the entire identity through level three. The error on g is now zero or eight. Adding η−S₀ to the right changes it by eight and subtracts two from the coefficient sum at 7 and 17. This preserves parity and the entire K equation, including the y₁ equation. Integral torsion pairs trivially. Round 27 residual induction therefore works through N. The same proof with exact K equations works at all levels using fixed coefficients.

In particular, after solving the y₁ equation with η, the **finite** U_N test is exactly

    z−t ∈ (w,f,2t,2z,2^N).

Indeed the odd sum constraint contributes 2t and R₁₇−t=B−2t. Along with f and R₄₃=C−f this supplies both B and C. On the η-kernel,

    B = (311/501) q z + (h/2) w,
    C = (23/501) q z − (h/2) w,
    A = −(2q/3) z.

Both coefficients of qz are units and h/2 is integral. This proves both ideal inclusions without dividing any finite identity by two. Reversing the convention merely replaces z−t by z+t for this test.

## Sharp stopping statement

For finite s=min v(z,t,w,f), a failure occurs exactly for the leading patterns 1000 and 0100. In these cases the first failing level is **exactly s+1**, by the finite ideal above and the lower-level table. All other patterns give integral membership. If all four entries vanish then m=0. A finite zero prefix alone cannot certify this last case. The common 16-bit and the zero bits for w,f follow from Round 27 since H′(y₁)/4 is odd and Z′(y₁),R₇(y₁),R₅(y₁) vanish modulo eight.

For an independent check of e, replace the R₃ row by the sum of the five odd rows, which is η on K. In the basis y₁,y₀ it is (4,0), so integral elimination gives

    (2^e) = (t,f,A,B,C) = (t,f,4z,(311/501)qz+(h/2)w).

Thus s≤e when finite, proving the claimed U_(e+1) bound without the earlier interpolation argument. Also e infinite is equivalent to all four entries vanishing. When s is finite, e≤s+3 since the odd ideal contains 4z and hw. The two summands in B can cancel, so replacing B by their separate generators in this last odd ideal would require additional justification.
