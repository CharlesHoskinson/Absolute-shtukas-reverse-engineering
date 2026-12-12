# Four evaluations on one global class decide the missing AT-1 digit

Use the actual weight-four fiber 96+119=215, coefficient prime two and [Round 27 hypotheses](../027/Result.md) throughout. The pure primal T, dual L, ramification set S and normalization of marks are unchanged. Let K be the free global integral dual H¹ of rank two. Fix a primitive generator y₀ of the kernel of η on K. Write

    w = H′(y₀) = 8b,    z = Z′(y₀) = 8d,
    f = R₅(y₀),         t = R₇(y₀).

The R rows are normalized odd free coordinates of [Projection](../027/Projection.md). Changing y₀ multiplies these four values by a common unit. Put v=ord₂ with v(0)=∞. The integral mixed index exponent j is one by [Marks](../027/Marks.md). Write m for its finite contribution as in [Round 25](../025/Result.md).

**Test.** The missing digit is supplied by torsion (m=1) exactly when

    v(z) ≠ v(t)    and    min(v(z),v(t)) < min(v(w),v(f)).

Otherwise m=0. In that case Z′ belongs to the integral pure matching image plus the saturated plane ⟨η,H′⟩, so the missing evaluation requires a class of infinite order in the strict quotient. This distinction concerns the source of an evaluation. There is no bound on its real size here.

**Resolved branch.** If [A244](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md)'s bit d/2 is one, then m=0. In fact both z and t have order four in that case. The bit itself remains unknown.

## Removing the extra modulus-sixteen column

Use the cup convention in [Relations](Relations.md). Put A=R₃, B=R₇+R₁₇, C=R₅+R₄₃ and S₀=A+B+C. By [Socle](Socle.md) the functional η−S₀ is identically zero on K, zero on U₃ modulo eight and takes value eight modulo sixteen on the additional residual column g∈U₄. The middle assertion follows from [Digits](../027/Digits.md) and its odd-coordinate table. This is exactly the freedom needed to remove g.

By the [integral membership test](../027/Scalar.md), m=0 if and only if

    Z′ = a H′ + b₀ η + Σ β_i R_i

can be satisfied on all U_n with fixed integral coefficients. The set of i is 3,5,7,17,43. We show it suffices to impose the equality on K and just the condition

    β₇+β₁₇ ≡ 1 mod 2.

Necessity follows by testing the second independent bit of U₃. Conversely the condition gives that bit, while testing on the integral y₁ with η(y₁)=4 and residual c₄ gives the first bit automatically. Thus the equation holds on U₃ and on U₂,U₁. Its error on g is zero or eight modulo 16. Add zero or one copy of η−S₀ to the right to make it zero. This leaves K and all earlier levels unchanged. The residual induction in [Round 27](../027/Result.md) now gives the identity at every precision. In particular the full values of g and the interpolation matrix are unnecessary.

## Reduction on the η-kernel

For any a and β satisfying the parity constraint, b₀ can be chosen to solve the y₁ equation since each row there is divisible by four and η(y₁)=4. Thus the remaining test is exactly

    z−t ∈ (w, A(y₀), f, R₄₃(y₀), 2t, R₁₇(y₀)−t).

The last two generators impose the odd coefficient sum on 7 and 17. The [indexed relations](Relations.md) on y₀ give, with H=hH′ and Z=qZ′ of scaling orders three and one,

    A = −(2q/3)z,     B+C = (2q/3)z,
    B−C = h w + (96/167) q z.

Here A,B,C are evaluated at y₀. Thus B,C each equal a unit times 2z plus a multiple of w. The ideal is precisely

    (w, f, 2t, 2z).

If the opposite cup convention is used all odd coordinates change sign, without changing the valuation test. If z=t=0 membership is immediate. For equal finite valuations the difference is divisible by twice either generator. For unequal valuations the difference has the smaller valuation. This proves the test.

## Precision and remaining branch

With Y prescribed by A242 we may take y₀=Y−(η(Y)/4)y₁. The coefficient of y₁ is a multiple of four. Its Z′ and R₇ evaluations are both divisible by eight. Thus [Round 27's simultaneous table](../027/Result.md) gives z≡t modulo 32 with their common bit at 16 equal to d/2 modulo two. Likewise f is divisible by 32 and w is divisible by 32 by A243. When the common bit vanishes, put s=min(v(z),v(t),v(w),v(f)). For finite s, m=1 exactly when the vector (z,t,w,f)/2^s modulo two is 1000 or 0100. This gives a stopping rule upon seeing the first nonzero joint digit. An infinite string of zeros cannot be inferred from any bounded run.

If the second odd elementary exponent e is finite, the ideal from [Round 27](../027/Scalar.md) now contains 2^(e+1) by [Relations](Relations.md) and δ≡2 modulo four, because the odd rows after elimination generate 2^e. Thus U_(e+1) suffices by the [scalar audit](../027/scalar-review.md). The four-value criterion avoids a prior determination of e. Either sign of y₀ or any unit rescaling gives the same answer.
