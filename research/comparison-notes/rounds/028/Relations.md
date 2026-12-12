# Indexed relations in the scalar ideal

Use [Scalar](../027/Scalar.md) and [Marks](../027/Marks.md). Write hH′=H and qZ′=Z with orders 3 and 1 for h and q. Keep the actual signs of these constants. With the primal class first in the cup and the unramified arithmetic Frobenius character first in the standard positive cyclic algebra invariant, put

    A=R₃,   B=R₇+R₁₇,   C=R₅+R₄₃,   S=A+B+C.

Indeed the odd local invariant of κ(π) cupped with that character is −1 by graded commutativity. Thus the dyadic evaluation equals the **positive** sum of the odd valuation rows. For the opposite dyadic cup order negate A,B,C,S throughout the indexed identities, keeping the interpolation pivots R₃,R₇ unchanged. The [AP19 diagonal valuation](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) gives depths one on a at 3, b at 7 and 17, c at 5 and 43. In particular 43 and 5 have the same sign. The primitive top in [Projection](../027/Projection.md) is the Tate quotient generator lifted by the half-nome roots, so the Frobenius row pairs with the valuation without a ramification factor.

On integral global dual classes, rational reciprocity gives

    η=S,   X=B−C,   ξ_b=C−A,
    qZ′=3(B+C)/2,   167hH′=96A+119B−215C−96S.

On every U_n the first three identities hold at full precision with the first doubled, by global integrality of 2η,X,ξ_b and integral local lifts. Neither division by two on U_n nor global integrality of η is assumed.

## Exact reduction

Compute Q linearly using any consistent lifted g values as in Scalar. Write ≡ modulo (4r). Every row identity valid on y₁,Y exactly and on g modulo 16 gives the corresponding Q congruence by the two-pivot interpolation. Since Q_A=0, X=hH′+(96/167)qZ′ and ξ_b=qZ′−X/2−η give

    Q_C ≡ (119/167)q Q_Z′ − (h/2) Q_H′ − Q_η,
    Q_B ≡ (215/167)q Q_Z′ + (h/2) Q_H′ − Q_η.

The second line follows by adding the X identity. The half in the first line multiplies integral local coefficients. In particular the exact ideal is

    I=(4r, Q₅, Q_η, Q_H′, 2Q_Z′).

Either 43 or 5 may serve as the lone odd row. Indeed Q_B=Q₁₇ and Q_C=Q₅+Q₄₃, and (119/167)q generates (2). Thus m=1 precisely when Q_Z′ is nonzero and has strictly smaller valuation than each of 4r,Q₅,Q_η,Q_H′. This includes zero generators with infinite valuation.

There is a further refinement. Let u=R₇(y₁)/R₃(y₁), T=R₇−uR₃ and D=η−S. Define δ=D(g)/T(g) using chosen lifts. Since T(g) has valuation two and 2D(g)=0 modulo 16, δ is even and well defined modulo four. The exact integral equations D(y₁)=D(Y)=0 yield Q_D=−δr. Substitution gives

    3Q_η ≡ 2q Q_Z′ − δr   modulo (4r),
    I=(4r,Q₅,Q_H′,2Q_Z′,δr).

In particular δr can be replaced by zero or 2r according as D(g) vanishes or equals eight modulo 16. If r=0 it drops out unconditionally.

## Sixth digit when the A244 bit is one

Here r has valuation four. Then m=1 exactly when

    η(g) = R₃(g)+R₅(g)+R₇(g)+R₁₇(g)+R₄₃(g)   modulo 16,
    Q₅=Q_H′=0 modulo 64,    Q_Z′=32 modulo 64.

The η discrepancy is unaffected by changing g while fixing its residual modulo global torsion. The difference after torsion comes from inclusion of U₃, where D vanishes by the mod-eight table. A nonzero discrepancy already proves m=0.

For a smaller calculation put Y*=Y−(R₃(Y)/R₃(y₁))y₁, so T(Y*)=r and R₃(Y*)=0. For W equal to R₅,H′,Z′ set

    k_W = [W(g)−W(y₁) R₃(g)/R₃(y₁)] / T(g)   modulo four.

Then Q_W=W(Y*)−k_W r modulo 64. In k_W it suffices to use g modulo 16 and y₁ modulo eight, since R₃(g) is divisible by eight. For the Y* evaluations modulo 64 one needs Y modulo 64 and y₁ only modulo 16, since R₃(Y) is divisible by 16 and every tested row on y₁ is divisible by four. This reduces the required precision of y₁ and removes η(Y), R₁₇(Y), R₄₃(Y) from the sixth digit test. It does not determine the unknown A244 bit.
