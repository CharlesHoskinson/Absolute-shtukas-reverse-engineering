# Exact scalar membership test for the AT-1 digit

Use [Result](Result.md), its hypotheses and notation. The independent [global lattice calculation](Marks.md) gives j=1 on this dyadic fiber. In the notation of [Round 26](../026/Reduction.md), Z′ represents the primitive mixed local direction up to a unit and P₀ has basis η,H′. Thus m=0 exactly when Z′ belongs to λA+P₀. The reduction to the pure matching place applies also at two with modified real cochains. This is a test on integral free lattices.

For any linear combination X of the three marks write R*=(R₃,R₇)ᵗ. Let c_X be its two coefficients from C in Result and put

    Q_X = X(Y) − c_X R*(Y) ∈ 32ℤ₂.

For every odd place i define c_i by the same interpolation on y₁ and g for the row R_i using consistent integral representatives at g. Define Q_i=R_i(Y)−c_i R*(Y). In particular Q₃=Q₇=0. Write e for the second odd elementary exponent of Projection. Set

    r = R₇(Y) − (R₇(y₁)/R₃(y₁)) R₃(Y),
    I = (4r, Q₅, Q₁₇, Q₄₃, Q_η, Q_H′) ⊂ ℤ₂.

Then

    m=0  ⇔  Q_Z′ ∈ I.

## Proof

An integral dyadic row X belongs to λA precisely when there exist five integral coefficients β_i such that X=Σ β_i R_i on every U_n at its full precision. Indeed a global integral lift supplies the compensators by reciprocity. Conversely the finite primal argument in Result gives solutions at all levels for the same coefficients. Global finite cohomology groups are finite, and the nonempty solution sets form an inverse system. Compactness produces a coherent system, hence a global integral class by the coefficient limit sequence. Local congruence at all levels gives equality on free lattices.

For X in the indicated span, after freely choosing the three coefficients at 5,17,43, use interpolation for the difference. Equality on y₁ is exact and on g is required modulo 16. Reductions of those two identities modulo eight suffice for all of U₃. Indeed every odd row on U₃ has its divided-by-four bit in the span of R₃/4,R₇/4 there. This follows from CB80's x⁴ and y⁴ characters in [Digits](Digits.md). At 5 and 43 the x⁴ character 15 evaluates trivially on normalized Frobenius, and at 17 the y⁴ character 10 gives the same nonsquare bit as at 7. Thus R₅,R₄₃ vanish and R₁₇=R₇ modulo eight. The interpolation coefficients have precisely the required parities since y₁,g realize the two basis bits. Residual induction in Result leaves only the exact Y equation.

Changing the two interpolating coefficients while fixing y₁ exactly gives multiples of (−R₇(y₁)/R₃(y₁),1). To preserve g modulo 16 that multiple must belong to 4ℤ₂ by the unit determinant after dividing both columns by four. Hence its effect on Y ranges over 4rℤ₂. The remaining free odd coefficients give Q₅,Q₁₇,Q₄₃, and allowing subtraction of η,H′ gives the two additional generators. This proves the criterion and also its invariance under representative choices. Since twice Z′ is in λA+P₀, necessarily 2Q_Z′∈I.

## Precision consequence

All generators lie in 32ℤ₂. For the odd Q_i this follows from the simultaneous table in Result and c₅,c₄₃ even, c₁₇≡(0,1) modulo two. If the A244 bit is one, r has order four by that table. Therefore 64ℤ₂⊂I⊂32ℤ₂. In this case the missing digit is supplied by the finite part (m=1) exactly when Q_Z′/32 is odd and all five Q_i/32 for i=5,17,43,η,H′ are even. Otherwise m=0. All of these bits use only y₁ and Y evaluations modulo 64 and g evaluations modulo 16. Equivalently at that bit one can use U₆ with all odd rows as compensators and the two mark corrections. To see sufficiency, lift a solution on U₆. Its y₁ equation may be off by 64, removable by a multiple of 16 in the R₃ coefficient without changing g or the Y equation modulo 64. The reduction on g follows by inclusion into U₆. The resulting scalar error lies in 64ℤ₂ and can be removed by the free 4r adjustment.

More generally if e is finite then 2^(e+2)ℤ₂⊂I. Eliminate the y₁ coordinate using R₃ as pivot. The remaining odd Y-values generate 2^eℤ₂ by the definition of the second elementary divisor. They are r and the three Q_i up to integral multiples of r. Multiplying by four gives the containment. The actual e and the required digits are open. No finite cutoff is inferred here for e infinite.

## Checking the proposed reduction

The initial argument singled out the one extra direction g at level four. We eliminate it by interpolation. The proposed identification of its error with d/2 has no supplied pairing proof. An order-sixteen pairing takes values in sixteenths, and comparison with a binary functional requires specifying the map and its normalization. CB80's divided characters alone give the evaluations through eight. We have used no asserted equality of that error with d/2.
